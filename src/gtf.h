#ifndef GTF_H
#define GTF_H

#include <boost/filesystem.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/iostreams/filtering_streambuf.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/copy.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/icl/interval_set.hpp>

#include <htslib/sam.h>

#include <map>

#include "util.h"

namespace dicey {

  struct GeneInfo {
    bool pcoding;
    std::string id;
    std::string symbol;
    std::string barcode;
    std::string code;
    
    GeneInfo(bool const p, std::string const& idname, std::string const& sym) : pcoding(p), id(idname), symbol(sym), barcode("NNNNNNNNNNNNNNNNNNNN"), code("000000") {}
  };
  
  
  struct IntervalLabel {
    int32_t start;
    int32_t end;
    char strand;
    int32_t lid;

    explicit IntervalLabel(int32_t s) : start(s), end(s+1), strand('*'), lid(-1) {}
    IntervalLabel(int32_t s, int32_t e, char t, int32_t l) : start(s), end(e), strand(t), lid(l) {}

    bool operator<(const IntervalLabel& s2) const {
      return start < s2.start;
    }
  };

  struct IntervalLabelId {
    int32_t start;
    int32_t end;
    char strand;
    int32_t lid;
    int32_t eid;

    explicit IntervalLabelId(int32_t s) : start(s), end(s+1), strand('*'), lid(-1), eid(-1) {}
    IntervalLabelId(int32_t s, int32_t e, char t, int32_t l, int32_t i) : start(s), end(e), strand(t), lid(l), eid(i) {}

    bool operator<(const IntervalLabelId& s2) const {
      return start < s2.start;
    }
  };
  
  template<typename TRecord>
  struct SortIntervalLabel {
    inline bool operator()(TRecord const& s1, TRecord const& s2) const {
      return ((s1.lid < s2.lid) || ((s1.lid == s2.lid) && (s1.strand < s2.strand)));
    }
  };
  
  inline void
  _insertInterval(std::vector<IntervalLabel>& cr, int32_t s, int32_t e, char strand, int32_t lid, int32_t) {
    // Uniqueness not necessary because we flatten the interval map
    cr.push_back(IntervalLabel(s, e, strand, lid));
  }

  inline void
  _insertInterval(std::vector<IntervalLabelId>& cr, int32_t s, int32_t e, char strand, int32_t lid, int32_t eid) {
    // Check uniqueness
    bool isUnique = true;
    for(uint32_t i = 0; i < cr.size(); ++i) {
      if ((cr[i].start == s) && (cr[i].end == e) && (cr[i].strand == strand) && (cr[i].lid == lid)) {
	isUnique = false;
	break;
      }
    }
    if (isUnique) cr.push_back(IntervalLabelId(s, e, strand, lid, eid));
  }

  
  template<typename TConfig, typename TGenomicRegions, typename TGeneInfo>
  inline int32_t
  parseGTFAll(TConfig const& c, TGenomicRegions& overlappingRegions, TGeneInfo& geneInfo) {
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cout << '[' << boost::posix_time::to_simple_string(now) << "] " << "GTF feature parsing" << std::endl;

    // Map IDs to integer
    typedef std::map<std::string, int32_t> TIdMap;
    TIdMap idMap;

    // Keep track of unique exon IDs
    int32_t eid = 0;

    // Parse GTF
    std::ifstream file;
    boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
    if (is_gz(c.gtfFile)) {
      file.open(c.gtfFile.string().c_str(), std::ios_base::in | std::ios_base::binary);
      dataIn.push(boost::iostreams::gzip_decompressor(), 16*1024);
    } else file.open(c.gtfFile.string().c_str(), std::ios_base::in);
    dataIn.push(file);
    std::istream instream(&dataIn);
    std::string gline;
    while(std::getline(instream, gline)) {
      if ((gline.size()) && (gline[0] == '#')) continue;
      if ((gline.size()) && (gline[gline.size() - 1] == '\r')) gline.erase(gline.size() - 1);
      if (gline.empty()) continue;
      std::vector<std::string> fields;
      boost::split(fields, gline, boost::is_any_of("\t"));
      if (c.nchr.find(fields[0]) == c.nchr.end()) continue;
      int32_t chrid = c.nchr.find(fields[0])->second;
      if (fields.size() < 9) {
	std::cerr << "Error: Corrupted GTF file, a feature line has less than 9 tab-delimited columns!" << std::endl;
	return -1;
      }
      if (fields[2] != c.feature) continue;   // Select exons
      int32_t start = 0;
      int32_t end = 0;
      try {
	start = boost::lexical_cast<int32_t>(fields[3]);
	end = boost::lexical_cast<int32_t>(fields[4]);
      } catch (boost::bad_lexical_cast const&) {
	std::cerr << "Error: Corrupted GTF file, feature coordinates are not numeric!" << std::endl;
	return -1;
      }
      if (start <= 0) {
	std::cerr << "Error: GTF is 1-based format!" << std::endl;
	return -1;
      }
      if (start > end) {
	std::cerr << "Error: Feature start is greater than feature end!" << std::endl;
	return -1;
      }
      char strand = (fields[6].size() == 1) ? fields[6][0] : '.';

      // Attributes, key "value"; pairs where a quoted value may contain a semicolon
      std::map<std::string, std::string> attrs;
      {
	std::string const& attr = fields[8];
	std::size_t pos = 0;
	// Unbalanced quotes: fields are split at every semicolon
	bool balanced = ((std::count(attr.begin(), attr.end(), '"') % 2) == 0);
	while (pos < attr.size()) {
	  bool quoted = false;
	  std::size_t stop = pos;
	  for(; stop < attr.size(); ++stop) {
	    if ((attr[stop] == '"') && (balanced)) quoted = !quoted;
	    else if ((attr[stop] == ';') && (!quoted)) break;
	  }
	  std::string keyval = trimSpace(attr.substr(pos, stop - pos));
	  pos = stop + 1;
	  if (keyval.empty()) continue;
	  std::size_t sp = keyval.find_first_of(" \t");
	  std::string key = keyval.substr(0, sp);
	  std::string val = (sp == std::string::npos) ? std::string() : trimSpace(keyval.substr(sp));
	  if ((val.size() >= 2) && (val[0] == '"') && (val[val.size() - 1] == '"')) val = val.substr(1, val.size() - 2);
	  attrs.insert(std::make_pair(key, val));  // First value of a key
	}
      }
      std::map<std::string, std::string>::const_iterator idAttr = attrs.find(c.idname);    // Select gene_id
      if ((idAttr == attrs.end()) || (idAttr->second.empty())) continue;
      std::string ensgene = idAttr->second;

      // Protein-coding feature? Lines without a transcript biotype, e.g., gene features, use the gene biotype
      bool includeExon = true;
      static const char* bioKeys[] = {"transcript_biotype", "transcript_type", "gene_biotype", "gene_type"};
      for(uint32_t bk = 0; bk < 4; ++bk) {
	std::map<std::string, std::string>::const_iterator bioAttr = attrs.find(bioKeys[bk]);
	if (bioAttr != attrs.end()) {
	  includeExon = (bioAttr->second == "protein_coding");
	  break;
	}
      }
      if ((includeExon) && ((c.computeAll) || (c.geneset.find(ensgene) != c.geneset.end()))) {
	int32_t idval = geneInfo.size();
	typename TIdMap::const_iterator idIter = idMap.find(ensgene);
	if (idIter == idMap.end()) {
	  idMap.insert(std::make_pair(ensgene, idval));
	  // Protein Coding?
	  bool pCode = false;
	  std::string symbol = "n.a.";
	  if ((attrs.find("gene_biotype") != attrs.end()) && (attrs.find("gene_biotype")->second == "protein_coding")) pCode = true;
	  if ((attrs.find("gene_type") != attrs.end()) && (attrs.find("gene_type")->second == "protein_coding")) pCode = true;
	  if ((attrs.find("gene_name") != attrs.end()) && (!attrs.find("gene_name")->second.empty())) symbol = attrs.find("gene_name")->second;
	  geneInfo.push_back(GeneInfo(pCode, ensgene, symbol));
	} else idval = idIter->second;
	// Convert to 0-based and right-open
	_insertInterval(overlappingRegions[chrid], start - 1, end, strand, idval, eid++);
      }
    }
    dataIn.pop();
    if (is_gz(c.gtfFile)) dataIn.pop();
    file.close();
    return geneInfo.size();
  }


  template<typename TConfig, typename TGenomicRegions>
  inline int32_t
  parseGTF(TConfig const& c, TGenomicRegions& gRegions, std::vector<GeneInfo>& geneInfo) {
    typedef typename TGenomicRegions::value_type TChromosomeRegions;

    // Overlapping intervals for each label
    TGenomicRegions overlappingRegions;
    overlappingRegions.resize(gRegions.size(), TChromosomeRegions());
    if (parseGTFAll(c, overlappingRegions, geneInfo) < 0) return -1;
    
    // Make intervals non-overlapping for each label
    for(uint32_t refIndex = 0; refIndex < overlappingRegions.size(); ++refIndex) {
      // Sort by ID
      std::sort(overlappingRegions[refIndex].begin(), overlappingRegions[refIndex].end(), SortIntervalLabel<IntervalLabel>());
      int32_t runningId = -1;
      char runningStrand = '*';
      typedef boost::icl::interval_set<uint32_t> TIdIntervals;
      typedef typename TIdIntervals::interval_type TIVal;
      TIdIntervals idIntervals;
      for(uint32_t i = 0; i < overlappingRegions[refIndex].size(); ++i) {
	if ((overlappingRegions[refIndex][i].lid != runningId) || (overlappingRegions[refIndex][i].strand != runningStrand)) {
	  for(typename TIdIntervals::iterator it = idIntervals.begin(); it != idIntervals.end(); ++it) {
	    gRegions[refIndex].push_back(IntervalLabel(it->lower(), it->upper(), runningStrand, runningId));
	  }
	  idIntervals.clear();
	  runningId = overlappingRegions[refIndex][i].lid;
	  runningStrand = overlappingRegions[refIndex][i].strand;
	}
	idIntervals.insert(TIVal::right_open(overlappingRegions[refIndex][i].start, overlappingRegions[refIndex][i].end));
      }
      // Process last id
      for(typename TIdIntervals::iterator it = idIntervals.begin(); it != idIntervals.end(); ++it) gRegions[refIndex].push_back(IntervalLabel(it->lower(), it->upper(), runningStrand, runningId));
    }
    
    return geneInfo.size();
  }

  template<typename TConfig, typename TGenomicRegions>
  inline int32_t
  parseFastaSeqs(TConfig const& c, TGenomicRegions& gRegions, std::vector<GeneInfo>& geneInfo) {
    faidx_t* fai = fai_load(c.infile.string().c_str());
    if (fai == NULL) return -1;
    int32_t runningId = 0;
    for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
      std::string chrName = faidx_iseq(fai, refIndex);
      gRegions[refIndex].push_back(IntervalLabel(0, faidx_seq_len(fai, chrName.c_str()), '+', runningId++));
      geneInfo.push_back(GeneInfo(true, chrName, chrName));
    }
    fai_destroy(fai);
    return geneInfo.size();
  }
  
}

#endif
