#ifndef HUNTER_H
#define HUNTER_H


#include <fstream>
#include <limits>
#include <iomanip>

#include <boost/dynamic_bitset.hpp>
#include <boost/algorithm/string/predicate.hpp>
#include <boost/lexical_cast.hpp>
#include <boost/program_options/cmdline.hpp>
#include <boost/program_options/options_description.hpp>
#include <boost/program_options/parsers.hpp>
#include <boost/program_options/variables_map.hpp>
#include <boost/date_time/posix_time/posix_time.hpp>
#include <boost/date_time/gregorian/gregorian.hpp>
#include <boost/iostreams/stream.hpp>
#include <boost/iostreams/stream_buffer.hpp>
#include <boost/iostreams/device/file.hpp>
#include <boost/iostreams/filtering_stream.hpp>
#include <boost/iostreams/filter/zlib.hpp>
#include <boost/iostreams/filter/gzip.hpp>
#include <boost/filesystem.hpp>

#include <nlohmann/json.hpp>

#include "neighbors.h"
#include "util.h"
#include "needle.h"
#include "fmindex.h"


namespace dicey
{

  struct HunterConfig {
    bool indel;
    bool reverse;
    bool hasOutfile;
    uint32_t distance;
    uint32_t maxNeighborhood;
    std::size_t pre_context;
    std::size_t post_context;
    std::size_t max_locations;
    std::string sequence;
    std::string qname;
    boost::filesystem::path genome;
    boost::filesystem::path outfile;
  };


  struct DnaHit {
    int32_t score;
    uint32_t chr;
    uint32_t start;
    char strand;
    std::string refalign;
    std::string queryalign;
    
    DnaHit(int32_t sc, uint32_t const refIndex, uint32_t const s, char const orient, std::string const& ra, std::string const& qa) : score(sc), chr(refIndex), start(s), strand(orient), refalign(ra), queryalign(qa) {}

    bool operator<(const DnaHit& b) const {
      if (score != b.score) return (score > b.score);
      if (chr != b.chr) return (chr < b.chr);
      if (start != b.start) return (start < b.start);
      if (strand != b.strand) return (strand < b.strand);
      if (refalign != b.refalign) return (refalign < b.refalign);
      return (queryalign < b.queryalign);
    }
  };


  template<typename TAlign>
  inline uint32_t
  _trailGap(TAlign const& align) {
    uint32_t lastAlignedPos = align.shape()[1] - 1;
    for(uint32_t j = 0; j<align.shape()[1]; ++j) {
      if (align[1][j] != '-') lastAlignedPos = j;
    }
    return (align.shape()[1] - lastAlignedPos - 1);
  }

  template<typename TScore>
  inline int32_t
  needleScore(std::string const& a, std::string const& b, TScore const& sc) {
    int32_t score = 0;
    for(uint32_t i = 0; ((i<a.size()) && (i<b.size())); ++i) {
      if (a[i] == b[i]) score += sc.match;
      else score += sc.mismatch;
    }
    return score;
  }

  inline uint32_t
  _nucleotideLength(std::string const& seq) {
    uint32_t s = 0;
    for(uint32_t i = 0; i < seq.size(); ++i) {
      if (seq[i] != '-') ++s;
    }
    return s;
  }
  
  template<typename TConfig, typename TStream>
  inline void
  writeJsonDnaHitOut(TConfig const& c, TStream& rcfile, std::vector<std::string> const& qn, std::vector<DnaHit> const& ht, std::vector<std::string> const& msg) {
    bool errors = false;
    rcfile << "{";
    // Errors
    rcfile << "\"errors\": [";
    for(uint32_t i = 0; i < msg.size(); ++i) {
      std::string msgtype = "warning";
      if (boost::starts_with(msg[i], "Error")) {	
	errors = true;
	msgtype = "error";
      }
      nlohmann::json err;
      err["type"] = msgtype;
      err["title"] = msg[i];
      if (i>0) rcfile << ',';
      rcfile << err.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
    }
    rcfile << "]";
    if (!errors) {
      // Meta information
      rcfile << ",\"meta\":";
      nlohmann::json meta;
      meta["version"] = diceyVersionNumber;
      meta["subcommand"] = "hunt";
      meta["distance"] = c.distance;
      meta["sequence"] = c.sequence;
      if (!c.qname.empty()) meta["name"] = c.qname;
      meta["genome"] = c.genome.string();
      meta["outfile"] = c.outfile.string();
      meta["maxmatches"] = c.max_locations;
      meta["hamming"] = (!c.indel);
      meta["forwardonly"] = (!c.reverse);
      rcfile << meta.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace) << ',';


      uint32_t oldchr = std::numeric_limits<uint32_t>::max();
      uint32_t oldstart = 0;
      char oldstrand = '.';
      bool firstData = true;
      rcfile << "\"data\":[";
      for(uint32_t i = 0; i < ht.size(); ++i) {
	if ((oldchr != ht[i].chr) || (oldstart != ht[i].start) || (oldstrand != ht[i].strand)) {
	  if (!firstData) rcfile << ',';
	  firstData = false;
	  nlohmann::json j;
	  j["distance"] = std::abs(ht[i].score);
	  j["chr"] = qn[ht[i].chr];
	  j["start"] = ht[i].start;
	  j["end"] = ht[i].start + _nucleotideLength(ht[i].refalign) - 1;
	  j["strand"] = std::string(1, ht[i].strand);
	  j["refalign"] = ht[i].refalign;
	  j["queryalign"] = ht[i].queryalign;
	  rcfile << j.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
	}
	oldchr = ht[i].chr;
	oldstart = ht[i].start;
	oldstrand = ht[i].strand;
      }
      rcfile << ']';
    }
    rcfile << '}' << std::endl;
  }
  
  template<typename TConfig>
  inline void
  jsonDnaHitOut(TConfig const& c, std::vector<std::string> const& qn, std::vector<DnaHit> const& ht, std::vector<std::string> const& msg) {
    if (c.hasOutfile) {
      // Output file
      boost::iostreams::filtering_ostream rcfile;
      rcfile.push(boost::iostreams::gzip_compressor());
      rcfile.push(boost::iostreams::file_sink(c.outfile.string(), std::ios_base::app | std::ios_base::binary));
      writeJsonDnaHitOut(c, rcfile, qn, ht, msg);
      rcfile.pop();
    } else {
      writeJsonDnaHitOut(c, std::cout, qn, ht, msg);
    }
  }
  
  int hunter(int argc, char** argv) {
    HunterConfig c;
  
    // Parameter
    boost::program_options::options_description generic("Generic options");
    generic.add_options()
      ("help,?", "show help message")
      ("genome,g", boost::program_options::value<boost::filesystem::path>(&c.genome), "genome file")
      ("outfile,o", boost::program_options::value<boost::filesystem::path>(&c.outfile), "gzipped output file")
      ("maxmatches,m", boost::program_options::value<std::size_t>(&c.max_locations)->default_value(1000), "max. number of matches")
      ("maxNeighborhood,x", boost::program_options::value<uint32_t>(&c.maxNeighborhood)->default_value(10000), "max. neighborhood size")
      ("distance,d", boost::program_options::value<uint32_t>(&c.distance)->default_value(1), "neighborhood distance")
      ("hamming,n", "use hamming neighborhood instead of edit distance")
      ("forward,f", "only forward matches")
       ;
    
    boost::program_options::options_description hidden("Hidden options");
    hidden.add_options()
      ("input-file", boost::program_options::value<std::string>(&c.sequence), "input DNA sequence")
      ;
    
    boost::program_options::positional_options_description pos_args;
    pos_args.add("input-file", -1);
    
    boost::program_options::options_description cmdline_options;
    cmdline_options.add(generic).add(hidden);
    boost::program_options::options_description visible_options;
    visible_options.add(generic);
    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(pos_args).run(), vm);
    boost::program_options::notify(vm);
    
    // Check command line arguments
    if ((vm.count("help")) || (!vm.count("input-file")) || (!vm.count("genome"))) {
      std::cout << "Usage: dicey " << argv[0] << " [OPTIONS] -g Danio_rerio.fa.gz CATTACTAACATCAGT" << std::endl;
      std::cout << "       dicey " << argv[0] << " [OPTIONS] -g Danio_rerio.fa.gz sequences.fasta" << std::endl;
      std::cout << visible_options << "\n";
      return -1;
    }

    // DNA Hits
    std::vector<DnaHit> ht;
    std::vector<std::string> msg;
    std::vector<uint32_t> seqlen;
    std::vector<std::string> seqname;
    
    // Cmd switches
    if (!vm.count("hamming")) c.indel = true;
    else c.indel = false;
    if (!vm.count("forward")) c.reverse = true;
    else c.reverse = false;
    if (vm.count("outfile")) c.hasOutfile = true;
    else c.hasOutfile = false;
    if (c.hasOutfile) {
      // Check that the output file can be created
      bool existed = boost::filesystem::exists(c.outfile);
      std::ofstream probe(c.outfile.string().c_str(), std::ios::app);
      bool ok = probe.good();
      probe.close();
      if ((ok) && (!existed)) boost::filesystem::remove(c.outfile);
      if (!ok) {
	std::cerr << "Error: Output file cannot be created: " << c.outfile.string() << std::endl;
	return 1;
      }
    }
    if (c.distance > 100) {
      std::cerr << "Error: The neighborhood distance needs to be in the range 0 to 100!" << std::endl;
      return 1;
    }
    if (c.maxNeighborhood == 0) c.maxNeighborhood = 1;

    // Truncate the output file
    if (c.hasOutfile) {
      std::ofstream trunc(c.outfile.string().c_str(), std::ios_base::out | std::ios_base::binary | std::ios_base::trunc);
      trunc.close();
    }

    // Check genome
    if (!(boost::filesystem::exists(c.genome) && boost::filesystem::is_regular_file(c.genome) && boost::filesystem::file_size(c.genome))) {
      msg.push_back("Error: Genome does not exist!");
      jsonDnaHitOut(c, seqname, ht, msg);
      return 1;
    }

    // Parse chromosome lengths
    uint32_t nseq = getSeqLenName(c, seqlen, seqname);
    if (!nseq) {
      msg.push_back("Error: Could not retrieve sequence lengths!");
      jsonDnaHitOut(c, seqname, ht, msg);
      return 1;
    }

    // Reference index
    DnaFM fm_index;
    std::string fmerr;
    if (!loadFMIdx(c, fm_index, fmerr)) {
      msg.push_back(fmerr);
      jsonDnaHitOut(c, seqname, ht, msg);
      return 1;
    }
    FaiHandle faih(c.genome.string());
    faidx_t* fai = faih.fai;
    if (fai == NULL) {
      msg.push_back("Error: Could not retrieve sequence lengths!");
      jsonDnaHitOut(c, seqname, ht, msg);
      return 1;
    }
    fai_set_cache_size(fai, 16 * 1024 * 1024);
    DnaFM::THits locations;

    // Input sequence
    std::vector<std::pair<std::string, std::string> > queries;
    boost::filesystem::path inpath(c.sequence);
    if (boost::filesystem::exists(inpath) && boost::filesystem::is_regular_file(inpath)) {
      if (!is_fasta(inpath)) {
	msg.push_back("Error: Input file is not in FASTA format!");
	jsonDnaHitOut(c, seqname, ht, msg);
	return 1;
      }
      std::ifstream fafile(c.sequence.c_str());
      std::string line;
      std::string fan;
      std::string faseq;
      bool inRecord = false;
      while(std::getline(fafile, line)) {
	line = trimSpace(line);
	if (line.empty()) continue;
	if (line[0] == '>') {
	  if (inRecord) queries.push_back(std::make_pair(fan, faseq));
	  inRecord = true;
	  faseq = "";
	  fan = line.substr(1);
	} else faseq += removeSpace(line);
      }
      if (inRecord) queries.push_back(std::make_pair(fan, faseq));
    } else {
      // DNA sequence
      queries.push_back(std::make_pair(std::string(), removeSpace(c.sequence)));
    }

    // Search each query sequence
    uint32_t origDistance = c.distance;
    for(uint32_t qi = 0; qi < queries.size(); ++qi) {
      c.qname = queries[qi].first;
      c.sequence = queries[qi].second;
      c.distance = origDistance;
      std::vector<DnaHit> ht;
      std::vector<std::string> msg;
      
      // Check sequence length
      if (c.sequence.size() < 10) {
	msg.push_back("Error: Input sequence is shorter than 10 nucleotides!");
	jsonDnaHitOut(c, seqname, ht, msg);
	continue;
      }
      
      // Upper case
      c.sequence = boost::to_upper_copy(c.sequence);
      c.sequence = replaceNonDna(c.sequence, msg);
      std::string revSequence = c.sequence;
      reverseComplement(revSequence);
      
      // Check distance
      if (c.distance >= c.sequence.size()) {
	c.distance = c.sequence.size() - 1;
	msg.push_back("Warning: Distance was adjusted to sequence length!");
      }
      
      // Set prefix and suffix based on edit distance
      c.pre_context = 0;
      c.post_context = 0;
      if (c.indel) {
	c.pre_context += c.distance;
	c.post_context += c.distance;
      }
      
      // Define alphabet
      typedef std::set<char> TAlphabet;
      char tmp[] = {'A', 'C', 'G', 'T'};
      TAlphabet alphabet(tmp, tmp + sizeof(tmp) / sizeof(tmp[0]));
      
      // Generate neighbors
      typedef std::set<std::string> TStringSet;
      typedef std::vector<TStringSet> TFwdRevSearchSets;
      TFwdRevSearchSets fwrv(2, TStringSet());
      bool complete = neighbors(c.sequence, alphabet, c.distance, c.indel, c.maxNeighborhood, fwrv[0]);
      // Debug
      //for(TStringSet::iterator it = fwrv[0].begin(); it != fwrv[0].end(); ++it) std::cerr << *it << std::endl;
      
      // Reverse complement set?
      if (c.reverse) {
	if (!neighbors(revSequence, alphabet, c.distance, c.indel, c.maxNeighborhood, fwrv[1])) complete = false;
      }
      
      // Check neighborhood size
      if (!complete) {
	std::string m = "Warning: Neighborhood size exceeds " + boost::lexical_cast<std::string>(c.maxNeighborhood) + " candidates. Only first " + boost::lexical_cast<std::string>(c.maxNeighborhood) + " neighbors are searched, results are likely incomplete!";
	msg.push_back(m);
      }
      
      // Search
      uint32_t hits = 0;
      std::vector<std::pair<uint32_t, std::string> > order;
      searchOrder(fwrv, c.sequence, revSequence, order);
      {
	for(uint32_t oi = 0; ((oi < order.size()) && (hits < c.max_locations)); ++oi) {
	  uint32_t fwrvidx = order[oi].first;
	  std::string const& query = order[oi].second;
	  std::size_t m = query.size();
	  if (m == 0) continue;
	  std::size_t occs = fm_index.count(query.begin(), query.end());
	  if (occs > 0) {
	    fm_index.locate(query.begin(), query.end(), locations);
	    std::sort(locations.begin(), locations.end());
	    for(std::size_t i = 0; ((i < std::min(occs, c.max_locations)) && (hits < c.max_locations)); ++i) {
	      int64_t bestPos = locations[i];
	      int64_t cumsum = 0;
	      uint32_t refIndex = 0;
	      for(; (refIndex + 1 < seqlen.size()) && (bestPos >= cumsum + seqlen[refIndex]); ++refIndex) cumsum += seqlen[refIndex];
	      uint32_t chrpos = bestPos - cumsum;
	      std::size_t pre_extract = c.pre_context;
	      std::size_t post_extract = c.post_context;
	      std::string pre;
	      std::string post;
	      std::string s(query);
	      if (!fetchHitContext(fai, seqname[refIndex], seqlen[refIndex] - 1, chrpos, query, pre_extract, post_extract, pre, post)) {
		msg.push_back("Error: Genomic sequence cannot be retrieved, the FM-Index does not match the genome!");
		jsonDnaHitOut(c, seqname, ht, msg);
		return 1;
	      }
	      
	      // Genomic sequence
	      std::string genomicseq = pre + s.substr(0, m) + post;
	      chrpos -= pre.size();
	      DnaScore<int32_t> sc(0, -1, -1, -1);
	      typedef boost::multi_array<char, 2> TAlign;
	      AlignConfig<false, true> global;
	      if (fwrvidx == 0) {
		if (c.indel) {
		  TAlign align;
		  int32_t score = needle(genomicseq, c.sequence , align, global, sc);
		  std::string refalign = "";
		  std::string queryalign = "";
		  bool leadGap = true;
		  for(uint32_t j = 0; (j < (align.shape()[1] - _trailGap(align))); ++j) {
		    if (align[1][j] != '-') leadGap = false;
		    if (!leadGap) {
		      refalign += align[0][j];
		      queryalign += align[1][j];
		    } else {
		      ++chrpos;
		    }
		  }
		  ht.push_back(DnaHit(score, refIndex, chrpos+1, '+', refalign, queryalign));
		} else {
		  int32_t score = needleScore(genomicseq, c.sequence, sc);
		  ht.push_back(DnaHit(score, refIndex, chrpos+1, '+', genomicseq, c.sequence));
		}
	      } else {
		if (c.indel) {
		  TAlign align;
		  int32_t score = needle(genomicseq, revSequence, align, global, sc);
		  std::string refalign = "";
		  std::string queryalign = "";
		  bool leadGap = true;
		  for(uint32_t j = 0; (j < (align.shape()[1] - _trailGap(align))); ++j) {
		    if (align[1][j] != '-') leadGap = false;
		    if (!leadGap) {
		      refalign += align[0][j];
		      queryalign += align[1][j];
		    } else {
		      ++chrpos;
		    }
		  }
		  ht.push_back(DnaHit(score, refIndex, chrpos+1, '-', refalign, queryalign));
		} else {
		  int32_t score = needleScore(genomicseq, revSequence, sc);
		  ht.push_back(DnaHit(score, refIndex, chrpos+1, '-', genomicseq, revSequence));
		}
	      }
	      ++hits;
	    }
	  }
	}
      }
      if (hits >= c.max_locations) {
	std::string m = "Warning: More than " + boost::lexical_cast<std::string>(c.max_locations) + " matches found. Only first " + boost::lexical_cast<std::string>(c.max_locations) + " matches are reported, results are likely incomplete!";
	msg.push_back(m);
      }
    
      // Sort
      std::sort(ht.begin(), ht.end(), [](DnaHit const& a, DnaHit const& b) {
	if (a.chr != b.chr) return a.chr < b.chr;
	if (a.start != b.start) return a.start < b.start;
	if (a.strand != b.strand) return a.strand < b.strand;
	return a < b;
      });
      ht.erase(std::unique(ht.begin(), ht.end(), [](DnaHit const& a, DnaHit const& b) { return ((a.chr == b.chr) && (a.start == b.start) && (a.strand == b.strand)); }), ht.end());
      std::sort(ht.begin(), ht.end());
      
      // Output
      jsonDnaHitOut(c, seqname, ht, msg);
    }

    return 0;
  }

}

#endif
