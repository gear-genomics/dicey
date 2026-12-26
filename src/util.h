#ifndef UTIL_H
#define UTIL_H

#include <boost/filesystem.hpp>
#include <htslib/faidx.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>

namespace dicey
{


  inline void
  generateGeneCode(std::vector<char> const& alphabet, std::string const code, uint32_t const codeSize, std::vector<std::string>& geneCodes) {
    if (code.size() < codeSize) {
      for(uint32_t i = 0; i < alphabet.size(); ++i) generateGeneCode(alphabet, code + alphabet[i], codeSize, geneCodes);
    } else geneCodes.push_back(code);
  }
    
  
  inline bool is_gz(boost::filesystem::path const& f) {
    std::ifstream bfile(f.string().c_str(), std::ios_base::binary | std::ios::ate);
    bfile.seekg(0, std::ios::beg);
    char byte1;
    bfile.read(&byte1, 1);
    char byte2;
    bfile.read(&byte2, 1);
    bfile.close();
    if ((byte1 == '\x1F') && (byte2 == '\x8B')) return true;
    else return false;
  }

  inline bool is_fasta(boost::filesystem::path const& f) {
    std::ifstream faFile;
    boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
    if (is_gz(f)) {
      faFile.open(f.string().c_str(), std::ios_base::in | std::ios_base::binary);
      dataIn.push(boost::iostreams::gzip_decompressor(), 16*1024);
    } else faFile.open(f.string().c_str(), std::ios_base::in);
    dataIn.push(faFile);
    std::istream instream(&dataIn);
    std::string line;
    bool faIn = false;
    while(std::getline(instream, line)) {
      if ((!line.empty()) && (line[0] == '>')) faIn = true;
      break;
    }
    dataIn.pop();
    if (is_gz(f)) dataIn.pop();
    faFile.close();
    return faIn;
  }

  inline char
  complement(char n) {
    switch(n) {
    case 'A': return 'T';
    case 'a': return 't';
    case 'C': return 'G';
    case 'c': return 'g';
    case 'G': return 'C';
    case 'g': return 'c';
    case 'T': return 'A';
    case 't': return 'a';
    case 'U': return 'A';
    case 'u': return 'a';
    case 'R': return 'Y';
    case 'r': return 'y';
    case 'Y': return 'R';
    case 'y': return 'r';
    case 'S': return 'S';
    case 's': return 's';
    case 'W': return 'W';
    case 'w': return 'w';
    case 'K': return 'M';
    case 'k': return 'm';
    case 'M': return 'K';
    case 'm': return 'k';
    case 'B': return 'V';
    case 'b': return 'v';
    case 'V': return 'B';
    case 'v': return 'b';
    case 'D': return 'H';
    case 'd': return 'h';
    case 'H': return 'D';
    case 'h': return 'd';
    case 'N': return 'N';
    case 'n': return 'n';
    }
    return 'N';
  }

  inline void
  revcomplement(std::string& nucs) {
    for(std::string::iterator it = nucs.begin(); it != nucs.end(); ++it) *it = complement(*it);
    std::reverse(nucs.begin(), nucs.end());
  }

  inline double
  gccontent(std::string& nucs) {
    if (nucs.empty()) return -1;
    uint32_t gc = 0;
    for(std::string::iterator it = nucs.begin(); it != nucs.end(); ++it) {
      if ((*it == 'N') || (*it == 'n')) return -1;
      else if ((*it == 'C') || (*it == 'G') || (*it == 'c') || (*it == 'g')) ++gc;
    }
    return (double) gc / (double) nucs.size();
  }
  
  inline void
  reverseComplement(std::string& sequence) {
    boost::to_upper(sequence);
    revcomplement(sequence);
  }
  
  inline bool
  nContent(std::string const& s) {
    for(uint32_t i = 0; i < s.size(); ++i) {
      if ((s[i] == 'N') || (s[i] == 'n')) return true;
    }
    return false;
  }

  template<typename TConfig>
  inline bool
  chrNoData(TConfig const& c, uint32_t const refIndex, hts_idx_t const* idx) {
    // Check we have mapped reads on this chromosome
    std::string suffix("cram");
    std::string str(c.bamFile.string());
    if ((str.size() >= suffix.size()) && (str.compare(str.size() - suffix.size(), suffix.size(), suffix) == 0)) return false;
    uint64_t mapped = 0;
    uint64_t unmapped = 0;
    hts_idx_get_stat(idx, refIndex, &mapped, &unmapped);
    if (mapped) return false;
    else return true;
  }    
  
  inline unsigned hash_string(const char *s) {
    unsigned h = 37;
    while (*s) {
      h = (h * 54059) ^ (s[0] * 76963);
      s++;
    }
    return h;
  }
  
  inline std::size_t hash_pair(bam1_t* rec) {
    std::size_t seed = hash_string(bam_get_qname(rec));
    boost::hash_combine(seed, rec->core.tid);
    boost::hash_combine(seed, rec->core.pos);
    boost::hash_combine(seed, rec->core.mtid);
    boost::hash_combine(seed, rec->core.mpos);
    return seed;
  }

  inline std::size_t hash_pair_mate(bam1_t* rec) {
    std::size_t seed = hash_string(bam_get_qname(rec));
    boost::hash_combine(seed, rec->core.mtid);
    boost::hash_combine(seed, rec->core.mpos);
    boost::hash_combine(seed, rec->core.tid);
    boost::hash_combine(seed, rec->core.pos);
    return seed;
  }


  inline uint32_t alignmentLength(bam1_t const* rec) {
    uint32_t* cigar = bam_get_cigar(rec);
    uint32_t alen = 0;
    for (std::size_t i = 0; i < rec->core.n_cigar; ++i)
      if ((bam_cigar_op(cigar[i]) == BAM_CMATCH) || (bam_cigar_op(cigar[i]) == BAM_CEQUAL) || (bam_cigar_op(cigar[i]) == BAM_CDIFF) || (bam_cigar_op(cigar[i]) == BAM_CDEL) || (bam_cigar_op(cigar[i]) == BAM_CREF_SKIP)) alen += bam_cigar_oplen(cigar[i]);
    return alen;
  }

  inline uint32_t
  lastAlignedPosition(bam1_t const* rec) {
    return rec->core.pos + alignmentLength(rec);
  }

  inline uint32_t halfAlignmentLength(bam1_t const* rec) {
    return (alignmentLength(rec) / 2);
  }
  
  template<typename TConfig>
  inline int32_t
  getSeqLenName(TConfig const& c, std::vector<uint32_t>& seqlen, std::vector<std::string>& seqname) {
    if (!(boost::filesystem::exists(c.genome) && boost::filesystem::is_regular_file(c.genome) && boost::filesystem::file_size(c.genome))) {
      std::cerr << "Input reference file is missing: " << c.genome.string() << std::endl;
      return 0;
    }
    faidx_t* fai = fai_load(c.genome.string().c_str());
    if (fai == NULL) {
      if (fai_build(c.genome.string().c_str()) == -1) {
	std::cerr << "Fail to open genome fai index for " << c.genome.string() << std::endl;
	return 0;
      } else fai = fai_load(c.genome.string().c_str());
    }
    seqlen.resize(faidx_nseq(fai));
    seqname.resize(faidx_nseq(fai), "");
    for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
      std::string sqn(faidx_iseq(fai, refIndex));
      seqlen[refIndex] = faidx_seq_len(fai, sqn.c_str()) + 1;
      seqname[refIndex] = sqn;
    }
    if (fai != NULL) fai_destroy(fai);
    return seqlen.size();
  }

  inline std::string
  replaceNonDna(std::string const& str, std::vector<std::string>& msg) {
    std::string out;
    bool replaced = false;
    for(uint32_t i = 0; i<str.size();++i) {
      if ((str[i] == 'A') || (str[i] == 'C') || (str[i] == 'G') || (str[i] == 'T')) out = out.append(str, i, 1);
      else {
	replaced = true;
	out = out.append("N");
      }
    }
    if (replaced) msg.push_back("Warning: Non-DNA character in nucleotide sequence detected and replaced by 'N'!");
    return out;
  }

  // All thermodynamic parameter files need to be present
  inline bool
  primer3ConfigComplete(boost::filesystem::path const& dir) {
    static const char* files[] = {"dangle.dh", "dangle.ds", "loops.dh", "loops.ds", "stack.dh", "stack.ds", "stackmm.dh", "stackmm.ds", "tetraloop.dh", "tetraloop.ds", "triloop.dh", "triloop.ds", "tstack2.dh", "tstack2.ds", "tstack.dh", "tstack_tm_inf.ds"};
    for(uint32_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) {
      boost::filesystem::path p = dir;
      p += files[i];
      if (!boost::filesystem::is_regular_file(p)) return false;
    }
    return true;
  }

  inline bool
  isDna(std::string const& s) {
    return ((!s.empty()) && (s.find_first_not_of("ACGT") == std::string::npos));
  }

  // Text for a tab-delimited column
  inline std::string
  tsvText(std::string const& s) {
    std::string out(s);
    for(uint32_t i = 0; i < out.size(); ++i) {
      if ((out[i] == '\t') || (out[i] == '\n') || (out[i] == '\r')) out[i] = ' ';
    }
    return out;
  }

  // Remove white space, e.g., Windows line endings
  inline std::string
  removeSpace(std::string const& str) {
    std::string out;
    for(uint32_t i = 0; i < str.size(); ++i) {
      if (!std::isspace((unsigned char) str[i])) out.push_back(str[i]);
    }
    return out;
  }

  // Remove leading and trailing white space
  inline std::string
  trimSpace(std::string const& str) {
    std::size_t b = 0;
    std::size_t e = str.size();
    while ((b < e) && (std::isspace((unsigned char) str[b]))) ++b;
    while ((e > b) && (std::isspace((unsigned char) str[e-1]))) --e;
    return str.substr(b, e - b);
  }

  // JSON text of a record, invalid UTF-8 in user-provided names is replaced
  template<typename TJson>
  inline std::string
  jsonText(TJson const& j) {
    return j.dump(-1, ' ', false, TJson::error_handler_t::replace);
  }


}

#endif
