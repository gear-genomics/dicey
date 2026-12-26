#ifndef FMINDEX_H
#define FMINDEX_H

#include <string>
#include <vector>

#include <boost/filesystem.hpp>

#include <htslib/faidx.h>

#include "dnafm.h"

namespace dicey
{

  // Load the FM index of a bgzipped genome and check that it belongs to this genome
  template<typename TConfig>
  inline bool
  loadFMIdx(TConfig const& c, DnaFM& fm_index, std::string& errmsg) {
    boost::filesystem::path op = c.genome.parent_path() / c.genome.stem();
    std::string index_file = op.string() + ".fmi";
    if (!boost::filesystem::exists(index_file)) {
      errmsg = "Error: FM-Index is missing: " + index_file + "!";
      if (boost::filesystem::exists(op.string() + ".fm9")) errmsg += " An index in the former data format (.fm9) is present, please rebuild the index using dicey index.";
      return false;
    }
    if (!fm_index.open(index_file)) {
      errmsg = "Error: FM-Index cannot be loaded! The index is damaged or has an unknown data format, please rebuild the index using dicey index --force.";
      return false;
    }
    faidx_t* fai = fai_load(c.genome.string().c_str());
    if (fai == NULL) {
      errmsg = "Error: Could not retrieve sequence lengths!";
      return false;
    }
    uint64_t genomeSize = 0;   // Chromosomes including one separator each
    std::vector<uint64_t> chrLens;
    for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
      chrLens.push_back((uint64_t) faidx_seq_len(fai, faidx_iseq(fai, refIndex)));
      genomeSize += chrLens.back() + 1;
    }
    fai_destroy(fai);
    if ((fm_index.textSize() != genomeSize) || (fm_index.tag() != DnaFM::lengthsTag(chrLens))) {
      errmsg = "Error: FM-Index does not match the genome (different chromosome lengths), please rebuild the index using dicey index!";
      return false;
    }
    return true;
  }

  // FASTA index
  struct FaiHandle {
    faidx_t* fai;
    explicit FaiHandle(std::string const& path) : fai(fai_load(path.c_str())) {}
    ~FaiHandle() { if (fai != NULL) fai_destroy(fai); }
    FaiHandle(FaiHandle const&) = delete;
    FaiHandle& operator=(FaiHandle const&) = delete;
  };

  // Upper-case genomic sequence [beg, beg + len) of a chromosome
  inline bool
  fetchSeq(faidx_t* fai, std::string const& chrname, uint64_t const beg, uint64_t const len, std::string& seq) {
    seq.clear();
    if (len == 0) return true;
    hts_pos_t slen = 0;
    char* s = faidx_fetch_seq64(fai, chrname.c_str(), (hts_pos_t) beg, (hts_pos_t) (beg + len - 1), &slen);
    if (s == NULL) return false;
    bool ok = ((uint64_t) slen == len);
    if (ok) {
      seq.assign(s, len);
      for(uint64_t i = 0; i < len; ++i) seq[i] = (char) std::toupper((unsigned char) seq[i]);
    }
    free(s);
    return ok;
  }

  // Genomic sequence of an index hit
  inline bool
  fetchHitContext(faidx_t* fai, std::string const& chrname, uint64_t const chrlen, uint64_t const chrpos, std::string const& hit, uint64_t pre, uint64_t post, std::string& preseq, std::string& postseq) {
    uint64_t m = hit.size();
    if ((m == 0) || (chrpos + m > chrlen)) return false;
    if (pre > chrpos) pre = chrpos;
    if (post > chrlen - chrpos - m) post = chrlen - chrpos - m;
    hts_pos_t slen = 0;
    char* seq = faidx_fetch_seq64(fai, chrname.c_str(), (hts_pos_t) (chrpos - pre), (hts_pos_t) (chrpos + m + post - 1), &slen);
    if (seq == NULL) return false;
    bool ok = ((uint64_t) slen == pre + m + post);
    if (ok) {
      for(uint64_t i = 0; i < (uint64_t) slen; ++i) seq[i] = (char) std::toupper((unsigned char) seq[i]);
      if (hit.compare(0, m, seq + pre, m) != 0) ok = false;
      else {
	preseq.assign(seq, pre);
	postseq.assign(seq + pre + m, post);
      }
    }
    free(seq);
    return ok;
  }

}

#endif
