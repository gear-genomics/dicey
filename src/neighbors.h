#ifndef NEIGHBORS_H
#define NEIGHBORS_H

#include <iostream>
#include <fstream>

#define BOOST_DISABLE_ASSERTS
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

#include <htslib/faidx.h>

#include <set>
#include <string>
#include <vector>


namespace dicey {

template<typename TStrSet>
inline void
_insert(TStrSet& strset, std::string const& s, bool indel) {
  if (!indel) {
    strset.insert(s);
    return;
  }
  bool insertS = true;
  for (typename TStrSet::iterator it = strset.begin(); it != strset.end(); ) {
    if (it->find(s) != std::string::npos) strset.erase(it++);
    else {
      if (s.find(*it) != std::string::npos) insertS = false;
      ++it;
    }
  }
  if (insertS) strset.insert(s);
}

template<typename TAlphabet, typename TStringSet>
inline void
_neighbors(std::string& query, TAlphabet const& alphabet, int32_t const inputdist, int32_t dist, bool indel, int32_t pos, uint32_t maxsize, TStringSet& strset, uint64_t& budget) {
  if (strset.size() >= maxsize) return;
  if (budget == 0) return;
  if (pos < (int32_t) query.size()) {
    if ((dist > 0) && (indel)) {
      // Deletion
      std::string newst = query.substr(0, pos) + query.substr(pos + 1);
      _neighbors(newst, alphabet, inputdist, dist - 1, indel, pos, maxsize, strset, budget);
    }

    // No change
    _neighbors(query, alphabet, inputdist, dist, indel, pos+1, maxsize, strset, budget);

    if (dist > 0) {
      char orig = query[pos];
      for(typename TAlphabet::const_iterator ait = alphabet.begin(); ait != alphabet.end(); ++ait) {
	if (*ait != orig) {
	  query[pos] = *ait;
	  _neighbors(query, alphabet, inputdist, dist - 1, indel, pos+1, maxsize, strset, budget);
	}
      }
      query[pos] = orig;

      if (indel) {
	// Insertion
	for(typename TAlphabet::const_iterator ait = alphabet.begin(); ait != alphabet.end(); ++ait) {
	  std::string newst = query.substr(0, pos) + std::string(1, *ait) + query.substr(pos);
	  _neighbors(newst, alphabet, inputdist, dist - 1, indel, pos + 1, maxsize, strset, budget);
	}
      }
    }
  } else {
    // Only insert true neighbors
    --budget;
    if (dist < inputdist) _insert(strset, query, indel);
  }
}


// Enumerates the neighborhood of query, returns false if the neighborhood is incomplete.
// The number of enumerated candidates is bounded because in edit distance mode the
// string set only keeps the shortest substrings and thus grows slower than the search.
template<typename TAlphabet, typename TStringSet>
inline bool
neighbors(std::string const& query, TAlphabet const& alphabet, int32_t dist, bool indel, uint32_t maxsize, TStringSet& strset) {
  std::string q(query);
  if (dist < 0) dist = 0;
  if (dist > (int32_t) q.size()) dist = q.size();
  _insert(strset, q, indel);
  uint64_t budget = (uint64_t) 100 * (uint64_t) maxsize + 1000;
  _neighbors(q, alphabet, dist, dist, indel, 0, maxsize, strset, budget);
  return ((budget > 0) && (strset.size() < maxsize));
}

// Search order of the forward (0) and reverse (1) neighborhood: sequences contained in the unmodified sequence first
// (with indels the neighborhood keeps only the shortest strings, i.e., substrings of the sequence), then alternating strands
// so that a limit on the number of matches does not favour one strand or drop the exact matches
template<typename TStringSet>
inline void
searchOrder(std::vector<TStringSet> const& fwrv, std::string const& fwd, std::string const& rev, std::vector<std::pair<uint32_t, std::string> >& order) {
  order.clear();
  for(uint32_t pass = 0; pass < 2; ++pass) {
    // First pass: exact sequences, second pass: all other neighbors
    typename TStringSet::const_iterator it0 = fwrv[0].begin();
    typename TStringSet::const_iterator it1 = fwrv[1].begin();
    while ((it0 != fwrv[0].end()) || (it1 != fwrv[1].end())) {
      if (it0 != fwrv[0].end()) {
	if (((fwd.find(*it0) != std::string::npos) ? 0 : 1) == pass) order.push_back(std::make_pair(0, *it0));
	++it0;
      }
      if (it1 != fwrv[1].end()) {
	if (((rev.find(*it1) != std::string::npos) ? 0 : 1) == pass) order.push_back(std::make_pair(1, *it1));
	++it1;
      }
    }
  }
}

}

#endif
