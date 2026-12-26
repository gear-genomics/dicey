#ifndef SILICA_H
#define SILICA_H

#include <iostream>
#include <fstream>
#include <vector>

#define BOOST_DISABLE_ASSERTS
#include <boost/multi_array.hpp>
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

#include "neighbors.h"
#include "align.h"
#include "needle.h"
#include "fmindex.h"
#include "thal.h"
#include "util.h"


namespace dicey
{

  struct SilicaConfig {
    bool indel;
    bool pruneprimer;
    bool hasOutfile;
    
    double cutTemp;
    uint32_t maxProdSize;
    double cutofPen;
    double penDiff;
    double penMis;
    double penLen;
    uint32_t kmer;
    uint32_t distance;
    uint32_t maxNeighborhood;
    uint32_t maxPruneCount;
    uint32_t maxAmplicons;
    // Primer3
    double temp;
    double mv;
    double dv;
    double dna_conc;
    double dntp;
    std::size_t pre_context;
    std::size_t post_context;
    std::size_t max_locations;
    std::string format;
    boost::filesystem::path primer3Config;
    boost::filesystem::path outfile;
    boost::filesystem::path infile;
    boost::filesystem::path genome;
  };
  
  struct PrimerBind {
    uint32_t refIndex;
    uint32_t pos;
    uint32_t primerId;
    bool onFor;
    double temp;
    double perfTemp;
    std::string genome;

    bool operator<(const PrimerBind& b) const {
      if (temp != b.temp) return (temp > b.temp);
      if (refIndex != b.refIndex) return (refIndex < b.refIndex);
      if (pos != b.pos) return (pos < b.pos);
      if (primerId != b.primerId) return (primerId < b.primerId);
      return ((onFor) && (!b.onFor));
    }

  };
  
  struct PcrProduct {
    uint32_t refIndex;
    uint32_t leng;
    uint32_t forPos;
    uint32_t revPos;
    uint32_t forId;
    uint32_t revId;
    double forTemp;
    double revTemp;
    double penalty;

    bool operator<(const PcrProduct& b) const {
      if (penalty != b.penalty) return (penalty < b.penalty);
      if (refIndex != b.refIndex) return (refIndex < b.refIndex);
      if (forPos != b.forPos) return (forPos < b.forPos);
      if (revPos != b.revPos) return (revPos < b.revPos);
      if (forId != b.forId) return (forId < b.forId);
      return (revId < b.revId);
    }
  };
  
  template<typename TConfig, typename TStream>
  inline void
  writeJsonPrimerOut(TConfig const& c, TStream& rcfile, std::vector<std::string> const& qn, std::vector<PrimerBind> const& allp, std::vector<PcrProduct> const& pcrColl, std::vector<std::string> const& pName, std::vector<std::string> const& pSeq, std::vector<std::string> const& msg) {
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
      // Load FASTA index
      faidx_t* fai = fai_load(c.genome.string().c_str());
      
      // Meta information
      rcfile << ",\"meta\":";
      nlohmann::json meta;
      meta["version"] = diceyVersionNumber;
      meta["subcommand"] = "search";
      meta["distance"] = c.distance;
      meta["genome"] = c.genome.string();
      meta["outfile"] = c.outfile.string();
      meta["maxmatches"] = c.max_locations;
      meta["hamming"] = (!c.indel);
      rcfile << meta.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace) << ',';

      rcfile << "\"data\":{";
      rcfile << "\"primers\":[";
      for(uint32_t i = 0; i < allp.size(); ++i) {
	if (i>0) rcfile << ',';
	nlohmann::json j;
	j["Chrom"] = qn[allp[i].refIndex];
	j["Id"] = i;
	j["Tm"] = allp[i].temp;
	j["Pos"] = allp[i].pos + 1;
	j["End"] = allp[i].pos + pSeq[allp[i].primerId].size();	
	if (allp[i].onFor) j["Ori"] = "forward";
	else j["Ori"] = "reverse";
	j["Name"] = pName[allp[i].primerId];
	j["MatchTm"] = allp[i].perfTemp;
	j["Seq"] = pSeq[allp[i].primerId];
	j["Genome"] = allp[i].genome;
	rcfile << j.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
      }
      rcfile << "],";
      rcfile << "\"amplicons\":[";
      for(uint32_t i = 0; i < pcrColl.size(); ++i) {
	if (i>0) rcfile << ',';
	nlohmann::json j;
	j["Chrom"] = qn[pcrColl[i].refIndex];
	j["Id"] = i;
	j["Length"] = pcrColl[i].leng;
	j["Penalty"] = pcrColl[i].penalty;
	j["ForPos"] = pcrColl[i].forPos + 1;
	j["ForEnd"] = pcrColl[i].forPos + pSeq[pcrColl[i].forId].size();
	j["ForTm"] = pcrColl[i].forTemp;
	j["ForName"] = pName[pcrColl[i].forId];
	j["ForSeq"] = pSeq[pcrColl[i].forId];
	j["RevPos"] = pcrColl[i].revPos + 1;
	j["RevEnd"] = pcrColl[i].revPos + pSeq[pcrColl[i].revId].size();
	j["RevTm"] = pcrColl[i].revTemp;
	j["RevName"] = pName[pcrColl[i].revId];
	j["RevSeq"] = pSeq[pcrColl[i].revId];
	int32_t sl = -1;
	char* seq = (fai != NULL) ? faidx_fetch_seq(fai, qn[pcrColl[i].refIndex].c_str(), pcrColl[i].forPos, pcrColl[i].revPos + pSeq[pcrColl[i].revId].size() - 1, &sl) : NULL;
	std::string seqstr;
	if ((seq != NULL) && (sl >= 0)) seqstr = boost::to_upper_copy(std::string(seq));
	j["Seq"] = seqstr;
	rcfile << j.dump(-1, ' ', false, nlohmann::json::error_handler_t::replace);
	if (seq != NULL) free(seq);
      }
      rcfile << "]}";

      // Clean-up
      if (fai != NULL) fai_destroy(fai);
    }
    rcfile << '}' << std::endl;
  }

  
  template<typename TConfig>
  inline void
  jsonPrimerOut(TConfig const& c, std::vector<std::string> const& seqname, std::vector<PrimerBind> const& allp, std::vector<PcrProduct> const& pcrColl, std::vector<std::string> const& pName, std::vector<std::string> const& pSeq, std::vector<std::string> const& msg) {
    if (c.hasOutfile) {
      // Output file
      boost::iostreams::filtering_ostream rcfile;
      rcfile.push(boost::iostreams::gzip_compressor());
      rcfile.push(boost::iostreams::file_sink(c.outfile.string(), std::ios_base::out | std::ios_base::binary));
      writeJsonPrimerOut(c, rcfile, seqname, allp, pcrColl, pName, pSeq, msg);
      rcfile.pop();
    } else {
      writeJsonPrimerOut(c, std::cout, seqname, allp, pcrColl, pName, pSeq, msg);
    }
  }
  


  
  int silica(int argc, char** argv) {
    SilicaConfig c;
    
    // CMD Parameter
    boost::program_options::options_description generic("Generic options");
    generic.add_options()
      ("help,?", "show help message")
      ("genome,g", boost::program_options::value<boost::filesystem::path>(&c.genome), "genome file")
      ("config,i", boost::program_options::value<boost::filesystem::path>(&c.primer3Config)->default_value("./src/primer3_config/"), "primer3 config directory")
      ("outfile,o", boost::program_options::value<boost::filesystem::path>(&c.outfile), "output file")
      ;

    boost::program_options::options_description appr("Approximate Search Options");
    appr.add_options()
      ("kmer,k", boost::program_options::value<uint32_t>(&c.kmer)->default_value(15), "k-mer size")
      ("maxmatches,m", boost::program_options::value<std::size_t>(&c.max_locations)->default_value(10000), "max. number of matches per k-mer")
      ("maxNeighborhood,x", boost::program_options::value<uint32_t>(&c.maxNeighborhood)->default_value(10000), "max. neighborhood size")
      ("distance,d", boost::program_options::value<uint32_t>(&c.distance)->default_value(1), "neighborhood distance")
      ("pruneprimer,q", boost::program_options::value<uint32_t>(&c.maxPruneCount), "prune primer threshold")
      ("hamming,n", "use hamming neighborhood instead of edit distance")
      ("maxamplicons,a", boost::program_options::value<uint32_t>(&c.maxAmplicons)->default_value(10000), "max. number of reported amplicons")
    ;
    
    boost::program_options::options_description score("Parameters for Scoring and Penalty Calculation");
    score.add_options()
      ("cutTemp,c", boost::program_options::value<double>(&c.cutTemp)->default_value(45.0), "min. primer melting temperature")
      ("maxProdSize,l", boost::program_options::value<uint32_t>(&c.maxProdSize)->default_value(15000), "max. PCR Product size")
      ("cutoffPenalty", boost::program_options::value<double>(&c.cutofPen)->default_value(-1.0), "max. penalty for products (-1 = keep all)")
      ("penaltyTmDiff", boost::program_options::value<double>(&c.penDiff)->default_value(0.6), "multiplication factor for deviation of primer Tm penalty")
      ("penaltyTmMismatch", boost::program_options::value<double>(&c.penMis)->default_value(0.4), "multiplication factor for Tm pair difference penalty")
      ("penaltyLength", boost::program_options::value<double>(&c.penLen)->default_value(0.001), "multiplication factor for amplicon length penalty")
      ;

    boost::program_options::options_description tmcalc("Parameters for Tm Calculation");
    tmcalc.add_options()
      ("enttemp", boost::program_options::value<double>(&c.temp)->default_value(37.0), "temperature for entropie and entalpie calculation in Celsius")
      ("monovalent", boost::program_options::value<double>(&c.mv)->default_value(50.0), "concentration of monovalent ions in mMol")
      ("divalent", boost::program_options::value<double>(&c.dv)->default_value(1.5), "concentration of divalent ions in mMol")
      ("dna", boost::program_options::value<double>(&c.dna_conc)->default_value(50.0), "concentration of annealing(!) Oligos in nMol")
      ("dntp", boost::program_options::value<double>(&c.dntp)->default_value(0.6), "the sum  of all dNTPs in mMol")
      ;
    
    boost::program_options::options_description hidden("Hidden options");
    hidden.add_options()
      ("input-file", boost::program_options::value<boost::filesystem::path>(&c.infile), "seq.fasta")
      ;
    
    boost::program_options::positional_options_description pos_args;
    pos_args.add("input-file", -1);
    
    boost::program_options::options_description cmdline_options;
    cmdline_options.add(generic).add(appr).add(score).add(tmcalc).add(hidden);
    boost::program_options::options_description visible_options;
    visible_options.add(generic).add(appr).add(score).add(tmcalc);
    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(pos_args).run(), vm);
    boost::program_options::notify(vm);

    // Check command line arguments
    if ((vm.count("help")) || (!vm.count("input-file")) || (!vm.count("genome"))) {
      std::cout << "Usage: dicey " << argv[0] << " [OPTIONS] -g <ref.fa.gz> sequences.fasta" << std::endl;
      std::cout << visible_options << "\n";
      return -1;
    }
    
    // Cmd switches
    if (!vm.count("hamming")) c.indel = true;
    else c.indel = false;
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
    if (vm.count("pruneprimer")) c.pruneprimer = true;
    else c.pruneprimer = false;

    // DNA Hits
    typedef std::vector<PrimerBind> TPrimerBinds;
    TPrimerBinds allp;
    typedef std::vector<PcrProduct> TPcrProducts;
    TPcrProducts pcrColl;
    std::vector<std::string> msg;
    std::vector<uint32_t> seqlen;
    std::vector<std::string> seqname;
    std::vector<std::string> pName;
    std::vector<std::string> pSeq;

    

    // Check genome
    if (!(boost::filesystem::exists(c.genome) && boost::filesystem::is_regular_file(c.genome) && boost::filesystem::file_size(c.genome))) {
      msg.push_back("Error: Genome does not exist!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }
    
    // Initialize thal arguments
    if ((!boost::filesystem::exists(c.primer3Config)) || (!boost::filesystem::is_directory(c.primer3Config))) {
      msg.push_back("Error: Cannot find primer3 config directory!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    } else {
      c.primer3Config.remove_trailing_separator();
      c.primer3Config += boost::filesystem::path::preferred_separator;
      boost::filesystem::path filePath = c.primer3Config;
      filePath += "tetraloop.dh";
      if (!primer3ConfigComplete(c.primer3Config)) {
	msg.push_back("Error: Config directory path appears to be incorrect!");
	jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
	return 1;
      }
    }
    primer3thal::thal_args a;
    primer3thal::set_thal_default_args(&a);
    a.temponly=1;
    a.type = primer3thal::thal_end1;
    primer3thal::get_thermodynamic_values(c.primer3Config.string().c_str());
    a.temp = c.temp;
    a.mv = c.mv;
    a.dv = c.dv;
    a.dna_conc = c.dna_conc;
    a.dntp = c.dntp;
    
    
    // Fix provided Temperature
    a.temp += primer3thal::ABSOLUTE_ZERO;
    
    // Parse chromosome lengths
    uint32_t nseq = getSeqLenName(c, seqlen, seqname);
    if (!nseq) {
      msg.push_back("Error: Could not retrieve sequence lengths!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }

    // Reference index
    DnaFM fm_index;
    std::string fmerr;
    if (!loadFMIdx(c, fm_index, fmerr)) {
      msg.push_back(fmerr);
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }
    FaiHandle faih(c.genome.string());
    faidx_t* fai = faih.fai;
    if (fai == NULL) {
      msg.push_back("Error: Could not retrieve sequence lengths!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }
    fai_set_cache_size(fai, 16 * 1024 * 1024);
    DnaFM::THits locations;
    
    // Parse input fasta
    if ((!boost::filesystem::exists(c.infile)) || (boost::filesystem::is_directory(c.infile))) {
      msg.push_back("Error: Input fasta file is missing!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }
    if (c.kmer < 10) {
      msg.push_back("Error: The k-mer size needs to be at least 10!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }
    if (c.distance >= c.kmer) {
      c.distance = c.kmer - 1;
      msg.push_back("Warning: Distance was adjusted to the k-mer length!");
    }
    if (c.maxNeighborhood == 0) c.maxNeighborhood = 1;
    std::ifstream fafile(c.infile.string().c_str());
    uint32_t numRecords = 0;
    if (fafile.good()) {
      std::string fan;
      std::string tmpfasta;
      std::string line;
      bool inRecord = false;
      // Adds the current FASTA record to the primers
      auto addPrimer = [&]() {
	++numRecords;
	std::string inseq = replaceNonDna(tmpfasta, msg);
	if ((inseq.size() < 10) || (inseq.size() < c.kmer)) {
	  msg.push_back("Warning: Primer " + fan + " is shorter than 10 nucleotides or shorter than the selected k-mer length and was skipped!");
	  return;
	}
	if (inseq.size() > 60) {
	  msg.push_back("Warning: Primer " + fan + " is longer than 60 nucleotides and was skipped!");
	  return;
	}
	if (c.pruneprimer) {
	  std::string qr = inseq.substr(inseq.size() - c.kmer);
	  if (fm_index.count(qr.begin(), qr.end()) > c.maxPruneCount) return;
	  reverseComplement(qr);
	  if (fm_index.count(qr.begin(), qr.end()) > c.maxPruneCount) return;
	}
	pName.push_back(fan);
	pSeq.push_back(inseq);
      };
      while(std::getline(fafile, line)) {
	line = trimSpace(line);
	if (line.empty()) continue;
	if (line[0] == '>') {
	  if (inRecord) addPrimer();
	  inRecord = true;
	  tmpfasta.clear();
	  fan = trimSpace(line.substr(1));
	} else if (inRecord) tmpfasta += boost::to_upper_copy(removeSpace(line));
      }
      if (inRecord) addPrimer();
    }
    if (numRecords == 0) {
      msg.push_back("Error: Input file does not contain a primer sequence in FASTA format!");
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
      return 1;
    }
    
    // Define alphabet
    typedef std::set<char> TAlphabet;
    char tmp[] = {'A', 'C', 'G', 'T'};
    TAlphabet alphabet(tmp, tmp + sizeof(tmp) / sizeof(tmp[0]));

    // Set prefix and suffix context based on (possibly adjusted) edit distance
    c.pre_context = 0;
    c.post_context = 0;
    if (c.indel) {
      c.pre_context += c.distance;
      c.post_context += c.distance;
    }
    
    // Query FM-Index
    typedef std::vector<TPrimerBinds> TChrPrimerBinds;
    TChrPrimerBinds forBind(nseq, TPrimerBinds());
    TChrPrimerBinds revBind(nseq, TPrimerBinds());
    for(uint32_t primerId = 0; primerId < pSeq.size(); ++primerId) {
      // Thermodynamic calculation
      std::string forQuery = pSeq[primerId];
      std::string revQuery = pSeq[primerId];
      reverseComplement(revQuery);
      primer3thal::oligo1 = (unsigned char*) forQuery.c_str();
      primer3thal::oligo2 = (unsigned char*) revQuery.c_str();
      primer3thal::thal_results oi;
      bool thalsuccess1 = primer3thal::thal(primer3thal::oligo1, primer3thal::oligo2, &a, &oi);
      if ((!thalsuccess1) || (oi.temp == primer3thal::THAL_ERROR_SCORE)) {
	msg.push_back("Error: Thermodynamical calculation failed!");
	jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
	return 1;
      }
      double matchTemp = oi.temp;

      // Enumerate neighbors
      typedef std::set<std::string> TStringSet;
      typedef std::vector<TStringSet> TFwdRevSearchSets;
      TFwdRevSearchSets fwrv(2, TStringSet());
      std::string sequence = pSeq[primerId];
      sequence = sequence.substr(sequence.size() - c.kmer);
      bool complete = neighbors(sequence, alphabet, c.distance, c.indel, c.maxNeighborhood, fwrv[0]);
      std::string revSequence = sequence;
      reverseComplement(revSequence);
      if (!neighbors(revSequence, alphabet, c.distance, c.indel, c.maxNeighborhood, fwrv[1])) complete = false;
      if (!complete) {
	std::string m = "Warning: Neighborhood size exceeds " + boost::lexical_cast<std::string>(c.maxNeighborhood) + " candidates. Only first " + boost::lexical_cast<std::string>(c.maxNeighborhood) + " neighbors are searched, results are likely incomplete!";
	msg.push_back(m);
      }

      // Search
      uint32_t hits = 0;
      typedef std::pair<uint32_t, uint32_t> TRefPosPair;
      typedef std::set<TRefPosPair> TUniquePrimerHits;
      std::vector<TUniquePrimerHits> uphit(2, TUniquePrimerHits());
      std::vector<std::pair<uint32_t, std::string> > order;
      searchOrder(fwrv, sequence, revSequence, order);
      uint64_t primerLen = forQuery.size();
      for(uint32_t oi = 0; ((oi < order.size()) && (hits < c.max_locations)); ++oi) {
	uint32_t fwrvidx = order[oi].first;
	std::string const& query = order[oi].second;
	std::size_t m = query.size();
	if (m == 0) continue;
	std::size_t occs = fm_index.count(query.begin(), query.end());
	if (occs == 0) continue;
	fm_index.locate(query.begin(), query.end(), locations);
	std::sort(locations.begin(), locations.end());
	for(std::size_t i = 0; ((i < std::min(occs, c.max_locations)) && (hits < c.max_locations)); ++i) {
	  ++hits;
	  int64_t bestPos = locations[i];
	  int64_t cumsum = 0;
	  uint32_t refIndex = 0;
	  for(; (refIndex + 1 < seqlen.size()) && (bestPos >= cumsum + seqlen[refIndex]); ++refIndex) cumsum += seqlen[refIndex];
	  uint64_t hitpos = bestPos - cumsum;
	  uint64_t chrlen = seqlen[refIndex] - 1;

	  // Genomic start and end of the searched k-mer
	  uint64_t seedStart = hitpos;
	  uint64_t seedEnd = hitpos + m;
	  if (c.indel) {
	    // The index hit is a substring of the k-mer, align the k-mer to the surrounding sequence
	    std::string pre;
	    std::string post;
	    if (!fetchHitContext(fai, seqname[refIndex], chrlen, hitpos, query, c.pre_context, c.post_context, pre, post)) {
	      msg.push_back("Error: Genomic sequence cannot be retrieved, the FM-Index does not match the genome!");
	      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
	      return 1;
	    }
	    std::string window = pre + query + post;
	    DnaScore<int32_t> sc(0, -1, -1, -1);
	    typedef boost::multi_array<char, 2> TAlign;
	    AlignConfig<false, true> global;
	    TAlign align;
	    needle(window, (fwrvidx ? revSequence : sequence), align, global, sc);
	    uint32_t ncol = align.shape()[1];
	    uint32_t firstCol = ncol;
	    uint32_t lastCol = 0;
	    for(uint32_t j = 0; j < ncol; ++j) {
	      if (align[1][j] != '-') {
		if (firstCol == ncol) firstCol = j;
		lastCol = j;
	      }
	    }
	    if (firstCol == ncol) continue;
	    uint64_t refBefore = 0;
	    uint64_t refThrough = 0;
	    for(uint32_t j = 0; j <= lastCol; ++j) {
	      if (align[0][j] != '-') {
		if (j < firstCol) ++refBefore;
		++refThrough;
	      }
	    }
	    seedStart = (hitpos - pre.size()) + refBefore;
	    seedEnd = (hitpos - pre.size()) + refThrough;
	  }

	  // Binding site of the entire primer, anchored at its 3' end. Sites that overhang a chromosome end are dropped.
	  uint64_t start = seedStart;
	  if (fwrvidx == 0) {
	    if (seedEnd < primerLen) continue;
	    start = seedEnd - primerLen;
	  }
	  if (start + primerLen > chrlen) continue;
	  if (!uphit[fwrvidx].insert(std::make_pair(refIndex, (uint32_t) start)).second) continue;
	  std::string site;
	  if (!fetchSeq(fai, seqname[refIndex], start, primerLen, site)) {
	    msg.push_back("Error: Genomic sequence cannot be retrieved, the FM-Index does not match the genome!");
	    jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
	    return 1;
	  }

	  // Without indels the index hit is part of the binding site
	  if ((!c.indel) && (site.compare((fwrvidx == 0) ? (primerLen - m) : 0, m, query) != 0)) {
	    msg.push_back("Error: Genomic sequence cannot be retrieved, the FM-Index does not match the genome!");
	    jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
	    return 1;
	  }

	  // Thermodynamic calculation of the primer and the strand it binds to
	  std::string target(site);
	  if (fwrvidx == 0) reverseComplement(target);
	  primer3thal::oligo1 = (unsigned char*) forQuery.c_str();
	  primer3thal::oligo2 = (unsigned char*) target.c_str();
	  primer3thal::thal_results o;
	  bool thalsuccess = primer3thal::thal(primer3thal::oligo1, primer3thal::oligo2, &a, &o);
	  if ((!thalsuccess) || (o.temp == primer3thal::THAL_ERROR_SCORE)) {
	    msg.push_back("Error: Thermodynamical calculation failed!");
	    jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
	    return 1;
	  }

	  // Suitable match?
	  if (o.temp > c.cutTemp) {
	    PrimerBind prim;
	    prim.refIndex = refIndex;
	    prim.temp = o.temp;
	    prim.perfTemp = matchTemp;
	    prim.primerId = primerId;
	    prim.genome = site;
	    prim.pos = start;
	    if (fwrvidx) {
	      prim.onFor = false;
	      revBind[refIndex].push_back(prim);
	    } else {
	      prim.onFor = true;
	      forBind[refIndex].push_back(prim);
	    }
	  }
	}
      }
      if (hits >= c.max_locations) {
	std::string m = "Warning: More than " + boost::lexical_cast<std::string>(c.max_locations) + " matches found. Only first " + boost::lexical_cast<std::string>(c.max_locations) + " matches are reported, results are likely incomplete!";
	msg.push_back(m);
      }
    }

    // Collect all primers
    for(uint32_t refIndex = 0; refIndex < nseq; ++refIndex) {
      allp.insert( allp.end(), forBind[refIndex].begin(), forBind[refIndex].end() );
      allp.insert( allp.end(), revBind[refIndex].begin(), revBind[refIndex].end() );
    }
    
    // Sort by temperature
    std::sort(allp.begin(), allp.end());
    
    // Search PCR amplicons
    if (c.pruneprimer) jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
    else {
      // Bound the memory for primers that bind to repeats
      std::size_t maxCollect = std::max((std::size_t) c.maxAmplicons, (std::size_t) 5000000);
      bool tooManyAmplicons = false;
      for(uint32_t refIndex = 0; refIndex < nseq; ++refIndex) {
	std::vector<std::pair<uint32_t, uint32_t> > rvByPos;
	rvByPos.reserve(revBind[refIndex].size());
	for(uint32_t k = 0; k < revBind[refIndex].size(); ++k) rvByPos.push_back(std::make_pair(revBind[refIndex][k].pos, k));
	std::sort(rvByPos.begin(), rvByPos.end());
	std::vector<uint32_t> rvPos(rvByPos.size());
	for(uint32_t k = 0; k < rvByPos.size(); ++k) rvPos[k] = rvByPos[k].first;
	std::vector<uint32_t> cand;
	for(TPrimerBinds::iterator fw = forBind[refIndex].begin(); fw != forBind[refIndex].end(); ++fw) {
	  std::vector<uint32_t>::iterator loIt = std::upper_bound(rvPos.begin(), rvPos.end(), fw->pos);
	  std::vector<uint32_t>::iterator hiIt;
	  uint64_t hiBound = (uint64_t) fw->pos + (uint64_t) c.maxProdSize;
	  if (hiBound >= ((uint64_t) 1 << 32)) hiIt = rvPos.end();
	  else hiIt = std::upper_bound(rvPos.begin(), rvPos.end(), (uint32_t) hiBound);
	  cand.clear();
	  for(std::vector<uint32_t>::iterator pit = loIt; pit != hiIt; ++pit) cand.push_back(rvByPos[pit - rvPos.begin()].second);
	  std::sort(cand.begin(), cand.end());
	  for(std::vector<uint32_t>::iterator cit = cand.begin(); cit != cand.end(); ++cit) {
	    TPrimerBinds::iterator rv = revBind[refIndex].begin() + (*cit);
	    if ((rv->pos > fw->pos) && (rv->pos + pSeq[rv->primerId].size() - fw->pos <= c.maxProdSize)) {
	      PcrProduct pcrProd;
	      pcrProd.refIndex = refIndex;
	      pcrProd.forPos = fw->pos;
	      pcrProd.forTemp = fw->temp;
	      pcrProd.forId = fw->primerId;
	      pcrProd.revPos = rv->pos;
	      pcrProd.revTemp = rv->temp;
	      pcrProd.revId = rv->primerId;
	      pcrProd.leng = (rv->pos + pSeq[pcrProd.revId].size()) - fw->pos;

	      // Calculate Penalty
	      double pen = (fw->perfTemp - fw->temp) * c.penDiff;
	      if (pen < 0) pen = 0;
	      double bpen = (rv->perfTemp - rv->temp) * c.penDiff;
	      if (bpen > 0) pen += bpen;
	      pen += std::abs(fw->temp - rv->temp) * c.penMis;
	      pen += pcrProd.leng * c.penLen;
	      pcrProd.penalty = pen;
	      if ((c.cutofPen < 0) || (pen < c.cutofPen)) {
		if (pcrColl.size() < maxCollect) pcrColl.push_back(pcrProd);
		else tooManyAmplicons = true;
	      }
	    }
	  }
	}
      }
      
      // Sort by penalty
      std::sort(pcrColl.begin(), pcrColl.end());
      if (pcrColl.size() > c.maxAmplicons) {
	pcrColl.resize(c.maxAmplicons);
	tooManyAmplicons = true;
      }
      if (tooManyAmplicons) msg.push_back("Warning: More than " + boost::lexical_cast<std::string>(c.maxAmplicons) + " amplicons found. Only the " + boost::lexical_cast<std::string>(c.maxAmplicons) + " amplicons with the lowest penalty are reported, for a very large number of amplicons this selection is incomplete!");
      
      // Output amplicons
      jsonPrimerOut(c, seqname, allp, pcrColl, pName, pSeq, msg);
    }
    
    // Clean-up
    primer3thal::destroy_thal_structures();
    
    return 0;
  }

}

#endif
