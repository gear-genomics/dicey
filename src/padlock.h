#ifndef PADLOCK_H
#define PADLOCK_H

#include <iostream>
#include <fstream>
#include <vector>
#include <sstream>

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
#include <boost/random/mersenne_twister.hpp>
#include <boost/random/uniform_int_distribution.hpp>

#include <htslib/faidx.h>

#include "neighbors.h"
#include "align.h"
#include "needle.h"
#include "thal.h"
#include "util.h"
#include "gtf.h"
#include "fmindex.h"


namespace dicey
{

  struct PadlockConfig {
    typedef std::set<std::string> TGeneSet;
    
    bool json;
    bool indel;
    bool armMode;
    bool overlapping;
    bool computeAll;
    bool inputFasta;
    bool absent;
    uint32_t distance;
    uint32_t armlen;
    uint32_t tmdiff;
    double temp;
    double mv;
    double dv;
    double dna_conc;
    double dntp;
    double mingcth;
    double maxgcth;
    std::string ucscDB;
    std::string anchor;
    std::string spacerleft;
    std::string spacerright;
    std::string feature;
    std::string idname;
    TGeneSet geneset;
    std::vector<std::string> chrname;
    std::map<std::string, int32_t> nchr;
    boost::filesystem::path gtfFile;
    boost::filesystem::path barcodes;
    boost::filesystem::path primer3Config;
    boost::filesystem::path outfile;
    boost::filesystem::path jsonfile;
    boost::filesystem::path genome;
    boost::filesystem::path infile;
  };

  inline void
  guessUcscDb(PadlockConfig& c) {
    std::string fn = c.genome.stem().string();
    if (fn.find("GRCh37") != std::string::npos) c.ucscDB = "hg19";
    else if (fn.find("GRCh38") != std::string::npos) c.ucscDB = "hg38";
    else if (fn.find("GRCz10") != std::string::npos) c.ucscDB = "danRer10";
    else if (fn.find("WBcel235") != std::string::npos) c.ucscDB = "ce11";
    else if (fn.find("BDGP6") != std::string::npos) c.ucscDB = "dm6";
    else if (fn.find("GRCm38") != std::string::npos) c.ucscDB = "mm10";
    else if (fn.find("MEDAKA1") != std::string::npos) c.ucscDB = "oryLat2";
    else if (fn.find("TAIR10") != std::string::npos) c.ucscDB = "hub_1936559_araTha1";
    else if (fn.find("Saccharomyces_cerevisiae.R64") != std::string::npos) c.ucscDB = "sacCer3";
    else c.ucscDB = "Unknown";
  }

  inline void
  _outputGeneCodes() {
    // Generate all possible codes
    std::vector<std::string> geneCodes;
    std::vector<char> genealph;
    for(uint32_t i = 1; i < 5; ++i) genealph.push_back(boost::lexical_cast<char>(i));
    generateGeneCode(genealph, "", 6, geneCodes);

    // Pick at random
    boost::random::mt19937 gen;
    boost::random::uniform_int_distribution<> dist(0, geneCodes.size() - 1);
    boost::random::uniform_int_distribution<> deplete(0, 100);
    uint32_t maxCodes = 500;
    uint32_t minham = 2;
    std::vector<std::string> selected;
    uint32_t iterations = 0;
    while (selected.size() < maxCodes) {
      ++iterations;
      if (iterations % 10000000 == 0) std::cerr << "Iteration: " << iterations << std::endl;
      int32_t idx = dist(gen);
      std::set<char> diversity;
      int32_t onecount = 0;
      for(uint32_t k = 0; k < geneCodes[idx].size(); ++k) {
	diversity.insert(geneCodes[idx][k]);
	if (geneCodes[idx][k] == '1') ++onecount;
      }
      // Check diversity
      if (diversity.size() < 3) continue;
      // Deplete 1
      if (deplete(gen) > 100 - onecount * 49) continue;
      // Check hamming
      bool validham = true;
      for(uint32_t i = 0; i < selected.size(); ++i) {
	uint32_t ham = 0;
	for(uint32_t k = 0; k < geneCodes[idx].size(); ++k) {
	  if (geneCodes[idx][k] != selected[i][k]) ++ham;
	}
	if (ham < minham) {
	  validham = false;
	  break;
	}
      }
      if (validham) selected.push_back(geneCodes[idx]);
    }

    for(uint32_t i = 0; i < selected.size(); ++i) {
      std::cout << selected[i] << std::endl;
    }
  }
      

  template<typename TConfig>
  inline int32_t
  runPadlock(TConfig& c) {
#ifdef PROFILE
    ProfilerStart("dicey.prof");
#endif

    // Parameters
    uint32_t maxNeighborHits = 1;  // Only actual sequence gives a hit
    if (c.indel) maxNeighborHits = c.distance + 1; // the arm contains distance + 1 of the shortest neighbors, e.g., first base deletion and last base deletion
    if ((c.inputFasta) && (c.absent)) maxNeighborHits = 0;
    uint32_t expSeqHits = 1; // Only actual arm gives a hit
    if ((c.inputFasta) && (c.absent)) expSeqHits = 0; // FASTA seq. input not part of reference
    double armTMDiff = c.tmdiff;
    double minGC = c.mingcth;
    double maxGC = c.maxgcth;
    
    // Initialize thal arguments
    if ((!boost::filesystem::exists(c.primer3Config)) || (!boost::filesystem::is_directory(c.primer3Config))) {
      std::cerr << "Error: Cannot find primer3 config directory!" << std::endl;
      return 1;
    } else {
      c.primer3Config.remove_trailing_separator();
      c.primer3Config += boost::filesystem::path::preferred_separator;
      boost::filesystem::path filePath = c.primer3Config;
      filePath += "tetraloop.dh";
      if (!primer3ConfigComplete(c.primer3Config)) {
	std::cerr << "Error: Config directory path appears to be incorrect!" << std::endl;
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
            
    // Parse exons
    typedef std::vector<IntervalLabel> TChromosomeRegions;
    typedef std::vector<TChromosomeRegions> TGenomicRegions;
    TGenomicRegions gRegions;
    typedef std::vector<GeneInfo> TGeneInfo;
    TGeneInfo geneInfo;
    gRegions.resize(c.nchr.size(), TChromosomeRegions());
    if (c.inputFasta) {
      // FASTA input
      if (parseFastaSeqs(c, gRegions, geneInfo) < 0) {
	std::cerr << "Error: Input FASTA file cannot be read!" << std::endl;
	return 1;
      }
    } else {
      // Gene list
      if (parseGTF(c, gRegions, geneInfo) < 0) return 1;

      // Check all genes have been found
      typename PadlockConfig::TGeneSet gtfSet;
      for(uint32_t i = 0; i < geneInfo.size(); ++i) gtfSet.insert(geneInfo[i].id);
      for(typename PadlockConfig::TGeneSet::const_iterator it = c.geneset.begin(); it != c.geneset.end(); ++it) {
	if (gtfSet.find(*it) == gtfSet.end()) {
	  std::cerr << ("Error: Gene/transcript name does not exist in GTF file or the transcript biotype is not protein coding: " + (*it)) << std::endl;
	  return 1;
	}
      }
    }

    // Load barcodes
    std::cout << '[' << boost::posix_time::to_simple_string(boost::posix_time::second_clock::local_time()) << "] " << "Load barcodes" << std::endl;
    uint32_t numBarcodes = 0;
    if (!numBarcodes) {
      // Open barcode file
      std::ifstream barFile;
      boost::iostreams::filtering_streambuf<boost::iostreams::input> dataIn;
      if (is_gz(c.barcodes)) {
	barFile.open(c.barcodes.string().c_str(), std::ios_base::in | std::ios_base::binary);
	dataIn.push(boost::iostreams::gzip_decompressor(), 16*1024);
      } else barFile.open(c.barcodes.string().c_str(), std::ios_base::in);
      dataIn.push(barFile);
      std::istream instream(&dataIn);
      std::string line;
      std::string colcode;
      std::string barcode;
      bool inRecord = false;
      bool validBarcodes = true;
      // Assigns the current FASTA record to the next gene
      auto addBarcode = [&]() {
	if (numBarcodes < geneInfo.size()) {
	  if ((!isDna(barcode)) || (barcode.size() > 60)) {
	    std::cerr << "Error: Barcode " << colcode << " is not a DNA sequence (A, C, G, T) of at most 60 nucleotides!" << std::endl;
	    validBarcodes = false;
	  }
	  geneInfo[numBarcodes].barcode = barcode;
	  geneInfo[numBarcodes].code = colcode;
	  ++numBarcodes;
	}
      };
      while ((validBarcodes) && (numBarcodes < geneInfo.size()) && (std::getline(instream, line))) {
	line = trimSpace(line);
	if (line.empty()) continue;
	if (line[0] == '>') {
	  if (inRecord) addBarcode();
	  inRecord = true;
	  colcode = trimSpace(line.substr(1));
	  barcode.clear();
	} else if (inRecord) barcode += boost::to_upper_copy(removeSpace(line));
      }
      if ((validBarcodes) && (inRecord)) addBarcode();
      dataIn.pop();
      if (is_gz(c.barcodes)) dataIn.pop();
      barFile.close();
      if (!validBarcodes) return 1;
    }
    if (numBarcodes < geneInfo.size()) {
      std::cerr << "Error: Only " << numBarcodes << " barcodes available for " << geneInfo.size() << " genes, please provide more barcodes!" << std::endl;
      return 1;
    }

    // Reference index
    DnaFM fm_index;
    std::string fmerr;
    if (!loadFMIdx(c, fm_index, fmerr)) {
      std::cerr << fmerr << std::endl;
      return 1;
    }

    // Define alphabet
    typedef std::set<char> TAlphabet;
    char tmp[] = {'A', 'C', 'G', 'T'};
    TAlphabet alphabet(tmp, tmp + sizeof(tmp) / sizeof(tmp[0]));

    // Check that the output files can be created
    if (!std::ofstream(c.outfile.string().c_str()).good()) {
      std::cerr << "Error: Output file cannot be created: " << c.outfile.string() << std::endl;
      return 1;
    }
    if ((c.json) && (!std::ofstream(c.jsonfile.string().c_str(), std::ios_base::out | std::ios_base::binary).good())) {
      std::cerr << "Error: Output file cannot be created: " << c.jsonfile.string() << std::endl;
      if (boost::filesystem::is_regular_file(c.outfile)) boost::filesystem::remove(c.outfile);
      return 1;
    }

    // JSON output
    boost::iostreams::filtering_ostream rcfile;
    bool firstRec = true;
    if (c.json) {
      rcfile.push(boost::iostreams::gzip_compressor());
      rcfile.push(boost::iostreams::file_sink(c.jsonfile.string(), std::ios_base::out | std::ios_base::binary));
      rcfile << "{";
      rcfile << "\"errors\": [],";
      // Meta information
      rcfile << "\"meta\":";
      nlohmann::json meta;
      meta["version"] = diceyVersionNumber;
      meta["subcommand"] = "padlock";
      meta["armlength"] = c.armlen;
      meta["distance"] = c.distance;
      meta["distance"] = c.distance;
      meta["genome"] = c.genome.string();
      meta["infile"] = c.infile.string();
      meta["outfile"] = c.outfile.string();
      meta["barcodes"] = c.barcodes.string();
      meta["gtf"] = c.gtfFile.string();
      meta["jsonfile"] = c.jsonfile.string();
      meta["hamming"] = (!c.indel);
      rcfile << jsonText(meta) << ',';
      rcfile << "\"data\":{";
      rcfile << "\"columns\": [";
      rcfile << "\"Gene\", \"Symbol\", \"Code\", \"Position\", \"UCSC\", \"Strand\", \"FeatureCoordinates\", \"ProbeSeq\", \"SpacerLeft\", \"AnchorSeq\", \"BarcodeSeq\", \"SpacerRight\", \"PadlockSeq\", \"Arm1TM\", \"Arm2TM\", \"BarcodeTM\", \"ProbeTM\", \"Arm1GC\", \"Arm2GC\", \"BarcodeGC\", \"ProbeGC\"";
      rcfile << "]," << std::endl;
      rcfile << "\"rows\": [" << std::endl;
    }
    
    // Outfile
    std::cout << '[' << boost::posix_time::to_simple_string(boost::posix_time::second_clock::local_time()) << "] " << "Compute padlocks" << std::endl;
    std::ofstream ofile(c.outfile.string().c_str());
    ofile << "Gene\tSymbol\tCode\tPosition\tUCSC\tStrand\tFeatureCoordinates\tProbeSeq\tSpacerLeft\tAnchorSeq\tBarcodeSeq\tSpacerRight\tPadlockSeq\tArm1TM\tArm2TM\tBarcodeTM\tProbeTM\tArm1GC\tArm2GC\tBarcodeGC\tProbeGC" << std::endl;
    // Parse chromosomes
    faidx_t* fai;
    if (c.inputFasta) fai = fai_load(c.infile.string().c_str());
    else fai = fai_load(c.genome.string().c_str());
    // A failed run does not leave incomplete output files behind
    auto abortRun = [&](std::string const& errmsg) {
      std::cerr << errmsg << std::endl;
      ofile.close();
      if (boost::filesystem::is_regular_file(c.outfile)) boost::filesystem::remove(c.outfile);
      if (c.json) {
	rcfile.reset();
	if (boost::filesystem::is_regular_file(c.jsonfile)) boost::filesystem::remove(c.jsonfile);
      }
      if (fai != NULL) fai_destroy(fai);
      return 1;
    };
    if (fai == NULL) return abortRun("Error: FASTA index cannot be loaded!");
    bool incompleteNeighbors = false;
    uint32_t targetlen = 2 * c.armlen;
    for(uint32_t refIndex = 0; refIndex < c.nchr.size(); ++refIndex) {
      for(uint32_t i = 0; i < gRegions[refIndex].size(); ++i) {
	// Features cannot extend beyond the chromosome end
	int32_t chrLen = faidx_seq_len(fai, c.chrname[refIndex].c_str());
	if (gRegions[refIndex][i].end > chrLen) gRegions[refIndex][i].end = chrLen;
	if (gRegions[refIndex][i].start >= gRegions[refIndex][i].end) continue;
	int32_t seqlen = -1;
	char* seq = faidx_fetch_seq(fai, c.chrname[refIndex].c_str(), gRegions[refIndex][i].start, gRegions[refIndex][i].end - 1, &seqlen);
	if ((seq == NULL) || (seqlen < 0)) {
	  std::cerr << "Warning: Could not fetch sequence for " << c.chrname[refIndex] << ":" << gRegions[refIndex][i].start + 1 << "-" << gRegions[refIndex][i].end << "!" << std::endl;
	  if (seq != NULL) free(seq);
	  continue;
	}
	std::string exonseq = boost::to_upper_copy(std::string(seq));
	if (gRegions[refIndex][i].strand == '-') revcomplement(exonseq);
	uint32_t exonlen = exonseq.size();
	if (exonlen >= targetlen) {
	  std::string rexonseq(exonseq);
	  revcomplement(rexonseq);
	  std::size_t nextBad = exonseq.find_first_not_of("ACGT");
	  for(uint32_t k = 0; k < (exonlen - targetlen + 1); ++k) {
	    // Probes are designed for unambiguous sequence only
	    if ((nextBad != std::string::npos) && (nextBad < k)) nextBad = exonseq.find_first_not_of("ACGT", k);
	    if ((nextBad != std::string::npos) && (nextBad < k + targetlen)) continue;

	    // Arm1
	    std::string arm1 = exonseq.substr(k, c.armlen);
	    double arm1GC = gccontent(arm1);
	    if ((arm1GC < minGC) || (arm1GC > maxGC)) continue;
	    std::string rarm1 = rexonseq.substr(exonlen - c.armlen - k, c.armlen);
	    primer3thal::oligo1 = (unsigned char*) arm1.c_str();
	    primer3thal::oligo2 = (unsigned char*) rarm1.c_str();
	    primer3thal::thal_results oiarm1;
	    bool thalsuccess1 = primer3thal::thal(primer3thal::oligo1, primer3thal::oligo2, &a, &oiarm1);
	    if ((!thalsuccess1) || (oiarm1.temp == primer3thal::THAL_ERROR_SCORE)) {
	      free(seq);
	      return abortRun("Error: Thermodynamical calculation failed!");
	    }
	    double arm1TM = oiarm1.temp;
	    double armTMMax = 93 + arm1GC - 675.0 / c.armlen;  // ideal 81.5 instead of 93
	    if (arm1TM > armTMMax) continue;
	    
	    // Arm2
	    std::string arm2 = exonseq.substr(k + c.armlen, c.armlen);
	    double arm2GC = gccontent(arm2);
	    if ((arm2GC < minGC) || (arm2GC > maxGC)) continue;
	    std::string rarm2 = rexonseq.substr(exonlen - c.armlen - (k + c.armlen), c.armlen);
	    primer3thal::oligo1 = (unsigned char*) arm2.c_str();
	    primer3thal::oligo2 = (unsigned char*) rarm2.c_str();
	    primer3thal::thal_results oiarm2;
	    bool thalsuccess2 = primer3thal::thal(primer3thal::oligo1, primer3thal::oligo2, &a, &oiarm2);
	    if ((!thalsuccess2) || (oiarm2.temp == primer3thal::THAL_ERROR_SCORE)) {
	      free(seq);
	      return abortRun("Error: Thermodynamical calculation failed!");
	    }
	    double arm2TM = oiarm2.temp;
	    armTMMax = 93 + arm2GC - 675.0 / c.armlen;
	    if ((arm2TM > armTMMax) || (std::abs(arm1TM - arm2TM) > armTMDiff)) continue;
	    
	    // Probe
	    std::string probe = exonseq.substr(k, targetlen);
	    double probeGC = gccontent(probe);
	    if ((probeGC < minGC) || (probeGC > maxGC)) continue;
	    std::string rprobe = rexonseq.substr(exonlen - targetlen - k, targetlen);
	    primer3thal::oligo1 = (unsigned char*) probe.c_str();
	    primer3thal::oligo2 = (unsigned char*) rprobe.c_str();
	    primer3thal::thal_results oiprobe;
	    bool thalsuccess3 = primer3thal::thal(primer3thal::oligo1, primer3thal::oligo2, &a, &oiprobe);
	    if ((!thalsuccess3) || (oiprobe.temp == primer3thal::THAL_ERROR_SCORE)) {
	      free(seq);
	      return abortRun("Error: Thermodynamical calculation failed!");
	    }
	    double probeTM = oiprobe.temp;
	    double probeTMMin = 81.5 + probeGC - 675.0 / (2 * c.armlen);
	    double probeTMMax = probeTMMin + 10;    
	    if ((probeTM < probeTMMin) || (probeTM > probeTMMax)) continue;

	    // Make sure the arms are unique
	    std::size_t ucount1 = fm_index.count(arm1.begin(), arm1.end());
	    ucount1 += fm_index.count(rarm1.begin(), rarm1.end());
	    if ((c.armMode) && (ucount1 > expSeqHits)) continue;
	    std::size_t ucount2 = fm_index.count(arm2.begin(), arm2.end());
	    ucount2 += fm_index.count(rarm2.begin(), rarm2.end());
	    if ((c.armMode) && (ucount2 > expSeqHits)) continue;

	    // Probe mode: At least one arm unique
	    if ((!c.armMode) && (ucount1 > expSeqHits) && (ucount2 > expSeqHits)) continue;
	    
	    // Search neighbors of arm1
	    if (c.distance > 0) {
	      typedef std::set<std::string> TStringSet;
	      typedef std::vector<TStringSet> TFwdRevSearchSets;
	      TFwdRevSearchSets fwrv(2, TStringSet());
	      if (!neighbors(arm1, alphabet, c.distance, c.indel, 10000, fwrv[0])) incompleteNeighbors = true;  // X-bp difference, at most 10000 neighbors
	      if (!neighbors(rarm1, alphabet, c.distance, c.indel, 10000, fwrv[1])) incompleteNeighbors = true;
	    
	      std::vector<uint32_t> hits(2, 0);
	      //std::cerr << gRegions[refIndex][i].strand << ',' << arm1 << ',' << rarm1 << std::endl;
	      for(uint32_t fwrvidx = 0; fwrvidx < fwrv.size(); ++fwrvidx) {
		for(typename TStringSet::const_iterator it = fwrv[fwrvidx].begin(); ((it != fwrv[fwrvidx].end()) && (hits[0] + hits[1] <= maxNeighborHits)); ++it) {
		  std::string query = *it;
		  std::size_t occs = fm_index.count(query.begin(), query.end());
		  //if (occs > 0) std::cerr << *it << ',' << occs << std::endl;
		  hits[fwrvidx] += occs;
		}
	      }
	      if ((c.armMode) && (hits[0] + hits[1] > maxNeighborHits)) continue;
	    
	      // Search neighbors of arm2
	      fwrv.clear();
	      fwrv.resize(2, TStringSet());
	      if (!neighbors(arm2, alphabet, c.distance, c.indel, 10000, fwrv[0])) incompleteNeighbors = true;  // 1-bp difference, at most 10000 neighbors
	      if (!neighbors(rarm2, alphabet, c.distance, c.indel, 10000, fwrv[1])) incompleteNeighbors = true;
	      std::vector<uint32_t> hitsOther(2, 0);
	      for(uint32_t fwrvidx = 0; fwrvidx < fwrv.size(); ++fwrvidx) {
		for(typename TStringSet::const_iterator it = fwrv[fwrvidx].begin(); ((it != fwrv[fwrvidx].end()) && (hitsOther[0] + hitsOther[1] <= maxNeighborHits)); ++it) {
		  std::string query = *it;
		  std::size_t occs = fm_index.count(query.begin(), query.end());
		  hitsOther[fwrvidx] += occs;
		}
	      }
	      if ((c.armMode) && (hitsOther[0] + hitsOther[1] > maxNeighborHits)) continue;

	      // Probe mode
	      if ((!c.armMode) && (hits[0] + hits[1] > maxNeighborHits) && (hitsOther[0] + hitsOther[1] > maxNeighborHits)) continue;
	    }
	    
	    // Final padlock
	    std::string padlock = rarm1 + c.spacerleft + c.anchor + geneInfo[gRegions[refIndex][i].lid].barcode + c.spacerright + rarm2;
	    double padlockGC = gccontent(padlock);
	    if ((padlockGC < minGC) || (padlockGC > maxGC)) continue;
	    
	    // Barcode
	    std::string bartmp = geneInfo[gRegions[refIndex][i].lid].barcode;
	    double barGC = gccontent(bartmp);
	    std::string rbartmp(bartmp);
	    revcomplement(rbartmp);
	    primer3thal::oligo1 = (unsigned char*) bartmp.c_str();
	    primer3thal::oligo2 = (unsigned char*) rbartmp.c_str();
	    primer3thal::thal_results oibartmp;
	    bool thalsuccess5 = primer3thal::thal(primer3thal::oligo1, primer3thal::oligo2, &a, &oibartmp);
	    if ((!thalsuccess5) || (oibartmp.temp == primer3thal::THAL_ERROR_SCORE)) {
	      free(seq);
	      return abortRun("Error: Thermodynamical calculation failed!");
	    }
	    double barTM = oibartmp.temp;
	      
	    // Output
	    int32_t startpos = gRegions[refIndex][i].start + k + 1;
	    if (gRegions[refIndex][i].strand == '-') startpos = gRegions[refIndex][i].end - k - targetlen + 1;
	    ofile << tsvText(geneInfo[gRegions[refIndex][i].lid].id) << '\t';
	    ofile << tsvText(geneInfo[gRegions[refIndex][i].lid].symbol) << '\t';
	    ofile << tsvText(geneInfo[gRegions[refIndex][i].lid].code) << '\t';	    
	    ofile << c.chrname[refIndex] << ':' << startpos << '\t';
	    if (c.inputFasta) ofile << "n.a." << '\t';
	    else ofile << "https://genome.ucsc.edu/cgi-bin/hgTracks?db=" << c.ucscDB << "&position=" << c.chrname[refIndex] << ":" << startpos << "-" << startpos + targetlen - 1 << '\t'; 
	    ofile << gRegions[refIndex][i].strand << '\t';
	    ofile << c.chrname[refIndex] << ':' << gRegions[refIndex][i].start + 1 << '-' << gRegions[refIndex][i].end << '\t';
	    ofile << arm1 << '-' << arm2 << '\t';
	    if (c.spacerleft.size()) ofile << c.spacerleft << '\t';
	    else ofile << "n.a." << '\t';
	    if (c.anchor.size()) ofile << c.anchor << '\t';
	    else ofile << "n.a." << '\t';
	    ofile << geneInfo[gRegions[refIndex][i].lid].barcode << '\t';
	    if (c.spacerright.size()) ofile << c.spacerright << '\t';
	    else ofile << "n.a." << '\t';
	    ofile << padlock << '\t';
	    ofile << arm1TM << '\t' << arm2TM << '\t' << barTM << '\t' << probeTM << '\t';
	    ofile << arm1GC << '\t' << arm2GC << '\t' << barGC << '\t' << probeGC << std::endl;

	    if (c.json) {
	      if (!firstRec) rcfile << ',';
	      else firstRec = false;
	      // All columns are text, numbers are formatted as in the tab-delimited output
	      auto numText = [](double const v) { std::ostringstream os; os << v; return os.str(); };
	      std::string const chrLabel = c.chrname[refIndex];
	      nlohmann::json row = nlohmann::json::array();
	      row.push_back(geneInfo[gRegions[refIndex][i].lid].id);
	      row.push_back(geneInfo[gRegions[refIndex][i].lid].symbol);
	      row.push_back(geneInfo[gRegions[refIndex][i].lid].code);
	      row.push_back(chrLabel + ":" + boost::lexical_cast<std::string>(startpos));
	      if (c.inputFasta) row.push_back("n.a.");
	      else row.push_back("https://genome.ucsc.edu/cgi-bin/hgTracks?db=" + c.ucscDB + "&position=" + chrLabel + ":" + boost::lexical_cast<std::string>(startpos) + "-" + boost::lexical_cast<std::string>(startpos + targetlen - 1));
	      row.push_back(std::string(1, gRegions[refIndex][i].strand));
	      row.push_back(chrLabel + ":" + boost::lexical_cast<std::string>(gRegions[refIndex][i].start + 1) + "-" + boost::lexical_cast<std::string>(gRegions[refIndex][i].end));
	      row.push_back(arm1 + "-" + arm2);
	      row.push_back(c.spacerleft.size() ? c.spacerleft : std::string("n.a."));
	      row.push_back(c.anchor.size() ? c.anchor : std::string("n.a."));
	      row.push_back(geneInfo[gRegions[refIndex][i].lid].barcode);
	      row.push_back(c.spacerright.size() ? c.spacerright : std::string("n.a."));
	      row.push_back(padlock);
	      row.push_back(numText(arm1TM));
	      row.push_back(numText(arm2TM));
	      row.push_back(numText(barTM));
	      row.push_back(numText(probeTM));
	      row.push_back(numText(arm1GC));
	      row.push_back(numText(arm2GC));
	      row.push_back(numText(barGC));
	      row.push_back(numText(probeGC));
	      rcfile << jsonText(row);
	    }
	    
	    // Increase k for non-overlapping probes
	    if (!c.overlapping) k += targetlen - 1;
	  }
	}
	free(seq);
      }
    }
    fai_destroy(fai);
    fai = NULL;
    ofile.flush();
    bool writeOk = ofile.good();
    ofile.close();
    if (incompleteNeighbors) std::cerr << "Warning: The sequence neighborhood of at least one probe arm exceeds 10000 candidates, the off-target search is incomplete for the selected distance!" << std::endl;
    if (c.json) {
      rcfile << "]}}";
      rcfile.flush();
      if (!rcfile.good()) writeOk = false;
      rcfile.pop();
      rcfile.pop();
      // The compressed stream reports no write errors, an empty file is a failed write
      boost::system::error_code jsec;
      if ((boost::filesystem::is_regular_file(c.jsonfile)) && (boost::filesystem::file_size(c.jsonfile, jsec) == 0)) writeOk = false;
    }
    if (!writeOk) return abortRun("Error: Output files could not be written!");
    
    // Clean-up
    primer3thal::destroy_thal_structures();
    

#ifdef PROFILE
    ProfilerStop();
#endif

    // End
    std::cout << '[' << boost::posix_time::to_simple_string(boost::posix_time::second_clock::local_time()) << "] Done." << std::endl;
    return 0;
  }

  int padlock(int argc, char** argv) {
    PadlockConfig c;
    
    // CMD Parameter
    boost::program_options::options_description generic("Generic options");
    generic.add_options()
      ("help,?", "show help message")
      ("genome,g", boost::program_options::value<boost::filesystem::path>(&c.genome), "genome file")
      ("gtf,t", boost::program_options::value<boost::filesystem::path>(&c.gtfFile), "gtf file")
      ("config,i", boost::program_options::value<boost::filesystem::path>(&c.primer3Config)->default_value("./src/primer3_config/"), "primer3 config directory")
      ("outfile,o", boost::program_options::value<boost::filesystem::path>(&c.outfile)->default_value("out.tsv"), "output file")
      ("json,j", boost::program_options::value<boost::filesystem::path>(&c.jsonfile), "gzipped JSON file [optional]")
      ("absent,e", "source sequence is absent in reference genome [only relevant for FASTA input]")
      ("hamming,n", "use hamming neighborhood instead of edit distance")
      ;


    boost::program_options::options_description padopt("Padlock options");
    padopt.add_options()
      ("anchor,a", boost::program_options::value<std::string>(&c.anchor)->default_value("TGCGTCTATTTAGTGGAGCC"), "anchor sequence")
      ("spacerleft,l", boost::program_options::value<std::string>(&c.spacerleft)->default_value("TCCTC"), "spacer left")
      ("spacerright,r", boost::program_options::value<std::string>(&c.spacerright)->default_value("TCTTT"), "spacer right")
      ("barcodes,b", boost::program_options::value<boost::filesystem::path>(&c.barcodes), "FASTA barcode file")
      ("distance,d", boost::program_options::value<uint32_t>(&c.distance)->default_value(1), "neighborhood distance")
      ("armlen,m", boost::program_options::value<uint32_t>(&c.armlen)->default_value(20), "probe arm length")
      ("tmdiff,z", boost::program_options::value<uint32_t>(&c.tmdiff)->default_value(2), "Tm difference between arms")
      ("gcmin", boost::program_options::value<double>(&c.mingcth)->default_value(0.4), "minimum arm GC fraction")
      ("gcmax", boost::program_options::value<double>(&c.maxgcth)->default_value(0.6), "maximum arm GC fraction")
      ("attribute,u", boost::program_options::value<std::string>(&c.idname)->default_value("gene_id"), "gtf attribute")
      ("feature,f", boost::program_options::value<std::string>(&c.feature)->default_value("exon"), "gtf feature")
      ("probe,p", "apply distance to entire probe, i.e., only one arm needs to be unique")
      ("overlapping,v", "allow overlapping probes")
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
      ("infile", boost::program_options::value<boost::filesystem::path>(&c.infile), "gene.lst")
      ;
    
    boost::program_options::positional_options_description pos_args;
    pos_args.add("infile", -1);
    
    boost::program_options::options_description cmdline_options;
    cmdline_options.add(generic).add(padopt).add(tmcalc).add(hidden);
    boost::program_options::options_description visible_options;
    visible_options.add(generic).add(padopt).add(tmcalc);
    boost::program_options::variables_map vm;
    boost::program_options::store(boost::program_options::command_line_parser(argc, argv).options(cmdline_options).positional(pos_args).run(), vm);
    boost::program_options::notify(vm);

    // Check command line arguments
    if ((vm.count("help")) || (!vm.count("infile")) || (!vm.count("genome")) || (!vm.count("barcodes")) || (!vm.count("gtf"))) {
      std::cout << "Usage:" << std::endl;
      std::cout << "Probes for one gene: " << "dicey " << argv[0] << " [OPTIONS] -g <ref.fa.gz> -t <ref.gtf.gz> -b <barcodes.fa.gz> ENSG00000171862" << std::endl;
      std::cout << "Probes for one transcript: " << "dicey " << argv[0] << " [OPTIONS] -u transcript_id -g <ref.fa.gz> -t <ref.gtf.gz> -b <barcodes.fa.gz> ENST00000406757" << std::endl;
      std::cout << "Probes for a set of genes: " << "dicey " << argv[0] << " [OPTIONS] -g <ref.fa.gz> -t <ref.gtf.gz> -b <barcodes.fa.gz> <gene.list.file>" << std::endl;
      std::cout << "Probes for custom FASTA input: " << "dicey " << argv[0] << " [OPTIONS] -g <ref.fa.gz> -t <ref.gtf.gz> -b <barcodes.fa.gz> <sequences.fa>" << std::endl;
      std::cout << visible_options << "\n";
      return -1;
    }

    // Cmd switches
    if (vm.count("hamming")) c.indel = false;
    else c.indel = true;
    if (vm.count("absent")) c.absent = true;
    else c.absent = false;
    if (vm.count("json")) c.json = true;
    else c.json = false;
    if (vm.count("probe")) c.armMode = false;
    else c.armMode = true;
    if (vm.count("overlapping")) c.overlapping = true;
    else c.overlapping = false;

    // Check parameters, the thermodynamic alignment supports probes of up to 60 nucleotides
    if ((c.armlen < 10) || (c.armlen > 30)) {
      std::cerr << "Error: The probe arm length needs to be in the range 10 to 30!" << std::endl;
      return 1;
    }
    if (c.distance >= c.armlen) {
      std::cerr << "Error: The neighborhood distance needs to be smaller than the probe arm length!" << std::endl;
      return 1;
    }
    boost::to_upper(c.anchor);
    boost::to_upper(c.spacerleft);
    boost::to_upper(c.spacerright);
    if (((!c.anchor.empty()) && (!isDna(c.anchor))) || ((!c.spacerleft.empty()) && (!isDna(c.spacerleft))) || ((!c.spacerright.empty()) && (!isDna(c.spacerright)))) {
      std::cerr << "Error: Anchor and spacer sequences need to be DNA sequences (A, C, G, T)!" << std::endl;
      return 1;
    }

    // Check genome
    if (!(boost::filesystem::exists(c.genome) && boost::filesystem::is_regular_file(c.genome) && boost::filesystem::file_size(c.genome))) {
      std::cerr << "Error: Genome does not exist!" << std::endl;
      return 1;
    }
    guessUcscDb(c);

    // Check GTF file
    if (!(boost::filesystem::exists(c.gtfFile) && boost::filesystem::is_regular_file(c.gtfFile) && boost::filesystem::file_size(c.gtfFile))) {
      std::cerr << "Error: GTF file does not exist!" << std::endl;
      return 1;
    }

    // Check barcodes file
    if (!(boost::filesystem::exists(c.barcodes) && boost::filesystem::is_regular_file(c.barcodes) && boost::filesystem::file_size(c.barcodes))) {
      std::cerr << "Error: Barcode FASTA file does not exist!" << std::endl;
      return 1;
    }

    // Check gene list
    c.computeAll = false;
    c.inputFasta = false;
    if (!(boost::filesystem::exists(c.infile) && boost::filesystem::is_regular_file(c.infile) && boost::filesystem::file_size(c.infile))) {
      if (c.infile.string() == "all") c.computeAll = true;
      else c.geneset.insert(c.infile.string());
    } else {
      // FASTA or list of gene names?
      if (is_fasta(c.infile)) c.inputFasta = true;
      else {
	std::ifstream geneFile(c.infile.string().c_str(), std::ifstream::in);
	if (geneFile.is_open()) {
	  while (geneFile.good()) {
	    std::string gline;
	    getline(geneFile, gline);
	    typedef boost::tokenizer< boost::char_separator<char> > Tokenizer;
	    boost::char_separator<char> sep(",;");
	    Tokenizer tokens(gline, sep);
	    // Gene names of a line are separated by comma or semicolon, further white space separated columns are ignored
	    for(Tokenizer::iterator tokIter = tokens.begin(); tokIter != tokens.end(); ++tokIter) {
	      std::string piece = trimSpace(*tokIter);
	      piece = piece.substr(0, piece.find_first_of(" \t\r"));
	      if (!piece.empty()) c.geneset.insert(piece);
	    }
	  }
	  geneFile.close();
	}
      }
    }

    // Fill genome map
    if (c.nchr.empty()) {
      if (c.inputFasta) {
	faidx_t* fai = fai_load(c.infile.string().c_str());
	if (fai == NULL) {
	  std::cerr << "Error: Input FASTA file cannot be indexed, please provide an uncompressed or bgzipped FASTA file in a writable directory!" << std::endl;
	  return 1;
	}
	c.chrname.resize(faidx_nseq(fai));
	for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
	  std::string chrName = faidx_iseq(fai, refIndex);
	  //std::cerr << chrName << ',' << refIndex << std::endl;
	  c.nchr.insert(std::make_pair(chrName, refIndex));
	  c.chrname[refIndex] = chrName;
	}
	fai_destroy(fai);
      } else {
	faidx_t* fai = fai_load(c.genome.string().c_str());
	if (fai == NULL) {
	  std::cerr << "Error: Genome FASTA index cannot be loaded, please compress the genome with bgzip and index it with samtools faidx!" << std::endl;
	  return 1;
	}
	c.chrname.resize(faidx_nseq(fai));
	for(int32_t refIndex = 0; refIndex < faidx_nseq(fai); ++refIndex) {
	  std::string chrName = faidx_iseq(fai, refIndex);
	  //std::cerr << chrName << ',' << refIndex << std::endl;
	  c.nchr.insert(std::make_pair(chrName, refIndex));
	  c.chrname[refIndex] = chrName;
	}
	fai_destroy(fai);
      }
    }
    
    // Show cmd
    boost::posix_time::ptime now = boost::posix_time::second_clock::local_time();
    std::cout << '[' << boost::posix_time::to_simple_string(now) << "] ";
    std::cout << "dicey ";
    for(int i=0; i<argc; ++i) { std::cout << argv[i] << ' '; }
    std::cout << std::endl;
    
    return runPadlock(c);
  }
    
}

#endif
