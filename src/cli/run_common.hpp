#pragma once

#include <memory>
#include <string>
#include <vector>

#include "panisoguard/adjudicator.hpp"
#include "panisoguard/variant_motif.hpp"
#include "panisoguard/result_writer.hpp"
#include "panisoguard/rules.hpp"
#include "panisoguard/sqanti.hpp"

namespace panisoguard {

// Inputs of `adjudicate` (parsed here so the loader and the provenance share one struct).
struct CommonArgs {
  std::string classification;
  std::string isoforms_bed;
  std::string isoforms_gtf;
  std::string ref_gtf;
  std::string sj_tab;
  std::string bam_path;
  std::vector<std::string> validation_bams;       // independent libraries: whole-chain reads come from them
  std::string reference;                          // genome FASTA (variant axis + CRAM decode)
  std::vector<std::string> reference_haplotypes;  // personalized FASTAs (variant axis)
  std::vector<std::string> haplotype_vcfs;        // or indexed VCF/BCF files of the sample (variant axis)
  std::string vcf_sample;                         // the sample to read in them ("" = the only one)
  std::string haplotype_provenance = "unknown";   // rna_derived|wgs|external|unknown
  std::string pangenome_junctions;                // graph-supported junction file (pangenome axis)
  std::string pangenome_provenance = "unknown";   // population|external|sample_derived|unknown
  std::string caller_support;                     // `combine` matrix (multi-caller consensus axis)
  std::string config;
  std::string platform = "hifi";                  // hifi|ont: threshold preset for the BAM axis
  bool no_sqanti3 = false;                        // classify the isoforms here instead of reading --classification
};

// A haplotype provenance is "circular-risk" unless it is independent genomic data.
inline bool haplotype_provenance_is_circular(const std::string& p) {
  return !(p == "wgs" || p == "external");
}

// A pangenome junction set is "circular-risk" unless it comes from independent
// population assemblies (not the sample's own reads/graph).
inline bool pangenome_provenance_is_circular(const std::string& p) {
  return !(p == "population" || p == "external");
}

// Every input path named on the command line (for the output-conflict check).
std::vector<std::string> input_paths(const CommonArgs& c);

// If argv[i] is a shared flag, store it (advancing i past its value) and return
// true; otherwise return false so the caller can handle subcommand-specific flags.
bool consume_common_arg(const std::string& a, int& i, int argc, char** argv, CommonArgs& c);

// Validate the minimum required inputs; on failure sets `err` and returns false.
bool common_args_ok(const CommonArgs& c, std::string& err);

// One adjudication run plus the SQANTI table and the engine it used.
struct LoadedRun {
  SqantiTable sqanti;
  std::vector<AdjudicationResult> results;
  std::vector<JunctionRow> junctions;  // one row per junction of the adjudicated isoforms
  RuleEngine engine;
  std::vector<std::shared_ptr<VcfHaplotypes>> haplotype_vcfs;  // kept for the provenance counters
  long haplotype_fasta_length_mismatches = 0;                  // haplotype FASTA contigs of another length
};

// Read every supplied input and run adjudication. Throws std::exception on I/O
// errors. Prints brief progress to stderr.
LoadedRun load_and_adjudicate(const CommonArgs& c);

// The provenance block of a run (<prefix>.provenance.log): versions, inputs, which axes
// were on and whether their provenance is circular-risk, and the effective thresholds.
RunProvenance provenance_for(const CommonArgs& c, const LoadedRun& run);

// A file or folder that ships with the program (examples/, panel/): under <prefix>/share/panisoguard,
// or in the source checkout for a build-tree binary; "" when it is in neither.
std::string find_bundled(const std::string& rel);

}  // namespace panisoguard
