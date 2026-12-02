#pragma once

#include <map>
#include <string>
#include <unordered_map>
#include <vector>

#include "panisoguard/bam_features.hpp"
#include "panisoguard/consensus.hpp"  // CallerSupport
#include "panisoguard/gtf.hpp"   // Catalog
#include "panisoguard/pangenome.hpp"
#include "panisoguard/rules.hpp"
#include "panisoguard/sj_tab.hpp"
#include "panisoguard/sqanti.hpp"
#include "panisoguard/types.hpp"
#include "panisoguard/variant_motif.hpp"
#include "panisoguard/verdict.hpp"

namespace panisoguard {

struct AdjudicationResult {
  std::string isoform_id;
  std::string chrom;
  Strand strand = Strand::kUnknown;
  std::string structural_category;
  EvidenceVector evidence;
  Verdict verdict;
};

struct AdjudicateInputs {
  const SqantiTable* sqanti = nullptr;                       // required
  const std::map<std::string, IntronChain>* chains = nullptr;  // isoform_id -> chain (required)
  const Catalog* catalog = nullptr;                          // optional (needed for novel-junction axes)
  const SjTable* sj = nullptr;                               // optional (short-read corroboration)
  const BamReader* bam = nullptr;                            // optional (mapping axis + whole-chain reads)
  std::vector<const BamReader*> validation_bams;             // optional: independent libraries; whole-chain reads come from them instead
  const HaplotypeProvider* haplotype = nullptr;              // optional (variant/reference-bias axis)
  bool haplotype_circular = false;                           // true if haplotype provenance is RNA-derived/unknown
  const PangenomeJunctions* pangenome = nullptr;             // optional (pangenome reference-bias axis)
  bool pangenome_circular = false;                           // true if junction-set provenance is sample-derived/unknown
  const CallerSupport* caller_support = nullptr;  // optional: `combine` matrix (consensus axis), joined by chain fingerprint
};

// One junction of the adjudicated isoforms with the per-junction evidence the isoform
// verdict aggregates (<prefix>.junctions.tsv). A reference-bias junction inside an isoform
// that was not rescued (another novel junction unexplained) stays visible here.
struct JunctionRow {
  std::string chrom;
  Junction intron;                       // 0-based half-open, as everywhere internally
  Strand strand = Strand::kUnknown;
  std::vector<std::string> isoforms;     // every adjudicated isoform using it
  bool known = false;                    // in the reference catalog
  bool sj_evaluable = false;  int sj_n_uniq = 0;  bool sr_supported = false;
  // novel junctions only (the axes below classify novelty vs the reference):
  bool variant_evaluable = false;  std::string ref_motif;  std::vector<std::string> hap_motifs;
  std::string variant = "NA";           // created | deleted | unspliced | disrupted | none | NA
  std::string variant_phase = "NA";     // phased | unphased | unlinked (two heterozygous records not phased together) | NA
  std::vector<int> canonical_on;         // 1-based haplotype indices whose motif is canonical
  // Which haplotype the junction's reads come from, for a junction explained on some haplotypes
  // only (needs --bam): consistent | contradicted | mixed | uninformative | NA.
  std::string read_phase = "NA";
  int read_phase_n_motif = 0, read_phase_n_other = 0;
  // The junction's reads against a haplotype's own sequence (VCF input with --bam, for a junction
  // no motif and no equal deletion explains): reads compared with the haplotype most of them
  // fit, and how many fit it without a gap. -1 when no haplotype was compared.
  int read_fit_n = -1, read_fit_n_fit = 0;
  bool pangenome_evaluable = false;  bool pangenome_supported = false;
  int pangenome_n_haplotypes = 0;  std::vector<std::string> pangenome_paths;
  bool bam_evaluable = false;  JunctionBamFeatures bam;
};

// How many of a junction's reads carry the alleles of the haplotypes that explain it (`on`) and
// how many those of the other haplotypes. A read is assigned when it agrees with one group at
// `margin` more of the sites than with the other, so one sequencing error cannot place it.
struct ReadPhase { int n_sites = 0, n_motif = 0, n_other = 0; };
ReadPhase read_phase(const std::vector<JunctionRead>& reads, const std::vector<PhaseSite>& sites,
                     const std::vector<bool>& on, int margin);

// The classification and the isoform file must describe the same isoforms. Evidence is looked
// up at the chain's coordinates while the output row carries the record's, so a record whose
// chromosome or strand differs from its chain's belongs to another run. Throws on the first
// mismatch found (unknown strands are not compared).
void check_same_coordinates(const SqantiTable& sqanti, const std::map<std::string, IntronChain>& chains);

// Adjudicate every SQANTI record: assemble its EvidenceVector (joining the caller
// chain, classifying novel junctions vs the catalog, and corroborating them
// against short-read SJ.tab) and apply the rule engine. If `junctions` is given it
// receives one row per distinct junction of the adjudicated isoforms, in genomic order.
std::vector<AdjudicationResult> adjudicate(const AdjudicateInputs& in, const RuleEngine& engine,
                                           std::vector<JunctionRow>* junctions = nullptr);

}  // namespace panisoguard
