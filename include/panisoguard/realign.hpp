#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "panisoguard/types.hpp"

namespace panisoguard {

// Reference bias without the sample's DNA: the reads of a novel junction are aligned again to
// the phased assemblies of other people. Where they no longer splice there, splice at an
// annotated intron, or splice at a canonical motif GRCh38 lacks, the linear reference made
// the junction novel. The rule is that of benchmark/hprc_cohort/other_haplotypes.py.

// One haplotype of the panel: a phased assembly and its alignment to the reference
// (minimap2 -cx asm5; PAF, may be gzipped), which carries its coordinates back.
struct PanelHaplotype {
  std::string name, population, fasta, paf;
};
// Tab-separated with a header line: name, population, fasta, paf. A relative path is relative
// to the panel file. Throws std::runtime_error on a missing column, file or a repeated name.
std::vector<PanelHaplotype> read_panel(const std::string& path);

struct RealignJunction {
  std::string chrom;
  Junction intron;
  Strand strand = Strand::kUnknown;
  bool canonical = false;      // the motif on the reference
};

struct RealignOptions {
  std::string bam, reference;                 // reads on the reference (minimap2, AS tags), its FASTA
  std::string minimap2 = "minimap2";
  std::string minimap2_args = "-ax splice:hq -uf";
  std::string work_prefix;                    // <prefix>.reads.fa (removed) and <prefix>.minimap2.log
  int threads = 4;
  int max_reads = 20;                         // per junction: those with the smallest CRC32 of the name
  int min_reads = 2;                          // assessable reads a haplotype needs
};

// What the picked reads of one junction do on one haplotype.
struct HaplotypeReads {
  int same_canonical = 0, same_noncanonical = 0, shifted_known = 0, shifted_novel = 0, unspliced = 0, unassessable = 0;
  int n_fit = 0;               // reads that align there at least as well (AS) as on the reference
  bool explained = false;      // more than half of the assessable reads, and more than half of the picked reads fit
  int assessable() const { return same_canonical + same_noncanonical + shifted_known + shifted_novel + unspliced; }
  // What more than half of the assessable reads say on an explained haplotype: "created" (a splice
  // motif the reference lacks), "unspliced", "shifted" (an annotated intron); "mixed" when none does.
  const char* kind(bool canonical_on_reference) const;
};

struct RealignResult {
  std::vector<int> n_reads, n_picked;                       // per junction
  std::vector<std::vector<HaplotypeReads>> on_haplotype;    // [haplotype][junction]
  std::size_t n_reads_realigned = 0;
  std::string minimap2_version;
};

// `is_annotated(chrom, intron)`: an annotated intron of the reference on either strand.
RealignResult realign(const std::vector<RealignJunction>& junctions, const std::vector<PanelHaplotype>& panel,
                      const std::function<bool(const std::string&, const Junction&)>& is_annotated,
                      const RealignOptions& opt);

// Intervals of assembly contigs in reference coordinates, as `paftools.js liftover` (MAPQ >= 5,
// alignment length >= 50 kb, primary) gives them. `full` false: an end lies outside the aligned
// block and is clamped to it (good for "which locus" only). Absent: chrom is empty.
struct ContigInterval { std::string contig; int64_t start = 0, end = 0; };
struct Lifted { std::string chrom; int64_t start = 0, end = 0; bool full = false; };
std::vector<Lifted> lift_to_reference(const std::string& paf, const std::vector<ContigInterval>& intervals);

// Deletions seen in a population: chrom, pos (0-based start), length, people, haplotypes, with a
// header line; may be gzipped. A junction matches one of its own length (within 2 bp or 2 %)
// that starts within min(length, 500) bp of it.
class DeletionTable {
 public:
  explicit DeletionTable(const std::string& path);
  std::size_t size() const { return n_; }
  // People and haplotypes of the most common match; {0, 0} without one.
  std::pair<int, int> match(const std::string& chrom, const Junction& intron) const;

 private:
  struct Row { int64_t pos, length; int people, haplotypes; };
  std::unordered_map<std::string, std::vector<Row>> by_chrom_;   // sorted by position
  std::size_t n_ = 0;
};

uint32_t crc32(const std::string& s);   // the zlib / PNG polynomial

}  // namespace panisoguard
