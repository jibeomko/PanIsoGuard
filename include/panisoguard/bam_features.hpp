#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "panisoguard/types.hpp"

namespace panisoguard {

// Read-level features at one novel junction, computed over reads whose alignment
// contains an N (ref-skip) op exactly matching the junction interval. High
// fractions of low-MAPQ / supplementary / indel-adjacent spanning
// reads indicate a mapping/chimera/variant artifact rather than a clean splice.
//
// Strand: a read whose aligner wrote the transcript strand (STAR/HISAT2 XS:A, minimap2 ts:A)
// counts only for a junction or chain on that strand; a read without the tag counts for
// either strand. A junction or chain of unknown strand accepts every read.
struct JunctionBamFeatures {
  bool evaluated = false;     // false if the contig is absent from the BAM header
  int n_spanning = 0;         // reads with an N op == this junction
  int n_low_mapq = 0;
  int n_supplementary = 0;    // SECONDARY or SUPPLEMENTARY flagged
  int n_indel_near = 0;       // I/D within junction_window_bp of either boundary
  // The share of spanning reads expected to carry an indel in the two windows by chance: for
  // each read, 1 - exp(-rate * 4 * window) with rate = its indel ops per aligned reference
  // base, averaged over the spanning reads. Near 0 on HiFi, large on ONT.
  double indel_near_background = 0.0;

  double frac_low_mapq() const     { return n_spanning ? double(n_low_mapq) / n_spanning : 0.0; }
  double frac_supplementary() const{ return n_spanning ? double(n_supplementary) / n_spanning : 0.0; }
  double frac_indel_near() const   { return n_spanning ? double(n_indel_near) / n_spanning : 0.0; }
  // The indel-near fraction above what the reads' own indel rate explains; the gate reads this.
  double frac_indel_near_excess() const { const double x = frac_indel_near() - indel_near_background; return x > 0.0 ? x : 0.0; }
};

// Reads carrying an isoform's whole intron chain: the chain appears as a contiguous run
// of the read's N ops in one primary alignment (n_full); among the reads at the chain's
// first donor site, those whose own intron list is a contiguous part of the chain are
// consistent but too short to carry it (n_partial). Exact coordinates, like the junction
// features: a wobbling ONT junction does not count. n_span is the depth the chain is seen at:
// the reads at the first donor site that reach past the chain's last intron, whatever they splice
// (the whole-chain reads are among them), so n_full / n_span is the chain's share of the reads
// that could have carried it.
struct ChainBamSupport {
  bool evaluated = false;  // false if the contig is absent from the BAM header
  int n_full = 0;
  int n_partial = 0;
  int n_span = 0;
};

// One primary alignment that splices exactly at a junction, kept as far as telling its
// haplotype needs: where its bases stand on the reference, and the insertions it carries.
struct JunctionRead {
  struct Block { int64_t ref = 0, qry = 0, len = 0; };   // an aligned run: reference start, read offset, length
  int64_t start = 0, end = 0;                            // reference span [start, end)
  int64_t seg_start = 0, seg_end = 0;                    // the aligned stretch that holds the junction: from the intron
                                                         // before it (or the read's start) to the intron after it (or its end)
  std::vector<Block> blocks;                             // in reference order
  std::vector<std::pair<int64_t, int>> insertions;       // (reference position the inserted bases precede, length)
  std::string seq;
  char base_at(int64_t pos) const;                       // the read's base aligned to `pos`; 0 when it has none
};

struct BamFeatureParams {
  int min_mapq = 20;
  int junction_window_bp = 10;
};

// RAII wrapper over an indexed BAM/CRAM (pImpl keeps htslib out of the header). Both
// queries throw std::runtime_error when htslib reports a read error (a truncated file is
// an error, not a region with no reads).
class BamReader {
 public:
  explicit BamReader(const std::string& path, const std::string& reference = "");
  const std::string& path() const;
  ~BamReader();
  BamReader(const BamReader&) = delete;
  BamReader& operator=(const BamReader&) = delete;

  JunctionBamFeatures features_at_junction(const std::string& chrom, const Junction& intron, Strand strand,
                                           const BamFeatureParams& p) const;
  // Primary alignments only (secondary/supplementary skipped); monoexonic chains -> not evaluated.
  ChainBamSupport chain_support(const IntronChain& chain) const;
  // The primary alignments with an N op equal to the junction, at most `max_reads` of them in
  // file order (empty when the contig is absent).
  std::vector<JunctionRead> junction_reads(const std::string& chrom, const Junction& intron, Strand strand,
                                           std::size_t max_reads) const;

 private:
  struct Impl;
  Impl* impl_;
};

}  // namespace panisoguard
