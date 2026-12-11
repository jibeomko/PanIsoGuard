#include "panisoguard/bam_features.hpp"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <list>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <htslib/hts.h>
#include <htslib/sam.h>

namespace panisoguard {

struct BamReader::Impl {
  struct DonorKey {
    int tid = -1;
    int64_t donor = 0;
    bool operator==(const DonorKey& o) const { return tid == o.tid && donor == o.donor; }
  };
  struct DonorKeyHash {
    std::size_t operator()(const DonorKey& k) const {
      const uint64_t a = static_cast<uint64_t>(static_cast<uint32_t>(k.tid));
      const uint64_t b = static_cast<uint64_t>(k.donor);
      return static_cast<std::size_t>((a * 0x9e3779b97f4a7c15ULL) ^ b);
    }
  };
  struct DonorRead {
    int64_t pos = 0;
    int64_t end = 0;
    Strand strand = Strand::kUnknown;
    std::vector<Junction> introns;
  };
  struct DonorEntry {
    std::vector<DonorRead> reads;
    std::size_t bytes = 0;
  };
  using DonorLru = std::list<std::pair<DonorKey, DonorEntry>>;

  static constexpr std::size_t kMaxDonorCacheBytes = 32u * 1024u * 1024u;

  htsFile* fp = nullptr;
  sam_hdr_t* hdr = nullptr;
  hts_idx_t* idx = nullptr;
  std::string path;
  mutable DonorLru donor_lru;
  mutable std::unordered_map<DonorKey, DonorLru::iterator, DonorKeyHash> donor_map;
  mutable std::size_t donor_cache_bytes = 0;

  const std::vector<DonorRead>& donor_reads(int tid, const std::string& chrom, int64_t donor) const;
};

BamReader::BamReader(const std::string& path, const std::string& reference) : impl_(new Impl) {
  impl_->path = path;
  impl_->fp = sam_open(path.c_str(), "r");
  if (impl_->fp == nullptr) {
    delete impl_;
    throw std::runtime_error("cannot open BAM/CRAM: " + path);
  }
  if (!reference.empty()) {
    hts_set_fai_filename(impl_->fp, reference.c_str());  // needed to decode CRAM
  }
  impl_->hdr = sam_hdr_read(impl_->fp);
  if (impl_->hdr == nullptr) {
    sam_close(impl_->fp);
    delete impl_;
    throw std::runtime_error("cannot read BAM/CRAM header: " + path);
  }
  impl_->idx = sam_index_load(impl_->fp, path.c_str());
  if (impl_->idx == nullptr) {
    sam_hdr_destroy(impl_->hdr);
    sam_close(impl_->fp);
    delete impl_;
    throw std::runtime_error("cannot load BAM/CRAM index (.bai/.csi) for: " + path);
  }
}

BamReader::~BamReader() {
  if (impl_ != nullptr) {
    if (impl_->idx) hts_idx_destroy(impl_->idx);
    if (impl_->hdr) sam_hdr_destroy(impl_->hdr);
    if (impl_->fp) sam_close(impl_->fp);
    delete impl_;
  }
}

namespace {

inline bool near(int64_t pos, const Junction& j, int w) {
  return (pos >= j.start - w && pos <= j.start + w) || (pos >= j.end - w && pos <= j.end + w);
}

// The transcript strand the aligner assigned to a spliced read. STAR and HISAT2 write the
// genomic strand as XS:A; minimap2 writes ts:A relative to the read, so a reverse-strand
// alignment flips it. No tag: unknown.
Strand read_strand(const bam1_t* b) {
  if (const uint8_t* xs = bam_aux_get(b, "XS"); xs != nullptr && *xs == 'A') return parse_strand(bam_aux2A(xs));
  if (const uint8_t* ts = bam_aux_get(b, "ts"); ts != nullptr && *ts == 'A') {
    const char t = bam_aux2A(ts);
    if (t != '+' && t != '-') return Strand::kUnknown;
    const bool reverse = (b->core.flag & BAM_FREVERSE) != 0;
    return ((t == '+') != reverse) ? Strand::kPlus : Strand::kMinus;
  }
  return Strand::kUnknown;
}

// A read counts for `wanted` unless the aligner put it on the other strand.
bool strand_compatible(const bam1_t* b, Strand wanted) {
  if (wanted == Strand::kUnknown) return true;
  const Strand s = read_strand(b);
  return s == Strand::kUnknown || s == wanted;
}

struct ItrDeleter { void operator()(hts_itr_t* p) const { hts_itr_destroy(p); } };
struct RecDeleter { void operator()(bam1_t* p) const { bam_destroy1(p); } };
using Itr = std::unique_ptr<hts_itr_t, ItrDeleter>;
using Rec = std::unique_ptr<bam1_t, RecDeleter>;

Itr query(hts_idx_t* idx, const std::string& path, int tid, int64_t beg, int64_t end) {
  Itr itr(sam_itr_queryi(idx, tid, beg, end));
  if (!itr) throw std::runtime_error("cannot query the index of " + path);
  return itr;
}

Rec new_record() {
  Rec b(bam_init1());
  if (!b) throw std::runtime_error("out of memory reading a BAM record");
  return b;
}

// After an iterator loop: -1 is the end of the region, anything lower an htslib read error.
void check_read(int ret, const std::string& path, const std::string& chrom) {
  if (ret < -1) throw std::runtime_error("error reading " + path + " at " + chrom + " (htslib code " + std::to_string(ret) + ")");
}

}  // namespace

const std::string& BamReader::path() const { return impl_->path; }

JunctionBamFeatures BamReader::features_at_junction(const std::string& chrom, const Junction& intron,
                                                    Strand strand, const BamFeatureParams& p) const {
  JunctionBamFeatures f;
  const int tid = sam_hdr_name2tid(impl_->hdr, chrom.c_str());
  if (tid < 0) return f;  // contig absent -> not evaluated

  const int64_t beg = intron.start - p.junction_window_bp > 0 ? intron.start - p.junction_window_bp : 0;
  const int64_t end = intron.end + p.junction_window_bp;
  const Itr itr = query(impl_->idx, impl_->path, tid, beg, end);
  const Rec rec = new_record();
  bam1_t* b = rec.get();
  double background_sum = 0.0;
  int ret;
  while ((ret = sam_itr_next(impl_->fp, itr.get(), b)) >= 0) {
    if (b->core.flag & BAM_FUNMAP) continue;
    if (!strand_compatible(b, strand)) continue;

    const uint32_t* cig = bam_get_cigar(b);
    const int ncig = b->core.n_cigar;
    int64_t rpos = b->core.pos;  // 0-based leftmost reference coordinate
    bool spanning = false, indel_near = false;
    int n_indel_ops = 0;         // every I and D op of the alignment, for the read's own rate
    int64_t aligned_ref = 0;     // reference bases aligned (M/=/X/D), introns excluded

    for (int i = 0; i < ncig; ++i) {
      const int op = bam_cigar_op(cig[i]);
      const int len = bam_cigar_oplen(cig[i]);
      switch (op) {
        case BAM_CREF_SKIP:  // N: an intron
          if (rpos == intron.start && rpos + len == intron.end) spanning = true;
          rpos += len;
          break;
        case BAM_CDEL:
          if (near(rpos, intron, p.junction_window_bp)) indel_near = true;
          ++n_indel_ops;
          rpos += len;
          aligned_ref += len;
          break;
        case BAM_CINS:
          if (near(rpos, intron, p.junction_window_bp)) indel_near = true;
          ++n_indel_ops;
          break;  // insertion consumes no reference
        case BAM_CMATCH:
        case BAM_CEQUAL:
        case BAM_CDIFF:
          rpos += len;
          aligned_ref += len;
          break;
        default:  // soft/hard clip and pad consume no reference
          break;
      }
    }

    if (!spanning) continue;
    ++f.n_spanning;
    if (b->core.qual < p.min_mapq) ++f.n_low_mapq;
    if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) ++f.n_supplementary;
    if (indel_near) ++f.n_indel_near;
    // Chance of >= 1 indel inside the two windows (4 * window reference bases) at this read's
    // own indel rate: the part of "indel near the junction" the chemistry alone would give.
    const double rate = aligned_ref > 0 ? double(n_indel_ops) / double(aligned_ref) : 0.0;
    background_sum += 1.0 - std::exp(-rate * 4.0 * p.junction_window_bp);
  }
  check_read(ret, impl_->path, chrom);
  f.indel_near_background = f.n_spanning ? background_sum / f.n_spanning : 0.0;
  f.evaluated = true;
  return f;
}

const std::vector<BamReader::Impl::DonorRead>& BamReader::Impl::donor_reads(int tid, const std::string& chrom,
                                                                            int64_t donor) const {
  const DonorKey key{tid, donor};
  const auto hit = donor_map.find(key);
  if (hit != donor_map.end()) {
    donor_lru.splice(donor_lru.begin(), donor_lru, hit->second);
    return hit->second->second.reads;
  }

  // A read carrying the chain aligns across the first intron's donor base, so fetching the
  // reads at that one position suffices for every isoform or decoy sharing that first donor.
  const int64_t beg = donor > 0 ? donor - 1 : 0;
  const int64_t end = donor + 1;
  const Itr itr = query(idx, path, tid, beg, end);
  const Rec rec = new_record();
  bam1_t* b = rec.get();
  std::vector<DonorRead> reads;
  std::size_t bytes = sizeof(DonorEntry) + 64u;
  int ret;
  while ((ret = sam_itr_next(fp, itr.get(), b)) >= 0) {
    if (b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
    DonorRead dr;
    dr.pos = b->core.pos;
    dr.strand = read_strand(b);
    const uint32_t* cig = bam_get_cigar(b);
    int64_t rpos = b->core.pos;
    for (int i = 0; i < static_cast<int>(b->core.n_cigar); ++i) {
      const int op = bam_cigar_op(cig[i]);
      const int len = bam_cigar_oplen(cig[i]);
      if (op == BAM_CREF_SKIP) { dr.introns.push_back(Junction{rpos, rpos + len}); rpos += len; }
      else if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL) rpos += len;
    }
    dr.end = rpos;
    bytes += sizeof(DonorRead) + dr.introns.capacity() * sizeof(Junction);
    reads.push_back(std::move(dr));
  }
  check_read(ret, path, chrom);

  while (!donor_lru.empty() && donor_cache_bytes + bytes > kMaxDonorCacheBytes) {
    donor_cache_bytes -= donor_lru.back().second.bytes;
    donor_map.erase(donor_lru.back().first);
    donor_lru.pop_back();
  }
  donor_lru.emplace_front(key, DonorEntry{std::move(reads), bytes});
  donor_map[key] = donor_lru.begin();
  donor_cache_bytes += bytes;
  return donor_lru.front().second.reads;
}

ChainBamSupport BamReader::chain_support(const IntronChain& chain) const {
  ChainBamSupport s;
  if (chain.monoexonic()) return s;
  const int tid = sam_hdr_name2tid(impl_->hdr, chain.chrom.c_str());
  if (tid < 0) return s;
  const int64_t first_start = chain.introns.front().start;
  const int64_t last_end = chain.introns.back().end;
  for (const Impl::DonorRead& r : impl_->donor_reads(tid, chain.chrom, first_start)) {
    if (chain.strand != Strand::kUnknown && r.strand != Strand::kUnknown && r.strand != chain.strand) continue;
    // aligned on both sides of the chain: before its first intron and after its last
    if (r.pos < first_start && r.end > last_end) ++s.n_span;
    if (r.introns.empty()) continue;
    if (contiguous_subchain(chain.introns, r.introns)) ++s.n_full;
    else if (contiguous_subchain(r.introns, chain.introns)) ++s.n_partial;
  }
  s.evaluated = true;
  return s;
}

char JunctionRead::base_at(int64_t pos) const {
  // the last block starting at or before pos
  std::size_t lo = 0, hi = blocks.size();
  while (lo < hi) {
    const std::size_t mid = (lo + hi) / 2;
    if (blocks[mid].ref <= pos) lo = mid + 1; else hi = mid;
  }
  if (lo == 0) return 0;
  const Block& b = blocks[lo - 1];
  if (pos >= b.ref + b.len) return 0;
  const std::size_t q = static_cast<std::size_t>(b.qry + (pos - b.ref));
  return q < seq.size() ? seq[q] : 0;
}

std::vector<JunctionRead> BamReader::junction_reads(const std::string& chrom, const Junction& intron, Strand strand,
                                                    std::size_t max_reads) const {
  std::vector<JunctionRead> out;
  const int tid = sam_hdr_name2tid(impl_->hdr, chrom.c_str());
  if (tid < 0) return out;
  // a read splicing here is aligned at the base before the intron
  const Itr itr = query(impl_->idx, impl_->path, tid, intron.start > 0 ? intron.start - 1 : 0, intron.start + 1);
  const Rec rec = new_record();
  bam1_t* b = rec.get();
  int ret = -1;
  while (out.size() < max_reads && (ret = sam_itr_next(impl_->fp, itr.get(), b)) >= 0) {
    if (b->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
    if (!strand_compatible(b, strand)) continue;
    JunctionRead r;
    r.start = b->core.pos;
    const uint32_t* cig = bam_get_cigar(b);
    int64_t rpos = b->core.pos, qpos = 0;
    int64_t stretch = rpos;      // where the aligned stretch being read began
    bool spanning = false, closed = false;
    for (int i = 0; i < static_cast<int>(b->core.n_cigar); ++i) {
      const int op = bam_cigar_op(cig[i]);
      const int64_t len = bam_cigar_oplen(cig[i]);
      switch (op) {
        case BAM_CMATCH: case BAM_CEQUAL: case BAM_CDIFF:
          r.blocks.push_back(JunctionRead::Block{rpos, qpos, len});
          rpos += len; qpos += len;
          break;
        case BAM_CREF_SKIP:
          if (spanning && !closed) { r.seg_end = rpos; closed = true; }   // the next intron ends the stretch
          if (rpos == intron.start && rpos + len == intron.end) { spanning = true; closed = false; r.seg_start = stretch; }
          rpos += len;
          stretch = rpos;
          break;
        case BAM_CDEL: rpos += len; break;
        case BAM_CINS: r.insertions.emplace_back(rpos, static_cast<int>(len)); qpos += len; break;
        case BAM_CSOFT_CLIP: qpos += len; break;
        default: break;
      }
    }
    if (!spanning) continue;
    r.end = rpos;
    if (!closed) r.seg_end = rpos;
    const uint8_t* seq = bam_get_seq(b);
    r.seq.resize(static_cast<std::size_t>(b->core.l_qseq));
    for (int i = 0; i < b->core.l_qseq; ++i) r.seq[static_cast<std::size_t>(i)] = seq_nt16_str[bam_seqi(seq, i)];
    out.push_back(std::move(r));
  }
  if (out.size() < max_reads) check_read(ret, impl_->path, chrom);
  return out;
}

}  // namespace panisoguard
