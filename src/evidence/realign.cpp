#include "panisoguard/realign.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <set>
#include <stdexcept>

#include <fcntl.h>
#include <sys/wait.h>
#include <unistd.h>

#include <htslib/hfile.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>

#include "panisoguard/tsv.hpp"
#include "panisoguard/variant_motif.hpp"   // FastaFetcher, splice_motif

namespace panisoguard {

namespace {

constexpr int kWindow = 100;          // read offsets this close are the same place of the read
constexpr int kLiftSlop = 2;          // bp between an intron and its lifted copy
constexpr int kLocus = 100000;        // a read this far from the junction still lies at its locus
constexpr int kInside = 20;           // aligned bases an unspliced read needs on each side
constexpr int kMinMapq = 5;           // of an assembly alignment, as in paftools.js liftover
constexpr int64_t kMinBlock = 50000;  // and its length

struct FileCloser { void operator()(htsFile* f) const { hts_close(f); } };
struct HeaderFree { void operator()(sam_hdr_t* h) const { sam_hdr_destroy(h); } };
struct IndexFree { void operator()(hts_idx_t* i) const { hts_idx_destroy(i); } };
struct RecordFree { void operator()(bam1_t* b) const { bam_destroy1(b); } };
struct ItrFree { void operator()(hts_itr_t* i) const { hts_itr_destroy(i); } };
using File = std::unique_ptr<htsFile, FileCloser>;
using Header = std::unique_ptr<sam_hdr_t, HeaderFree>;
using Record = std::unique_ptr<bam1_t, RecordFree>;

constexpr uint16_t kNotPrimary = BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY;

// The introns of an alignment with their place in the read, in the read's own orientation.
struct Splices {
  std::vector<std::pair<Junction, int64_t>> introns;   // in reference order
  std::vector<std::pair<int64_t, int64_t>> deletions;  // (length, place)
  int64_t q0 = -1, q1 = -1;                            // the aligned part of the read
  int64_t start = 0, end = 0;                          // on the reference
};

Splices splices(const bam1_t* b) {
  Splices s;
  int64_t q = 0, r = b->core.pos;
  s.start = r;
  const uint32_t* cig = bam_get_cigar(b);
  for (uint32_t i = 0; i < b->core.n_cigar; ++i) {
    const int64_t n = bam_cigar_oplen(cig[i]);
    switch (bam_cigar_op(cig[i])) {
      case BAM_CMATCH: case BAM_CEQUAL: case BAM_CDIFF:
        if (s.q0 < 0) s.q0 = q;
        q += n; r += n; s.q1 = q;
        break;
      case BAM_CINS: case BAM_CSOFT_CLIP: case BAM_CHARD_CLIP: q += n; break;
      case BAM_CDEL: s.deletions.emplace_back(n, q); r += n; break;
      case BAM_CREF_SKIP: s.introns.emplace_back(Junction{r, r + n}, q); r += n; break;
      default: break;
    }
  }
  s.end = r;
  if (b->core.flag & BAM_FREVERSE) {
    for (auto& x : s.introns) x.second = q - x.second;
    for (auto& x : s.deletions) x.second = q - x.second;
    const int64_t q0 = s.q0;
    s.q0 = q - s.q1; s.q1 = q - q0;
  }
  return s;
}

int alignment_score(const bam1_t* b, const std::string& where) {
  const uint8_t* as = bam_aux_get(b, "AS");
  if (as == nullptr)
    throw std::runtime_error("no AS tag on read " + std::string(bam_get_qname(b)) + " in " + where +
                             ": the reads' scores on the reference and on a haplotype are compared, so the BAM "
                             "must come from minimap2 with the options of --minimap2-args");
  return static_cast<int>(bam_aux2i(as));
}

// The scores can only be compared when the reads were aligned to the reference the same way.
void warn_other_aligner(sam_hdr_t* hdr, const RealignOptions& opt) {
  const std::string text = sam_hdr_str(hdr) != nullptr ? sam_hdr_str(hdr) : "";
  std::string made;
  for (const std::string& line : split(text, '\n'))
    if (line.rfind("@PG", 0) == 0 && line.find("\tPN:minimap2") != std::string::npos && line.find("\tCL:") != std::string::npos)
      made = " " + split(line.substr(line.find("\tCL:") + 4), '\t').front() + " ";
  if (made.empty()) {
    std::fprintf(stderr, "warning: the header of %s names no minimap2 command; its alignment scores must be those of minimap2 %s\n",
                 opt.bam.c_str(), opt.minimap2_args.c_str());
    return;
  }
  for (const std::string& a : split(opt.minimap2_args, ' '))
    if (!a.empty() && made.find(" " + a + " ") == std::string::npos) {
      std::fprintf(stderr, "warning: the reads of %s were aligned with:%s\n  and are realigned with '%s' (--minimap2-args)\n", opt.bam.c_str(), made.c_str(),
                   opt.minimap2_args.c_str());
      return;
    }
}

struct PickedRead {
  std::string name, seq;       // as sequenced
  bool reverse = false;        // on the reference
  int score = 0;               // AS on the reference
  std::vector<std::pair<std::size_t, int64_t>> at;   // (junction, place in the read)
};

std::string read_sequence(const bam1_t* b) {
  const int n = b->core.l_qseq;
  const uint8_t* s = bam_get_seq(b);
  std::string out(static_cast<std::size_t>(n), 'N');
  for (int i = 0; i < n; ++i) out[static_cast<std::size_t>(i)] = seq_nt16_str[bam_seqi(s, i)];
  if (b->core.flag & BAM_FREVERSE) {
    std::reverse(out.begin(), out.end());
    for (char& c : out) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : c == 'T' ? 'A' : 'N';
  }
  return out;
}

// At most max_reads primary reads per junction, those with the smallest CRC32 of the name: the
// same choice whatever the order of the file. A read may serve several junctions.
std::vector<PickedRead> pick_reads(const std::vector<RealignJunction>& js, const RealignOptions& opt,
                                   std::vector<int>& n_reads, std::vector<int>& n_picked) {
  File fp(sam_open(opt.bam.c_str(), "r"));
  if (!fp) throw std::runtime_error("cannot open BAM/CRAM: " + opt.bam);
  hts_set_fai_filename(fp.get(), opt.reference.c_str());
  Header hdr(sam_hdr_read(fp.get()));
  if (!hdr) throw std::runtime_error("cannot read BAM/CRAM header: " + opt.bam);
  warn_other_aligner(hdr.get(), opt);
  std::unique_ptr<hts_idx_t, IndexFree> idx(sam_index_load(fp.get(), opt.bam.c_str()));
  if (!idx) throw std::runtime_error("cannot load BAM/CRAM index (.bai/.csi) for: " + opt.bam);
  Record rec(bam_init1());

  std::vector<PickedRead> reads;
  std::unordered_map<std::string, std::size_t> number;       // name -> reads
  n_reads.assign(js.size(), 0); n_picked.assign(js.size(), 0);
  for (std::size_t j = 0; j < js.size(); ++j) {
    const int tid = sam_hdr_name2tid(hdr.get(), js[j].chrom.c_str());
    if (tid < 0) continue;
    std::unique_ptr<hts_itr_t, ItrFree> itr(sam_itr_queryi(idx.get(), tid, js[j].intron.start, js[j].intron.start + 1));
    if (!itr) throw std::runtime_error("cannot query the index of " + opt.bam);
    std::set<std::pair<uint32_t, std::string>> best;
    std::unordered_map<std::string, PickedRead> kept;         // of the names in `best`
    int ret;
    while ((ret = sam_itr_next(fp.get(), itr.get(), rec.get())) >= 0) {
      const bam1_t* b = rec.get();
      if (b->core.flag & kNotPrimary) continue;
      const Splices s = splices(b);
      const auto hit = std::find_if(s.introns.begin(), s.introns.end(), [&](const auto& x) { return x.first == js[j].intron; });
      if (hit == s.introns.end()) continue;
      ++n_reads[j];
      std::pair<uint32_t, std::string> k(0, bam_get_qname(b));
      k.first = crc32(k.second);
      if (best.size() >= static_cast<std::size_t>(opt.max_reads)) {
        if (!(k < *best.rbegin())) continue;
        kept.erase(best.rbegin()->second);
        best.erase(std::prev(best.end()));
      }
      PickedRead r;
      r.name = k.second;
      r.reverse = (b->core.flag & BAM_FREVERSE) != 0;
      r.score = alignment_score(b, opt.bam);
      r.at.emplace_back(j, hit->second);
      if (number.count(r.name) == 0) {
        if (b->core.l_qseq == 0) throw std::runtime_error("read " + r.name + " has no sequence in " + opt.bam);
        r.seq = read_sequence(b);
      }
      kept[r.name] = std::move(r);
      best.insert(std::move(k));
    }
    if (ret < -1) throw std::runtime_error("error reading " + opt.bam + " at " + js[j].chrom);
    n_picked[j] = static_cast<int>(best.size());
    for (const auto& k : best) {                               // smallest CRC first: a fixed order
      PickedRead& r = kept.at(k.second);
      const auto it = number.find(k.second);
      if (it == number.end()) { number.emplace(k.second, reads.size()); reads.push_back(std::move(r)); }
      else reads[it->second].at.push_back(r.at.front());
    }
  }
  return reads;
}

// minimap2 as a child process whose standard output is read through a pipe.
class Child {
 public:
  Child(const std::vector<std::string>& args, const std::string& log) : name_(args.front()), log_(log) {
    int fd[2];
    if (pipe(fd) != 0) throw std::runtime_error(std::string("pipe: ") + std::strerror(errno));
    std::vector<char*> argv;
    for (const auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
    argv.push_back(nullptr);
    pid_ = fork();
    if (pid_ < 0) { close(fd[0]); close(fd[1]); throw std::runtime_error(std::string("fork: ") + std::strerror(errno)); }
    if (pid_ == 0) {
      const int err = open(log.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
      if (err >= 0) dup2(err, 2);
      dup2(fd[1], 1);
      close(fd[0]); close(fd[1]);
      execvp(argv[0], argv.data());
      _exit(127);
    }
    close(fd[1]);
    out_ = fd[0];
  }
  ~Child() { if (out_ >= 0) close(out_); if (pid_ > 0) waitpid(pid_, nullptr, 0); }
  Child(const Child&) = delete;
  Child& operator=(const Child&) = delete;
  int release_output() { const int fd = out_; out_ = -1; return fd; }
  void finish() {              // call after the output was read to its end
    int status = 0;
    while (waitpid(pid_, &status, 0) < 0 && errno == EINTR) {}
    pid_ = -1;
    if (WIFEXITED(status) && WEXITSTATUS(status) == 127)
      throw std::runtime_error("cannot run '" + name_ + "': install minimap2 or give its path with --minimap2");
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) throw std::runtime_error(name_ + " failed; see " + log_);
  }

 private:
  std::string name_, log_;
  pid_t pid_ = -1;
  int out_ = -1;
};

std::string version_of(const std::string& program, const std::string& log) {
  Child c({program, "--version"}, log);
  const int fd = c.release_output();
  std::string s;
  char buf[256];
  ssize_t n;
  while ((n = read(fd, buf, sizeof(buf))) > 0) s.append(buf, static_cast<std::size_t>(n));
  close(fd);
  c.finish();
  return s.substr(0, s.find('\n'));
}

// One picked read at one junction, as it lies on the haplotype.
struct Observation {
  std::size_t junction;
  std::size_t contig;                  // of `names`
  Strand strand;                       // of the transcript there
  bool spliced = false, inside = false;
  Junction intron;                     // the splice nearest to the junction's place in the read
  std::size_t lifted = 0;              // its interval, or the read's span when it is not spliced
};

std::vector<HaplotypeReads> read_haplotype(const std::vector<RealignJunction>& js, const std::vector<PickedRead>& reads,
                                           const std::unordered_map<std::string, std::size_t>& number, const PanelHaplotype& hap,
                                           const std::function<bool(const std::string&, const Junction&)>& is_annotated,
                                           const RealignOptions& opt, const std::string& fasta_of_reads, const std::vector<int>& n_picked) {
  const FastaFetcher genome(hap.fasta);
  std::vector<std::string> args{opt.minimap2};
  for (const std::string& a : split(opt.minimap2_args, ' ')) if (!a.empty()) args.push_back(a);
  for (const std::string& a : {std::string("-t"), std::to_string(opt.threads), std::string("-I"), std::string("8G"), hap.fasta, fasta_of_reads})
    args.push_back(a);

  std::vector<HaplotypeReads> out(js.size());
  std::vector<Observation> obs;
  std::vector<ContigInterval> intervals;
  std::vector<std::string> names;
  std::vector<bool> placed(reads.size(), false);
  std::size_t n_seen = 0;
  {
    Child mm2(args, opt.work_prefix + ".minimap2.log");
    hFILE* pipe_end = hdopen(mm2.release_output(), "r");
    if (pipe_end == nullptr) throw std::runtime_error("cannot read from minimap2");
    File fp(hts_hopen(pipe_end, "minimap2", "r"));
    if (!fp) { hclose_abruptly(pipe_end); mm2.finish(); throw std::runtime_error("minimap2 gave no SAM; see " + opt.work_prefix + ".minimap2.log"); }
    Header hdr(sam_hdr_read(fp.get()));
    if (!hdr) { fp.reset(); mm2.finish(); throw std::runtime_error("minimap2 gave no SAM header; see " + opt.work_prefix + ".minimap2.log"); }
    for (int i = 0; i < sam_hdr_nref(hdr.get()); ++i) names.emplace_back(sam_hdr_tid2name(hdr.get(), i));
    Record rec(bam_init1());
    int ret;
    while ((ret = sam_read1(fp.get(), hdr.get(), rec.get())) >= 0) {
      const bam1_t* b = rec.get();
      if (b->core.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) continue;
      ++n_seen;
      if (b->core.flag & BAM_FUNMAP) continue;
      const auto it = number.find(bam_get_qname(b));
      if (it == number.end()) throw std::runtime_error("minimap2 returned a read it was not given: " + std::string(bam_get_qname(b)));
      const PickedRead& r = reads[it->second];
      placed[it->second] = true;
      const Splices s = splices(b);
      const bool fits = alignment_score(b, "minimap2's output") >= r.score;
      for (const auto& [j, q] : r.at) {
        out[j].n_fit += fits;
        Observation o;
        o.junction = j;
        o.contig = static_cast<std::size_t>(b->core.tid);
        const bool turned = ((b->core.flag & BAM_FREVERSE) != 0) != r.reverse;   // an inverted contig
        o.strand = !turned ? js[j].strand : js[j].strand == Strand::kPlus ? Strand::kMinus : Strand::kPlus;
        int64_t nearest = kWindow + 1;
        for (const auto& [intron, place] : s.introns)
          if (std::llabs(place - q) < nearest) { nearest = std::llabs(place - q); o.intron = intron; o.spliced = true; }
        o.inside = s.q0 >= 0 && s.q0 + kInside <= q && q <= s.q1 - kInside;
        o.lifted = intervals.size();
        intervals.push_back(o.spliced ? ContigInterval{names[o.contig], o.intron.start, o.intron.end} : ContigInterval{names[o.contig], s.start, s.end});
        obs.push_back(o);
      }
    }
    fp.reset();
    mm2.finish();
    if (ret < -1) throw std::runtime_error("cannot read minimap2's output; see " + opt.work_prefix + ".minimap2.log");
  }
  if (n_seen != reads.size())
    throw std::runtime_error("minimap2 returned " + std::to_string(n_seen) + " of " + std::to_string(reads.size()) + " reads on " + hap.name);

  const std::vector<Lifted> lifted = lift_to_reference(hap.paf, intervals);
  for (const Observation& o : obs) {
    HaplotypeReads& h = out[o.junction];
    const RealignJunction& j = js[o.junction];
    const Lifted& g = lifted[o.lifted];
    if (o.spliced) {
      if (!g.full || g.chrom != j.chrom || std::llabs(g.start - j.intron.start) > kLocus) {
        ++h.unassessable;                                     // it lies somewhere else
      } else if (std::llabs(g.start - j.intron.start) <= kLiftSlop && std::llabs(g.end - j.intron.end) <= kLiftSlop) {
        ++(splice_motif(genome, names[o.contig], o.intron, o.strand).canonical ? h.same_canonical : h.same_noncanonical);
      } else {
        ++(is_annotated(g.chrom, Junction{g.start, g.end}) ? h.shifted_known : h.shifted_novel);
      }
    } else if (o.inside && g.chrom == j.chrom && g.start - kLocus <= j.intron.start && j.intron.start <= g.end + kLocus) {
      ++h.unspliced;
    } else {
      ++h.unassessable;
    }
  }
  for (std::size_t r = 0; r < reads.size(); ++r)
    if (!placed[r]) for (const auto& at : reads[r].at) ++out[at.first].unassessable;
  for (std::size_t j = 0; j < js.size(); ++j) {
    HaplotypeReads& h = out[j];
    const int good = h.unspliced + h.shifted_known + (js[j].canonical ? 0 : h.same_canonical);
    h.explained = h.assessable() >= opt.min_reads && 2 * good > h.assessable() && 2 * h.n_fit > n_picked[j];
  }
  return out;
}

struct LineReader {            // plain or gzipped text
  explicit LineReader(const std::string& p) : path(p), fp(hts_open(p.c_str(), "r")) {
    if (!fp) throw std::runtime_error("cannot open " + p);
  }
  ~LineReader() { free(line.s); }
  LineReader(const LineReader&) = delete;
  LineReader& operator=(const LineReader&) = delete;
  bool next() {
    const int ret = hts_getline(fp.get(), '\n', &line);
    if (ret < -1) throw std::runtime_error("error reading " + path);
    ++n;
    return ret >= 0;
  }
  std::string path;
  File fp;
  kstring_t line = {0, 0, nullptr};
  std::size_t n = 0;
};

}  // namespace

uint32_t crc32(const std::string& s) {
  static const std::array<uint32_t, 256> table = [] {
    std::array<uint32_t, 256> t{};
    for (uint32_t i = 0; i < 256; ++i) {
      uint32_t c = i;
      for (int k = 0; k < 8; ++k) c = c & 1 ? 0xEDB88320u ^ (c >> 1) : c >> 1;
      t[i] = c;
    }
    return t;
  }();
  uint32_t c = 0xFFFFFFFFu;
  for (unsigned char x : s) c = table[(c ^ x) & 0xFF] ^ (c >> 8);
  return c ^ 0xFFFFFFFFu;
}

const char* HaplotypeReads::kind(bool canonical_on_reference) const {
  const int n = assessable();
  if (!canonical_on_reference && 2 * same_canonical > n) return "created";
  if (2 * unspliced > n) return "unspliced";
  if (2 * shifted_known > n) return "shifted";
  return "mixed";
}

std::vector<PanelHaplotype> read_panel(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("cannot open panel: " + path);
  std::string line;
  if (!std::getline(in, line)) throw std::runtime_error("empty panel: " + path);
  chomp(line);
  if (!line.empty() && line[0] == '#') line.erase(0, 1);
  const TsvHeader head(split_tsv(line));
  for (const char* c : {"name", "population", "fasta", "paf"})
    if (!head.has(c)) throw std::runtime_error("panel " + path + ": no column '" + c + "' (name, population, fasta, paf)");
  const std::string dir = path.find('/') == std::string::npos ? "" : path.substr(0, path.rfind('/') + 1);
  std::vector<PanelHaplotype> out;
  std::set<std::string> seen;
  while (std::getline(in, line)) {
    chomp(line);
    if (line.empty() || line[0] == '#') continue;
    const std::vector<std::string> f = split_tsv(line);
    if (f.size() < head.ncol()) throw std::runtime_error("panel " + path + ": a line with " + std::to_string(f.size()) + " columns: " + line);
    auto col = [&](const char* c) { return f[static_cast<std::size_t>(head.col(c))]; };
    auto file = [&](const char* c) {
      std::string p = col(c);
      if (!p.empty() && p[0] != '/') p = dir + p;
      if (access(p.c_str(), R_OK) != 0) throw std::runtime_error("panel " + path + ": cannot read " + p);
      return p;
    };
    PanelHaplotype h{col("name"), col("population"), file("fasta"), file("paf")};
    if (h.name.empty() || h.name.find(',') != std::string::npos || !seen.insert(h.name).second)
      throw std::runtime_error("panel " + path + ": a haplotype name must be unique and hold no comma: '" + h.name + "'");
    out.push_back(std::move(h));
  }
  if (out.empty()) throw std::runtime_error("panel " + path + " lists no haplotype");
  return out;
}

std::vector<Lifted> lift_to_reference(const std::string& paf, const std::vector<ContigInterval>& intervals) {
  std::vector<Lifted> out(intervals.size());
  struct Entry { int64_t start, end; std::size_t i; };
  struct Contig { std::vector<Entry> v; int64_t longest = 0; };
  std::unordered_map<std::string, Contig> todo;
  for (std::size_t i = 0; i < intervals.size(); ++i) {
    Contig& c = todo[intervals[i].contig];
    c.v.push_back({intervals[i].start, intervals[i].end, i});
    c.longest = std::max(c.longest, intervals[i].end - intervals[i].start);
  }
  for (auto& kv : todo) std::sort(kv.second.v.begin(), kv.second.v.end(), [](const Entry& a, const Entry& b) { return a.start < b.start; });

  LineReader in(paf);
  while (in.next()) {
    char* p = in.line.s;                                  // the cs and cg tags are long: no copy of the line
    std::array<char*, 12> f{};
    std::size_t nf = 0;
    f[nf++] = p;
    char* rest = nullptr;
    for (; *p != '\0'; ++p) {
      if (*p != '\t') continue;
      *p = '\0';
      if (nf == f.size()) { rest = p + 1; break; }
      f[nf++] = p + 1;
    }
    if (nf < f.size() || rest == nullptr) throw std::runtime_error(paf + " line " + std::to_string(in.n) + ": not a PAF alignment with tags");
    const auto hit = todo.find(f[0]);
    if (hit == todo.end()) continue;
    auto num = [&](std::size_t i) { return std::strtoll(f[i], nullptr, 10); };
    if (num(11) < kMinMapq || num(10) < kMinBlock) continue;
    char type = 0;
    const char* cg = nullptr;
    for (char* t = rest; t != nullptr;) {
      if (std::strncmp(t, "tp:A:", 5) == 0) type = t[5];
      else if (std::strncmp(t, "cg:Z:", 5) == 0) cg = t + 5;
      t = std::strchr(t, '\t');
      if (t != nullptr) ++t;
    }
    if (type != 'P' && type != 'I') continue;
    if (cg == nullptr) throw std::runtime_error(paf + " line " + std::to_string(in.n) + ": no cg tag (make it with minimap2 -c)");

    const int64_t qlen = num(1), q0 = num(2), q1 = num(3), t0 = num(7), t1 = num(8);
    const bool plus = f[4][0] == '+';
    struct Point { int64_t q; std::size_t reg; bool last; int64_t t; };
    std::vector<Point> pts;
    std::vector<std::size_t> regs;
    const Contig& c = hit->second;
    for (auto it = std::lower_bound(c.v.begin(), c.v.end(), q0 - c.longest, [](const Entry& a, int64_t x) { return a.start < x; });
         it != c.v.end() && it->start < q1; ++it) {
      if (it->end <= q0) continue;
      pts.push_back({plus ? it->start : qlen - it->end, regs.size(), false, -1});
      pts.push_back({plus ? it->end - 1 : qlen - it->start - 1, regs.size(), true, -1});
      regs.push_back(it->i);
    }
    if (regs.empty()) continue;
    std::sort(pts.begin(), pts.end(), [](const Point& a, const Point& b) { return a.q < b.q; });
    std::size_t k = 0;
    int64_t q = plus ? q0 : qlen - q1, t = t0;
    while (k < pts.size() && pts[k].q < q) ++k;
    for (const char* x = cg; *x != '\0' && *x != '\t';) {
      char* e = nullptr;
      const int64_t n = std::strtoll(x, &e, 10);
      const char op = *e;
      if (e == x || op == '\0' || op == '\t') throw std::runtime_error(paf + " line " + std::to_string(in.n) + ": broken cg tag");
      x = e + 1;
      if (op == 'D' || op == 'N') { t += n; continue; }
      const bool aligned = op == 'M' || op == '=' || op == 'X';
      for (; k < pts.size() && pts[k].q < q + n; ++k) pts[k].t = aligned ? t + (pts[k].q - q) : t;
      q += n;
      if (aligned) t += n;
    }
    if (t != t1 || q != (plus ? q1 : qlen - q0)) throw std::runtime_error(paf + " line " + std::to_string(in.n) + ": the cg tag does not match the coordinates");
    std::vector<std::pair<int64_t, int64_t>> r(regs.size(), {-1, -1});
    for (const Point& pt : pts) {
      if (pt.t < 0) continue;
      if (pt.last) r[pt.reg].second = pt.t + 1; else r[pt.reg].first = pt.t;
    }
    for (std::size_t i = 0; i < regs.size(); ++i) {
      Lifted& l = out[regs[i]];
      const bool full = r[i].first >= 0 && r[i].second >= 0;
      if (!full && !l.chrom.empty()) continue;            // a clamped interval replaces nothing; of the full ones the last alignment stands
      l = Lifted{f[5], r[i].first >= 0 ? r[i].first : t0, r[i].second >= 0 ? r[i].second : t1, full};
    }
  }
  return out;
}

DeletionTable::DeletionTable(const std::string& path) {
  LineReader in(path);
  if (!in.next()) throw std::runtime_error("empty deletion table: " + path);
  std::string line(in.line.s, in.line.l);
  chomp(line);
  const TsvHeader head(split_tsv(line));
  for (const char* c : {"chrom", "pos", "length", "people", "haplotypes"})
    if (!head.has(c)) throw std::runtime_error("deletion table " + path + ": no column '" + c + "' (chrom, pos, length, people, haplotypes)");
  auto col = [&](const std::vector<std::string>& f, const char* c) { return f[static_cast<std::size_t>(head.col(c))]; };
  while (in.next()) {
    line.assign(in.line.s, in.line.l);
    chomp(line);
    if (line.empty()) continue;
    const std::vector<std::string> f = split_tsv(line);
    if (f.size() < head.ncol()) throw std::runtime_error("deletion table line " + std::to_string(in.n) + ": too few columns");
    auto num = [&](const char* c) { return parse_int_field(col(f, c), c, "deletion table", in.n); };
    by_chrom_[col(f, "chrom")].push_back({num("pos"), num("length"), static_cast<int>(num("people")), static_cast<int>(num("haplotypes"))});
    ++n_;
  }
  for (auto& kv : by_chrom_) std::sort(kv.second.begin(), kv.second.end(), [](const Row& a, const Row& b) { return a.pos < b.pos; });
}

std::pair<int, int> DeletionTable::match(const std::string& chrom, const Junction& intron) const {
  const auto it = by_chrom_.find(chrom);
  std::pair<int, int> best{0, 0};
  if (it == by_chrom_.end()) return best;
  const int64_t length = intron.end - intron.start, reach = std::min<int64_t>(length, 500);
  const double slop = std::max(2.0, 0.02 * static_cast<double>(length));
  for (auto r = std::lower_bound(it->second.begin(), it->second.end(), intron.start - reach, [](const Row& a, int64_t x) { return a.pos < x; });
       r != it->second.end() && r->pos <= intron.start + reach; ++r)
    if (static_cast<double>(std::llabs(r->length - length)) <= slop) best = std::max(best, {r->people, r->haplotypes});
  return best;
}

RealignResult realign(const std::vector<RealignJunction>& junctions, const std::vector<PanelHaplotype>& panel,
                      const std::function<bool(const std::string&, const Junction&)>& is_annotated,
                      const RealignOptions& opt) {
  RealignResult res;
  const std::string log = opt.work_prefix + ".minimap2.log", fasta = opt.work_prefix + ".reads.fa";
  { std::ofstream empty(log); if (!empty) throw std::runtime_error("cannot write " + log); }
  res.minimap2_version = version_of(opt.minimap2, log);       // before the long part: is it there at all
  const std::vector<PickedRead> reads = pick_reads(junctions, opt, res.n_reads, res.n_picked);
  res.n_reads_realigned = reads.size();
  std::fprintf(stderr, "picked %zu reads at %zu novel junctions\n", reads.size(), junctions.size());
  std::unordered_map<std::string, std::size_t> number;
  struct Remove { std::string p; ~Remove() { unlink(p.c_str()); } } remove{fasta};
  {
    std::ofstream out(fasta);
    if (!out) throw std::runtime_error("cannot write " + fasta);
    for (std::size_t i = 0; i < reads.size(); ++i) {
      out << '>' << reads[i].name << '\n' << reads[i].seq << '\n';
      number.emplace(reads[i].name, i);
    }
    close_checked(out, fasta);
  }
  for (const PanelHaplotype& h : panel) {
    if (reads.empty()) { res.on_haplotype.emplace_back(junctions.size()); continue; }
    res.on_haplotype.push_back(read_haplotype(junctions, reads, number, h, is_annotated, opt, fasta, res.n_picked));
    const auto n = std::count_if(res.on_haplotype.back().begin(), res.on_haplotype.back().end(), [](const HaplotypeReads& x) { return x.explained; });
    std::fprintf(stderr, "%s (%s): %td junctions explained\n", h.name.c_str(), h.population.c_str(), n);
  }
  return res;
}

}  // namespace panisoguard
