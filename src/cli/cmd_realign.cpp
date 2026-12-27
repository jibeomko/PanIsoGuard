// `panisoguard realign` -- reference bias without the sample's DNA. The reads of each novel
// junction are aligned again to the phased assemblies of other people; where they do not splice
// there as they do on the reference, the linear reference made the junction novel. The result
// is a junction list for `adjudicate --pangenome-junctions`.

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "panisoguard/bed12.hpp"
#include "panisoguard/gtf.hpp"
#include "panisoguard/realign.hpp"
#include "panisoguard/tsv.hpp"
#include "panisoguard/variant_motif.hpp"
#include "panisoguard/version.hpp"
#include "run_common.hpp"

namespace {

void usage() {
  std::fprintf(stderr,
      "Usage: panisoguard realign (--isoforms-gtf PATH | --isoforms-bed PATH) --ref-gtf PATH --bam PATH\n"
      "                           --reference PATH --panel PATH --out PREFIX [options]\n"
      "\n"
      "  --isoforms-gtf PATH     the caller's isoforms (or --isoforms-bed PATH, BED12)\n"
      "  --ref-gtf PATH          reference annotation\n"
      "  --bam PATH              indexed BAM/CRAM of the long reads, aligned to --reference with minimap2\n"
      "  --reference PATH        genome FASTA\n"
      "  --panel PATH            table of phased assemblies: name, population, fasta, paf; made once per computer\n"
      "                          from HPRC Release 2 by panel/fetch_haplotype_panel.sh, which ships with the program\n"
      "  --deletions PATH        deletions seen in other people: chrom, pos, length, people, haplotypes. Default: the\n"
      "                          bundled list of 172 people of HPRC Release 2 (GRCh38 only); none = do without\n"
      "  --minimap2 PATH         the minimap2 to run (default: minimap2)\n"
      "  --minimap2-args \"...\"   options the reads of --bam were aligned with (default \"-ax splice:hq -uf\")\n"
      "  --threads N             threads for minimap2 (default 4); it needs about 20 GB of memory for a human assembly\n"
      "  --out PREFIX            writes PREFIX.pangenome_junctions.tsv, PREFIX.realign.tsv,\n"
      "                          PREFIX.realign_haplotypes.tsv and PREFIX.minimap2.log\n"
      "\n"
      "Then: panisoguard adjudicate ... --pangenome-junctions PREFIX.pangenome_junctions.tsv\n"
      "                                 --pangenome-provenance population\n"
      "Leave the sample's own assembly out of the panel: give it to adjudicate as --reference-haplotype.\n");
}

struct NovelJunction { panisoguard::RealignJunction j; std::string motif; std::vector<std::string> isoforms; };

}  // namespace

int cmd_realign(int argc, char** argv) {
  using namespace panisoguard;
  std::string isoforms_gtf, isoforms_bed, ref_gtf, panel_path, deletions_path, out_prefix;
  RealignOptions opt;
  auto next = [&](int& i, const char* name) -> std::string {
    if (i + 1 >= argc) { std::fprintf(stderr, "realign: %s requires an argument\n", name); std::exit(1); }
    return argv[++i];
  };
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (a == "--isoforms-gtf") isoforms_gtf = next(i, "--isoforms-gtf");
    else if (a == "--isoforms-bed") isoforms_bed = next(i, "--isoforms-bed");
    else if (a == "--ref-gtf") ref_gtf = next(i, "--ref-gtf");
    else if (a == "--bam") opt.bam = next(i, "--bam");
    else if (a == "--reference") opt.reference = next(i, "--reference");
    else if (a == "--panel") panel_path = next(i, "--panel");
    else if (a == "--deletions") deletions_path = next(i, "--deletions");
    else if (a == "--minimap2") opt.minimap2 = next(i, "--minimap2");
    else if (a == "--minimap2-args") opt.minimap2_args = next(i, "--minimap2-args");
    else if (a == "--out") out_prefix = next(i, "--out");
    else if (a == "--threads") {
      const std::string s = next(i, "--threads");
      char* end = nullptr;
      const long v = std::strtol(s.c_str(), &end, 10);
      if (s.empty() || *end != '\0' || v < 1 || v > 1024) {
        std::fprintf(stderr, "realign: --threads expects a number of 1 or more, got '%s'\n", s.c_str());
        return 1;
      }
      opt.threads = static_cast<int>(v);
    }
    else if (a == "-h" || a == "--help") { usage(); return 0; }
    else { std::fprintf(stderr, "realign: unknown option '%s'\n", a.c_str()); usage(); return 1; }
  }
  if (isoforms_gtf.empty() == isoforms_bed.empty()) {
    std::fprintf(stderr, "realign: give one of --isoforms-gtf and --isoforms-bed\n");
    usage();
    return 1;
  }
  if (ref_gtf.empty() || opt.bam.empty() || opt.reference.empty() || panel_path.empty() || out_prefix.empty()) {
    std::fprintf(stderr, "realign: --ref-gtf, --bam, --reference, --panel and --out are required\n");
    usage();
    return 1;
  }
  try {
    opt.work_prefix = out_prefix;
    const std::string list_path = out_prefix + ".pangenome_junctions.tsv", table_path = out_prefix + ".realign.tsv",
                      long_path = out_prefix + ".realign_haplotypes.tsv";
    const std::vector<PanelHaplotype> panel = read_panel(panel_path);
    std::vector<std::string> inputs{isoforms_gtf, isoforms_bed, ref_gtf, opt.bam, opt.reference, panel_path, deletions_path == "none" ? "" : deletions_path};
    for (const auto& h : panel) { inputs.push_back(h.fasta); inputs.push_back(h.paf); }
    refuse_overwriting_inputs({list_path, table_path, long_path, out_prefix + ".minimap2.log", out_prefix + ".reads.fa"}, inputs);
    const Catalog known = build_catalog_from_gtf(ref_gtf, false);
    const FastaFetcher genome(opt.reference);
    if (deletions_path.empty()) {
      // its coordinates are GRCh38's: chr1 has 248,956,422 bases there and in no other assembly
      if (genome.length("chr1") == 248956422) deletions_path = find_bundled("panel/hprc_r2_deletions.tsv.gz");
      if (deletions_path.empty()) std::fprintf(stderr, "no deletion table: --reference is not GRCh38 with chr names, or the bundled list is missing\n");
    } else if (deletions_path == "none") {
      deletions_path.clear();
    }
    std::unique_ptr<DeletionTable> deletions;
    if (!deletions_path.empty()) deletions = std::make_unique<DeletionTable>(deletions_path);

    std::map<std::string, NovelJunction> by_key;
    auto add = [&](const std::string& id, const IntronChain& c) {
      for (const Junction& in : c.introns) {
        if (known.has_intron(c.chrom, c.strand, in)) continue;
        NovelJunction& n = by_key[junction_key(c.chrom, c.strand, in)];
        if (n.isoforms.empty()) {
          const SpliceMotif m = splice_motif(genome, c.chrom, in, c.strand);
          n.j = {c.chrom, in, c.strand, m.evaluable && m.canonical};
          n.motif = m.evaluable ? m.motif : "NA";
        }
        n.isoforms.push_back(id);
      }
    };
    if (!isoforms_bed.empty()) for (const auto& r : read_bed12(isoforms_bed)) add(r.name, r.chain);
    else for (const auto& t : read_gtf_transcripts(isoforms_gtf)) add(t.id, t.chain);

    std::vector<NovelJunction> novel;
    for (auto& kv : by_key) if (kv.second.j.strand != Strand::kUnknown) novel.push_back(std::move(kv.second));
    std::sort(novel.begin(), novel.end(), [](const NovelJunction& a, const NovelJunction& b) {
      if (a.j.chrom != b.j.chrom) return a.j.chrom < b.j.chrom;
      if (a.j.intron != b.j.intron) return a.j.intron < b.j.intron;
      return a.j.strand < b.j.strand;
    });
    if (novel.size() < by_key.size())
      std::fprintf(stderr, "warning: %zu novel junctions of isoforms without a strand were left out\n", by_key.size() - novel.size());
    std::vector<RealignJunction> js;
    for (const auto& n : novel) js.push_back(n.j);
    const auto annotated = [&](const std::string& c, const Junction& in) {
      return known.has_intron(c, Strand::kPlus, in) || known.has_intron(c, Strand::kMinus, in);
    };
    const RealignResult res = realign(js, panel, annotated, opt);

    std::ofstream list(list_path), table(table_path), detail(long_path);
    if (!list || !table || !detail) throw std::runtime_error("cannot write " + out_prefix + ".*.tsv");
    list << "# panisoguard " << kVersion << " realign; minimap2 " << res.minimap2_version << " " << opt.minimap2_args << "\n# panel:";
    for (const auto& h : panel) list << ' ' << h.name << '(' << h.population << ')';
    list << "\n# deletions: " << (deletions_path.empty() ? "none" : deletions_path)
         << "\n# chrom\tstart\tend\tstrand\tn_haplotypes\thaplotype_ids\tkind\n";
    table << "chrom\tstart\tend\tstrand\tref_motif\tn_isoforms\tisoforms\tn_reads\tn_reads_realigned\treference_bias\tkind\t"
             "n_haplotypes_assessed\tn_haplotypes_explained\thaplotypes\tdeletion_people\tdeletion_haplotypes\n";
    detail << "chrom\tstart\tend\tstrand\thaplotype\tpopulation\texplained\tkind\tn_same_canonical\tn_same_noncanonical\t"
              "n_annotated_intron\tn_other_intron\tn_unspliced\tn_not_assessable\tn_score_as_good\n";
    auto join = [](const std::vector<std::string>& v) {
      std::string s;
      for (const auto& x : v) s += (s.empty() ? "" : ",") + x;
      return s.empty() ? std::string("-") : s;
    };
    std::map<std::string, std::size_t> n_kind;
    std::size_t n_biased = 0, n_unassessed = 0;
    for (std::size_t i = 0; i < novel.size(); ++i) {
      const RealignJunction& j = js[i];
      const std::string where = j.chrom + '\t' + std::to_string(j.intron.start + 1) + '\t' + std::to_string(j.intron.end) + '\t' + strand_char(j.strand);
      std::vector<std::string> by;
      std::map<std::string, int> kinds;
      int assessed = 0;
      for (std::size_t h = 0; h < panel.size(); ++h) {
        const HaplotypeReads& r = res.on_haplotype[h][i];
        assessed += r.assessable() >= opt.min_reads;
        if (r.explained) { by.push_back(panel[h].name); ++kinds[r.kind(j.canonical)]; }
        if (res.n_picked[i] > 0)
          detail << where << '\t' << panel[h].name << '\t' << panel[h].population << '\t' << (r.explained ? "true" : "false") << '\t'
                 << (r.explained ? r.kind(j.canonical) : "-") << '\t' << r.same_canonical << '\t' << r.same_noncanonical << '\t'
                 << r.shifted_known << '\t' << r.shifted_novel << '\t' << r.unspliced << '\t' << r.unassessable << '\t' << r.n_fit << '\n';
      }
      const std::pair<int, int> del = deletions ? deletions->match(j.chrom, j.intron) : std::pair<int, int>{0, 0};
      const bool biased = !by.empty() || del.first > 0;
      // What most of the haplotypes that explain it say ("created" before the others in a tie).
      std::string kind = "-";
      if (!by.empty()) {
        int best = 0;
        for (const char* k : {"created", "unspliced", "shifted", "mixed"})
          if (kinds.count(k) && kinds[k] > best) { best = kinds[k]; kind = k; }
      } else if (del.first > 0) {
        kind = "deletion";
      }
      if (biased) {
        ++n_biased; ++n_kind[kind];
        // a haplotype count from the deletion table names no one: it only raises the count
        list << where << '\t' << std::max<int>(static_cast<int>(by.size()), del.second) << '\t' << (by.empty() ? "." : join(by)) << '\t' << kind << '\n';
      }
      n_unassessed += !biased && assessed == 0;
      table << where << '\t' << novel[i].motif << '\t' << novel[i].isoforms.size() << '\t' << join(novel[i].isoforms) << '\t' << res.n_reads[i] << '\t'
            << res.n_picked[i] << '\t' << (biased ? "true" : assessed > 0 ? "false" : "NA") << '\t' << kind << '\t' << assessed << '\t' << by.size() << '\t'
            << join(by) << '\t';
      if (deletions) table << del.first << '\t' << del.second << '\n'; else table << "NA\tNA\n";
    }
    close_checked(list, list_path);
    close_checked(table, table_path);
    close_checked(detail, long_path);
    std::fprintf(stderr, "novel junctions explained by the panel%s: %zu of %zu", deletions ? " or the deletion table" : "", n_biased, novel.size());
    for (const auto& kv : n_kind) std::fprintf(stderr, "%s%s %zu", kv.first == n_kind.begin()->first ? " (" : ", ", kv.first.c_str(), kv.second);
    std::fprintf(stderr, "%s; %zu could not be assessed\nwrote %s.{pangenome_junctions.tsv,realign.tsv,realign_haplotypes.tsv,minimap2.log}\n",
                 n_kind.empty() ? "" : ")", n_unassessed, out_prefix.c_str());
  } catch (const std::exception& e) {
    std::fprintf(stderr, "realign: error: %s\n", e.what());
    return 1;
  }
  return 0;
}
