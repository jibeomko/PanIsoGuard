// `panisoguard adjudicate` -- read a SQANTI3 classification and the caller's isoform
// chains (plus whatever evidence files are given), assign each isoform a confidence class
// with its mechanism and reasons, and write the four output files.

#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <unordered_set>

#include "panisoguard/tsv.hpp"
#include "run_common.hpp"

namespace {

void usage() {
  std::fprintf(stderr,
      "Usage: panisoguard adjudicate [options] --out-prefix PREFIX\n"
      "\n"
      "  --classification PATH   SQANTI3 *_classification.txt (required unless --no-sqanti3)\n"
      "  --no-sqanti3            classify the isoforms here from the intron chains and --ref-gtf (FSM /\n"
      "                          ISM / NIC / NNC; splice motifs and the 3' A content from --reference);\n"
      "                          SQANTI3's RT-switch flag is then not evaluable\n"
      "  --isoforms-bed PATH     caller isoform BED12 (provide this or --isoforms-gtf)\n"
      "  --isoforms-gtf PATH     caller isoform GTF\n"
      "  --ref-gtf PATH          reference GTF; enables novel-junction classification (recommended)\n"
      "  --sj-tab PATH           STAR SJ.tab for short-read corroboration (optional)\n"
      "  --bam PATH              indexed BAM/CRAM for the read-level mapping axis (optional)\n"
      "  --validation-bam PATH   an independent library (another replicate or platform): whole-chain\n"
      "                          reads are counted there instead of in --bam, per library (repeatable)\n"
      "  --reference PATH        genome FASTA (for the variant axis; also decodes a CRAM --bam)\n"
      "  --reference-haplotype PATH   personalized haplotype FASTA for the variant axis, in the\n"
      "                               reference's coordinates: substitutions only (repeatable)\n"
      "  --haplotype-vcf PATH         or the sample's indexed VCF/BCF: its genotype's alleles are the\n"
      "                               haplotypes; substitutions, insertions and deletions are applied\n"
      "                               (repeatable; not with --reference-haplotype)\n"
      "  --vcf-sample NAME            the sample to read in --haplotype-vcf (needed with several samples)\n"
      "  --haplotype-provenance X     rna_derived|wgs|external|unknown (default unknown=circular-risk)\n"
      "  --platform hifi|ont          BAM-axis threshold preset (default hifi). ont is deprecated: since\n"
      "                               ruleset 0.0.7 the indel-near gate reads the excess over the reads'\n"
      "                               own indel rate, so it changes nothing on ONT; removed in 0.2\n"
      "  --pangenome-junctions PATH   graph-supported splice junctions (pangenome reference-bias axis; optional)\n"
      "  --pangenome-provenance X     population|external|sample_derived|unknown (default unknown=circular-risk)\n"
      "  --caller-support PATH        `panisoguard combine` matrix for the multi-caller consensus axis (optional)\n"
      "  --write-kept PATH            also write the input isoform GTF/BED12 filtered to the kept verdicts\n"
      "  --keep-verdicts LIST         verdicts --write-kept keeps (comma-separated; default\n"
      "                               known,known_fragment,confirmed,reference_bias). reference_bias\n"
      "                               leaves out the isoforms with a novel intron that is no splice in\n"
      "                               the sample (deleted or unspliced on its haplotype); add\n"
      "                               reference_bias_deletion to keep them too\n"
      "  --config PATH           rules TOML (optional; built-in defaults otherwise)\n"
      "  --out-prefix PREFIX     writes .adjudicated.tsv / .junctions.tsv / .attribution.jsonl / .provenance.log\n");
}

// Comma-separated verdict names -> set; returns the first unknown name, or "" when all are valid.
std::string parse_verdict_list(const std::string& list, std::set<std::string>& out) {
  static const std::set<std::string> known = {"known", "known_fragment", "confirmed", "reference_bias",
                                              "reference_bias_deletion", "unconfirmed", "artifact", "not_adjudicated"};
  for (const std::string& tok : panisoguard::split(list, ',')) {
    if (tok.empty()) continue;
    if (known.count(tok) == 0) return tok;
    out.insert(tok);
  }
  return "";
}

// The name an isoform is kept under: its verdict, or reference_bias_deletion when a novel intron is no
// splice in the sample, whose genome lacks those bases or holds the reads without a gap. Read from the
// evidence and not from verdict_reason, which says pangenome_path when both axes explain the isoform.
// The junction file of `panisoguard realign` says the same of other people's genomes; it is asked
// only when the sample's own haplotypes do not explain the isoform.
std::string kept_as(const panisoguard::AdjudicationResult& r) {
  const panisoguard::EvidenceVector& ev = r.evidence;
  const bool own = ev.variant_evaluable && !ev.variant_circular;
  const bool no_splice = (own && ev.n_novel_jx_variant_deleted + ev.n_novel_jx_variant_unspliced > 0) ||
                         (!(own && ev.variant_rescue) && !ev.pangenome_circular && ev.n_novel_jx_pangenome_no_splice > 0);
  return r.verdict.verdict == "reference_bias" && no_splice ? "reference_bias_deletion" : r.verdict.verdict;
}

}  // namespace

int cmd_adjudicate(int argc, char** argv) {
  using namespace panisoguard;
  CommonArgs common;
  std::string out_prefix, write_kept;
  std::string keep_verdicts = "known,known_fragment,confirmed,reference_bias";

  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    if (consume_common_arg(a, i, argc, argv, common)) continue;
    if (a == "--out-prefix") {
      if (i + 1 >= argc) { std::fprintf(stderr, "adjudicate: --out-prefix requires an argument\n"); return 1; }
      out_prefix = argv[++i];
    } else if (a == "--write-kept") {
      if (i + 1 >= argc) { std::fprintf(stderr, "adjudicate: --write-kept requires an argument\n"); return 1; }
      write_kept = argv[++i];
    } else if (a == "--keep-verdicts") {
      if (i + 1 >= argc) { std::fprintf(stderr, "adjudicate: --keep-verdicts requires an argument\n"); return 1; }
      keep_verdicts = argv[++i];
    } else if (a == "-h" || a == "--help") {
      usage();
      return 0;
    } else {
      std::fprintf(stderr, "adjudicate: unknown option '%s'\n", a.c_str());
      usage();
      return 1;
    }
  }

  std::set<std::string> keep;
  if (const std::string bad = parse_verdict_list(keep_verdicts, keep); !bad.empty()) {
    std::fprintf(stderr, "adjudicate: --keep-verdicts: unknown verdict '%s'\n", bad.c_str());
    return 1;
  }

  std::string err;
  if (!common_args_ok(common, err) || out_prefix.empty()) {
    std::fprintf(stderr, "adjudicate: %s\n", out_prefix.empty() ? "--out-prefix is required" : err.c_str());
    usage();
    return 1;
  }

  try {
    // Before anything is read or written: no output may be an input file.
    refuse_overwriting_inputs({out_prefix + ".adjudicated.tsv", out_prefix + ".attribution.jsonl",
                               out_prefix + ".junctions.tsv", out_prefix + ".provenance.log", write_kept},
                              input_paths(common));
    const LoadedRun run = load_and_adjudicate(common);
    RunProvenance prov = provenance_for(common, run);
    prov.kept_path = write_kept;
    prov.kept_verdicts = keep_verdicts;
    std::unordered_set<std::string> ids;
    for (const auto& r : run.results) {
      const std::string as = kept_as(r);
      if (keep.count(as)) ids.insert(r.isoform_id);
      else if (as == "reference_bias_deletion" && keep.count("reference_bias")) ++prov.kept_deletion_left_out;
    }
    write_adjudication_outputs(out_prefix, run.results, prov);
    write_junctions_tsv(out_prefix + ".junctions.tsv", run.junctions);
    if (!write_kept.empty()) {
      const std::size_t n = write_kept_isoforms(prov.isoforms_path, !common.isoforms_bed.empty(), write_kept, ids);
      std::fprintf(stderr, "kept %zu of %zu isoforms (%s) -> %s\n", n, run.results.size(), keep_verdicts.c_str(),
                   write_kept.c_str());
      if (prov.kept_deletion_left_out > 0)
        std::fprintf(stderr, "left out %ld reference_bias isoforms with a novel intron that is no splice in the sample "
                     "(--keep-verdicts: reference_bias_deletion keeps them)\n", prov.kept_deletion_left_out);
    }

    std::map<std::string, std::size_t> counts;
    for (const auto& r : run.results) ++counts[to_string(r.verdict.confidence)];
    std::fprintf(stderr, "adjudicated %zu isoforms:\n", run.results.size());
    for (const auto& kv : counts) std::fprintf(stderr, "  %-28s %zu\n", kv.first.c_str(), kv.second);
    std::fprintf(stderr, "wrote %s.{adjudicated.tsv,attribution.jsonl,junctions.tsv,provenance.log}\n", out_prefix.c_str());
  } catch (const std::exception& e) {
    std::fprintf(stderr, "adjudicate: error: %s\n", e.what());
    return 1;
  }
  return 0;
}
