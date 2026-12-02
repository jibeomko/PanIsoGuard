#include "catch2/catch.hpp"

#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "panisoguard/rules.hpp"
#include "test_util.hpp"

using namespace panisoguard;

namespace {
// A novel (NNC) isoform with `n` novel junctions, `k` of them SR-supported, and
// optional artifact-mechanism flags.
EvidenceVector novel_ev(int n, int k, bool noncanonical = false, bool rts = false,
                        double percA = -1.0) {
  EvidenceVector e;
  e.structural_category = "novel_not_in_catalog";
  e.is_novel = true;
  e.chain_available = true;
  e.sj_evaluable = true;
  e.n_novel_junctions = n;
  e.n_novel_jx_sr_supported = k;
  e.canon_evaluable = true;
  e.noncanonical = noncanonical;
  e.rts_evaluable = true;
  e.rts_stage = rts;
  if (percA >= 0) {
    e.percA_evaluable = true;
    e.perc_A_downstream_TTS = percA;
  }
  return e;
}
}  // namespace

TEST_CASE("rule projection over the 2-axis grid", "[rules]") {
  const RuleEngine eng;  // defaults

  CHECK(eng.evaluate(novel_ev(2, 2)).confidence == ConfidenceClass::kNovelConfirmed);
  CHECK(eng.evaluate(novel_ev(2, 2, /*noncanonical=*/true)).confidence == ConfidenceClass::kNovelProbable);
  CHECK(eng.evaluate(novel_ev(2, 1)).confidence == ConfidenceClass::kUnconfirmed);  // PARTIAL never promotes
  CHECK(eng.evaluate(novel_ev(2, 1, /*noncanonical=*/true)).confidence == ConfidenceClass::kUnconfirmed);
  CHECK(eng.evaluate(novel_ev(2, 0)).confidence == ConfidenceClass::kUnconfirmed);
  CHECK(eng.evaluate(novel_ev(2, 0, /*noncanonical=*/true)).confidence == ConfidenceClass::kArtifact);
  // UNSUPPORTED x rt_switch and x degradation also -> ARTIFACT (explicit grid coverage)
  CHECK(eng.evaluate(novel_ev(2, 0, false, /*rts=*/true)).confidence == ConfidenceClass::kArtifact);
  CHECK(eng.evaluate(novel_ev(2, 0, false, false, /*percA=*/70.0)).confidence == ConfidenceClass::kArtifact);

  // perc_A intra-priming threshold matches SQANTI3 default (flag >= 60)
  CHECK(eng.evaluate(novel_ev(2, 0, false, false, /*percA=*/60.0)).confidence == ConfidenceClass::kArtifact);
  CHECK(eng.evaluate(novel_ev(2, 0, false, false, /*percA=*/59.5)).confidence == ConfidenceClass::kUnconfirmed);
}

TEST_CASE("rules: unevaluable novelty support is UNRESOLVED, not a guess", "[rules]") {
  EvidenceVector e = novel_ev(0, 0);
  e.sj_evaluable = false;  // no SR / catalog
  e.n_novel_junctions = 0;
  const Verdict v = RuleEngine().evaluate(e);
  CHECK(v.confidence == ConfidenceClass::kUnresolved);
  CHECK_FALSE(v.rule_trace.empty());
  CHECK_FALSE(v.circularity_flag);  // the SQANTI-only path never sets circularity
}

TEST_CASE("rules: BAM mapping artifact axis", "[rules]") {
  const RuleEngine eng;

  // SR-supported novel but reads map poorly -> NOVEL_PROBABLE (conflicting evidence).
  EvidenceVector sup = novel_ev(1, 1);
  sup.bam_evaluable = true;
  sup.bam_n_junctions_gated = 1;
  sup.bam_n_spanning_total = 10;
  sup.bam_max_frac_low_mapq = 0.8;  // > default 0.5
  Verdict vs = eng.evaluate(sup);
  CHECK(vs.primary_mechanism == Mechanism::kMapping);
  CHECK(vs.confidence == ConfidenceClass::kNovelProbable);

  // Unsupported novel + mapping artifact -> ARTIFACT.
  EvidenceVector uns = novel_ev(1, 0);
  uns.bam_evaluable = true;
  uns.bam_n_junctions_gated = 1;
  uns.bam_n_spanning_total = 10;
  uns.bam_max_frac_supplementary = 0.9;  // > default 0.5
  CHECK(eng.evaluate(uns).confidence == ConfidenceClass::kArtifact);

  // SR axis absent (UNKNOWN support) but a strong mapping artifact is decisive.
  EvidenceVector unk = novel_ev(0, 0);
  unk.sj_evaluable = false;
  unk.n_novel_junctions = 0;
  unk.bam_evaluable = true;
  unk.bam_n_junctions_gated = 1;
  unk.bam_n_spanning_total = 5;
  unk.bam_max_frac_low_mapq = 0.9;
  // 0.0.5: without short reads a mapping sign alone holds the call, it does not reject it
  CHECK(eng.evaluate(unk).confidence == ConfidenceClass::kUnconfirmed);
  CHECK(eng.evaluate(unk).verdict_reason == "mapping_without_short_reads");
}

TEST_CASE("rules: indel-near is a mapping-artifact trigger", "[rules]") {
  const RuleEngine eng;  // default indel_near gate 0.5

  // An indel adjacent to the junction on most spanning reads (an alignment-ambiguous
  // indel mis-rendered as an intron) flags the mapping mechanism even when MAPQ and
  // supplementary fractions are clean. Validated on chr22: catches 41/124 false novel
  // junctions at 100% precision (benchmark/bam_axis). UNSUPPORTED -> ARTIFACT.
  EvidenceVector indel = novel_ev(1, 0);
  indel.bam_evaluable = true;
  indel.bam_n_junctions_gated = 1;
  indel.bam_n_spanning_total = 20;
  indel.bam_max_frac_indel_near = 0.8; indel.bam_max_frac_indel_near_excess = 0.8;  // > default 0.5
  Verdict vi = eng.evaluate(indel);
  CHECK(vi.primary_mechanism == Mechanism::kMapping);
  CHECK(vi.confidence == ConfidenceClass::kArtifact);

  // SR-SUPPORTED + indel mapping artifact -> NOVEL_PROBABLE instead of NOVEL_CONFIRMED (one step, not
  // ARTIFACT): the conflicting-evidence case the projection grid must preserve.
  EvidenceVector sup = novel_ev(1, 1);
  sup.bam_evaluable = true;
  sup.bam_n_junctions_gated = 1;
  sup.bam_n_spanning_total = 20;
  sup.bam_max_frac_indel_near = 0.8; sup.bam_max_frac_indel_near_excess = 0.8;
  Verdict vsup = eng.evaluate(sup);
  CHECK(vsup.primary_mechanism == Mechanism::kMapping);
  CHECK(vsup.confidence == ConfidenceClass::kNovelProbable);

  // Below threshold (the genuine-junction regime, chr22 genuine indel_near max ~0.19):
  // no mapping flag, so a clean SR-supported novel stays NOVEL_CONFIRMED.
  EvidenceVector ok = novel_ev(1, 1);
  ok.bam_evaluable = true;
  ok.bam_n_junctions_gated = 1;
  ok.bam_n_spanning_total = 20;
  ok.bam_max_frac_indel_near = 0.19; ok.bam_max_frac_indel_near_excess = 0.19;
  Verdict vo = eng.evaluate(ok);
  CHECK(vo.primary_mechanism == Mechanism::kNone);
  CHECK(vo.confidence == ConfidenceClass::kNovelConfirmed);
}

TEST_CASE("rules: multi-caller consensus corroborates an UNKNOWN-support novel chain", "[rules]") {
  const RuleEngine eng;  // defaults: consensus_min_callers = 2

  // A novel isoform with NO short-read/catalog axis (UNKNOWN support) and no artifact
  // mechanism is held UNRESOLVED by default...
  EvidenceVector base = novel_ev(0, 0);
  base.sj_evaluable = false;
  base.n_novel_junctions = 0;
  base.catalog_evaluable = true;  // the chain was examined against a catalog
  CHECK(eng.evaluate(base).confidence == ConfidenceClass::kUnresolved);

  // ...but >= 2 independent callers recovering the chain promotes it to NOVEL_PROBABLE (never NOVEL_CONFIRMED:
  // caller agreement is methodological, not experimental, corroboration).
  EvidenceVector consensus = base;
  consensus.consensus_evaluable = true;
  consensus.n_callers = 3;
  Verdict vc = eng.evaluate(consensus);
  CHECK(vc.confidence == ConfidenceClass::kNovelProbable);
  CHECK_FALSE(vc.rule_trace.empty());

  // A single caller does not reach the gate -> still UNRESOLVED.
  EvidenceVector single = base;
  single.consensus_evaluable = true;
  single.n_callers = 1;
  CHECK(eng.evaluate(single).confidence == ConfidenceClass::kUnresolved);

  // Consensus + an artifact mechanism (non-canonical) -> UNCONFIRMED, not NOVEL_PROBABLE.
  EvidenceVector mech = consensus;
  mech.noncanonical = true;
  CHECK(eng.evaluate(mech).confidence == ConfidenceClass::kUnconfirmed);

  // A strong mapping artifact still preempts consensus -> held UNCONFIRMED (0.0.5: was ARTIFACT).
  EvidenceVector mapping = consensus;
  mapping.bam_evaluable = true;
  mapping.bam_n_junctions_gated = 1;
  mapping.bam_n_spanning_total = 10;
  mapping.bam_max_frac_low_mapq = 0.9;
  CHECK(eng.evaluate(mapping).confidence == ConfidenceClass::kUnconfirmed);
  CHECK(eng.evaluate(mapping).verdict_reason == "mapping_without_short_reads");
  // A weak sign (RT switch) does not demote a consensus-supported call.
  EvidenceVector weak = consensus;
  weak.rts_stage = true;
  CHECK(eng.evaluate(weak).confidence == ConfidenceClass::kNovelProbable);
  CHECK(eng.evaluate(weak).verdict_reason == "caller_consensus;rt_switch_sign");
}

TEST_CASE("rules: consensus cannot promote an isoform whose chain or catalog is missing", "[rules]") {
  const RuleEngine eng;
  EvidenceVector ev = novel_ev(0, 0);
  ev.sj_evaluable = false;
  ev.n_novel_junctions = 0;
  ev.consensus_evaluable = true;
  ev.n_callers = 3;
  // SQANTI id did not join the caller GTF: nothing about the chain was verified.
  ev.chain_available = false;
  ev.catalog_evaluable = false;
  Verdict v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnresolved);
  CHECK(v.verdict_reason == "caller_chain_absent");
  // Chain present but no reference catalog (--ref-gtf absent): held too.
  ev.chain_available = true;
  v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnresolved);
  CHECK(v.verdict_reason == "no_short_reads");
  // Both present: the consensus promotion applies.
  ev.catalog_evaluable = true;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kNovelProbable);
}

TEST_CASE("rules: known/partial categories pass through", "[rules]") {
  EvidenceVector fsm;
  fsm.structural_category = "full-splice_match";
  CHECK(RuleEngine().evaluate(fsm).confidence == ConfidenceClass::kKnown);

  EvidenceVector ism;
  ism.structural_category = "incomplete-splice_match";
  CHECK(RuleEngine().evaluate(ism).confidence == ConfidenceClass::kUnconfirmed);
}

TEST_CASE("rules: whole-chain long-read support lifts UNKNOWN to PROBABLE, never CONFIRMED", "[rules][chain]") {
  const RuleEngine eng;  // chain_min_full_reads = 3
  EvidenceVector ev = novel_ev(0, 0);
  ev.sj_evaluable = false;        // no short reads
  ev.n_novel_junctions = 0;
  ev.catalog_evaluable = true;
  ev.chain_evaluable = true;
  ev.chain_n_full_reads = 3;
  Verdict v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kNovelProbable);
  CHECK(v.verdict_reason == "chain_support");
  // below the gate: held
  ev.chain_n_full_reads = 2;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnresolved);
  // with an artifact sign: unconfirmed, not probable
  ev.chain_n_full_reads = 10;
  ev.noncanonical = true;
  v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnconfirmed);
  CHECK(v.verdict_reason == "chain_support_with_noncanonical");
  ev.noncanonical = false;
  // needs an examined chain (catalog), like consensus
  ev.catalog_evaluable = false;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnresolved);
  ev.catalog_evaluable = true;
  // a mapping artifact still preempts it (held, not rejected, without short reads)
  ev.bam_evaluable = true; ev.bam_n_junctions_gated = 1; ev.bam_n_spanning_total = 10; ev.bam_max_frac_low_mapq = 0.9;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnconfirmed);
  ev.bam_max_frac_low_mapq = 0.0;
  // the RT-switch sign keeps the lift; intra-priming and non-canonical hold it
  ev.rts_stage = true;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kNovelProbable);
  CHECK(eng.evaluate(ev).verdict_reason == "chain_support;rt_switch_sign");
  ev.rts_stage = false;
  ev.percA_evaluable = true; ev.perc_A_downstream_TTS = 80.0;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnconfirmed);
  CHECK(eng.evaluate(ev).verdict_reason == "chain_support_with_degradation");
  ev.perc_A_downstream_TTS = 0.0;
  // short-read evidence, when present, decides: UNSUPPORTED is not lifted by chain reads
  ev.sj_evaluable = true; ev.n_novel_junctions = 1; ev.n_novel_jx_sr_supported = 0;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnconfirmed);
}

TEST_CASE("rules: an ISM carried end to end by long reads is a KNOWN_FRAGMENT", "[rules][chain]") {
  const RuleEngine eng;
  EvidenceVector ev;
  ev.structural_category = "incomplete-splice_match";
  ev.chain_available = true;
  ev.chain_evaluable = true;
  ev.chain_n_full_reads = 5;
  ev.percA_evaluable = true;
  ev.perc_A_downstream_TTS = 10.0;
  Verdict v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kKnownFragment);
  CHECK(v.verdict == "known_fragment");
  CHECK(v.verdict_reason == "ism_chain_support");
  // an RT-switch sign is noted, not blocking
  ev.rts_evaluable = true; ev.rts_stage = true;
  CHECK(eng.evaluate(ev).verdict_reason == "ism_chain_support;rts_sign");
  ev.rts_stage = false;
  // the 3' intra-priming sign blocks it
  ev.perc_A_downstream_TTS = 80.0;
  v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnconfirmed);
  CHECK(v.verdict_reason == "ism_intrapriming");
  ev.perc_A_downstream_TTS = 10.0;
  // too few whole-chain reads, or no BAM: the plain ISM pass-through
  ev.chain_n_full_reads = 2;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnconfirmed);
  ev.chain_evaluable = false;
  CHECK(eng.evaluate(ev).verdict_reason == "ism");
}

TEST_CASE("rules: an independent rescue on one axis is not held by a circular-risk rescue on the other", "[rules][rescue]") {
  const RuleEngine eng;
  EvidenceVector ev = novel_ev(1, 0);
  ev.sj_evaluable = false;
  ev.variant_evaluable = true;  ev.variant_rescue = true;  ev.n_novel_jx_variant_created = 1;  ev.haplotype_consistent = true;
  ev.pangenome_evaluable = true;  ev.pangenome_rescue = true;  ev.n_novel_jx_pangenome = 1;

  ev.variant_circular = false;  ev.pangenome_circular = true;   // independent haplotype + unknown graph
  Verdict v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kReferenceBias);
  CHECK(v.verdict_reason == "haplotype_variant");
  CHECK_FALSE(v.circularity_flag);

  ev.variant_circular = true;  ev.pangenome_circular = false;   // independent graph + RNA-derived haplotype
  v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kReferenceBias);
  CHECK(v.verdict_reason == "pangenome_path");

  ev.variant_circular = true;  ev.pangenome_circular = true;    // neither independent: held
  v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnresolved);
  CHECK(v.verdict_reason == "firewall_held");
  CHECK(v.circularity_flag);
}

TEST_CASE("rules: a read-share floor for whole-chain support is off unless the config asks for it", "[rules][chain][config]") {
  EvidenceVector ev = novel_ev(0, 0);
  ev.sj_evaluable = false;
  ev.n_novel_junctions = 0;
  ev.catalog_evaluable = true;
  ev.chain_evaluable = true;
  ev.chain_n_full_reads = 3;
  ev.chain_n_spanning_reads = 700;   // 0.4 % of the reads that span the chain
  CHECK(RuleEngine().evaluate(ev).confidence == ConfidenceClass::kNovelProbable);
  const std::string path = scratch("rules_fraction.toml");
  std::ofstream(path) << "[axis_chain]\nmin_fraction = 0.01\n";
  const RuleEngine eng = RuleEngine::from_toml(path);
  std::remove(path.c_str());
  Verdict v = eng.evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnresolved);
  bool said = false;
  for (const auto& t : v.rule_trace) if (t.find("below min_fraction 0.01") != std::string::npos) said = true;
  CHECK(said);
  ev.chain_n_full_reads = 7;         // 1 %
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kNovelProbable);
  ev.structural_category = "incomplete-splice_match";   // the same floor for a known fragment
  ev.chain_n_full_reads = 3;
  CHECK(eng.evaluate(ev).confidence == ConfidenceClass::kUnconfirmed);
  CHECK(RuleEngine().evaluate(ev).confidence == ConfidenceClass::kKnownFragment);
}

TEST_CASE("rules: a junction equal to a deletion of the sample is reference bias; reads of the other haplotype undo it", "[rules][rescue]") {
  EvidenceVector ev = novel_ev(2, 0);
  ev.variant_evaluable = true;
  ev.n_novel_jx_variant_deleted = 2;
  ev.haplotype_consistent = true;
  ev.variant_rescue = true;
  Verdict v = RuleEngine().evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kReferenceBias);
  CHECK(v.verdict_reason == "haplotype_deletion");
  ev.n_novel_jx_variant_deleted = 1;
  ev.n_novel_jx_variant_created = 1;
  CHECK(RuleEngine().evaluate(ev).verdict_reason == "haplotype_variant;haplotype_deletion");
  // a junction whose reads run through a haplotype without a gap counts like the other two
  ev.n_novel_jx_variant_created = 0;
  ev.n_novel_jx_variant_unspliced = 1;
  CHECK(RuleEngine().evaluate(ev).verdict_reason == "haplotype_deletion;haplotype_unspliced");
  ev.n_novel_jx_variant_deleted = 0;
  ev.n_novel_jx_variant_unspliced = 2;
  CHECK(RuleEngine().evaluate(ev).verdict_reason == "haplotype_unspliced");
  ev.variant_circular = true;                       // and is held by the firewall like them
  v = RuleEngine().evaluate(ev);
  CHECK(v.confidence == ConfidenceClass::kUnresolved);
  CHECK(v.verdict_reason == "firewall_held");
  ev.variant_circular = false;
  ev.n_novel_jx_variant_unspliced = 0;
  ev.n_novel_jx_variant_deleted = 1;
  // one of the two explained junctions is used by reads of the other haplotype: not explained
  ev.n_novel_jx_read_phase_contradicted = 1;
  ev.variant_rescue = false;
  v = RuleEngine().evaluate(ev);
  CHECK(v.confidence != ConfidenceClass::kReferenceBias);
  bool said = false;
  for (const auto& t : v.rule_trace) if (t.find("not counted as explained") != std::string::npos) said = true;
  CHECK(said);
}

TEST_CASE("rules: a config value of the wrong type or outside its range is an error", "[rules][config]") {
  auto with_toml = [](const std::string& body) {
    const std::string path = scratch("rules_cfg.toml");
    std::ofstream(path) << body;
    struct Guard { std::string p; ~Guard() { std::remove(p.c_str()); } } g{path};
    return RuleEngine::from_toml(path).config();
  };
  CHECK(with_toml("[axis_novelty_support]\nconsensus_min_callers = 3\n").consensus_min_callers == 3);
  CHECK(with_toml("[axis_artifact.mapping]\nmax_indel_near_frac = 1.1\n").bam_max_indel_near_frac == Approx(1.1));
  CHECK(with_toml("").chain_min_full_reads == 3);                                         // missing keys keep defaults
  CHECK_THROWS(with_toml("[axis_novelty_support]\nconsensus_min_callers = -1\n"));          // below range
  CHECK_THROWS(with_toml("[axis_novelty_support]\nconsensus_min_callers = 4294967296\n"));  // would wrap to 0
  CHECK_THROWS(with_toml("[axis_novelty_support]\nconsensus_min_callers = \"two\"\n"));     // wrong type
  CHECK_THROWS(with_toml("[axis_chain]\nmin_full_reads = 0\n"));
  CHECK_THROWS(with_toml("[axis_chain]\nmin_full_reads = 2.5\n"));
  CHECK(with_toml("[axis_chain]\nmin_fraction = 0.05\n").chain_min_fraction == Approx(0.05));
  CHECK_THROWS(with_toml("[axis_chain]\nmin_fraction = 1.5\n"));
  CHECK(with_toml("[axis_variant]\nphase_margin = 3\nphase_min_reads = 5\n").variant_phase_min_reads == 5);
  CHECK_THROWS(with_toml("[axis_variant]\nphase_margin = 0\n"));
  CHECK_THROWS(with_toml("[axis_artifact.degradation]\nmax_perc_A_downstream_TTS = 250\n"));
  CHECK_THROWS(with_toml("[axis_artifact.mapping]\nmin_mapq = 300\n"));
  CHECK_THROWS(with_toml("[axis_novelty_support]\nsj_require_canonical_motif = \"yes\"\n"));
  // a section that is not a table, a misspelt key, an unknown section
  CHECK_THROWS(with_toml("axis_chain = 1\n"));
  CHECK_THROWS(with_toml("[axis_artifact]\nmapping = \"wrong\"\n"));
  CHECK_THROWS(with_toml("[axis_chain]\nmin_full_read = 10\n"));
  CHECK_THROWS(with_toml("[axis_novelty]\nsj_min_uniq_reads = 3\n"));
  // the informational sections older configs carried are still accepted
  CHECK_NOTHROW(with_toml("[axis_artifact.rt_switch]\n[confidence]\nclasses = [\"KNOWN\"]\n"));
}

TEST_CASE("a high perc_A with a polyA motif upstream is not intra-priming", "[rules]") {
  RuleEngine eng;
  EvidenceVector e = novel_ev(2, 0, false, false, /*percA=*/70.0);   // UNSUPPORTED, A-rich 3' end
  e.polyA_motif_evaluable = true; e.polyA_motif_found = true;
  const Verdict v = eng.evaluate(e);
  CHECK(v.primary_mechanism == Mechanism::kNone);
  CHECK(v.confidence == ConfidenceClass::kUnconfirmed);                // no sign: held, not an artifact
  bool noted = false;
  for (const auto& t : v.rule_trace) if (t.find("polyA motif is found upstream") != std::string::npos) noted = true;
  CHECK(noted);
}
