#!/usr/bin/env bash
# Batch orchestrator for the 50-individual HPRC Release 2 multi-ancestry cohort.
#
# Subcommands:
#   status         Print a live progress table across all 50 samples (5 superpopulations)
#   phase1_core    Run geno + rna + sub10m + mage + assembly-VCF adjudication on all 50 samples
#                  (leaves 1000G fetch for a single shared batch call in prefetch_1kgp!)
#   prefetch_1kgp  Merge regions.bed across all ready samples and fetch 1000G genotypes in ONE pass
#   phase2_post    Finish 1000G + pangenome + MAGE-1000G adjudications, realign and checks (and optional CLEAN_HEAVY=1)
#   tier1          Run full Arm B2 diploid-assembly calibration on the 3 new Tier-1 representatives
#   all            Execute phase1_core -> prefetch_1kgp -> phase2_post -> tier1 -> score
#
# Optional filters:
#   SUPERPOP=EUR   Restrict batch iteration to one superpopulation (AFR, AMR, EAS, EUR, SAS)
#   CLEAN_HEAVY=1  Disk in two steps: each sample's reads, 10 M arm and IsoQuant scratch go right after
#                  phase1_core, its GRCh38 BAM after phase2_post (new Tier 1: scaffolding after B2)
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${MANIFEST:-$HERE/cohort_50.tsv}"
BENCH="${BENCH:?set BENCH (source benchmark/env.local.sh)}"
KGP="${KGP:-$BENCH/kgp_1000g}"
FILTER_SPOP="${SUPERPOP:-}"

samples() {
  awk -F'\t' -v sp="$FILTER_SPOP" 'NR>1 && (sp=="" || $2==sp) {print $1 "\t" $2 "\t" $3 "\t" $6 "\t" $8 "\t" $11}' "$MANIFEST"
}

# One person's failure (a dropped download, say) must not stop the others; finished stages are skipped on a rerun.
FAILED=()
on() { SAMPLE="$1" bash "$HERE/run_sample.sh" "${@:2}" || FAILED+=("$1 (${*:2})"); }

status() {
  python3 - "$MANIFEST" "$BENCH" "$KGP" <<'PY'
import csv, os, sys, collections
manifest, bench, kgp = sys.argv[1], sys.argv[2], sys.argv[3]
rows = list(csv.DictReader(open(manifest), delimiter="\t"))
counts = collections.Counter()
by_sp = collections.defaultdict(lambda: collections.Counter())

print(f"{'SAMPLE':<9} {'SPOP':<4} {'POP':<4} {'SEX':<3} {'TIER':<13} {'VCF':<4} {'ARMA':<5} {'10M':<4} {'1KGP':<5} {'PAN':<4} {'MAGE':<5} {'B2':<4}")
print("-" * 76)
for r in rows:
    sid = r["sample_id"]; slc = sid.lower(); sp = r["superpop"]
    d = os.path.join(bench, f"pig_{slc}")
    w = os.path.join(d, "refbias_3way")
    c = os.path.join(d, "cohort_runs")
    has_vcf = os.path.exists(os.path.join(d, "pat.hap.vcf.gz.tbi")) and os.path.exists(os.path.join(d, "mat.hap.vcf.gz.tbi"))
    has_arma = os.path.exists(os.path.join(w, "armC_vcf", "wgs.adjudicated.tsv"))
    has_10m = os.path.exists(os.path.join(c, "sub10m", "c_sub10m_asm_vcf.adjudicated.tsv"))
    has_1kgp = os.path.exists(os.path.join(w, "armC_1kgp", "phased.adjudicated.tsv"))
    has_pan = "-" if r["in_hprc_v1"] == "true" else ("ok" if os.path.exists(os.path.join(c, "c_1kgp_pangenome.adjudicated.tsv")) else ".")
    has_mage = "-" if r["in_mage"] != "true" else ("ok" if os.path.exists(os.path.join(c, "c_mage_asm_vcf.adjudicated.tsv")) else ".")
    has_b2 = "-" if not r["tier"].startswith("tier1") else ("ok" if os.path.exists(os.path.join(w, "armB2", "rna.aln.bam")) else ".")
    for k, ok in (("vcf", has_vcf), ("arma", has_arma), ("10m", has_10m), ("1kgp", has_1kgp)):
        if ok: counts[k] += 1; by_sp[sp][k] += 1
    if has_pan == "ok": counts["pan"] += 1
    if has_mage == "ok": counts["mage"] += 1
    if has_b2 == "ok": counts["b2"] += 1
    print(f"{sid:<9} {sp:<4} {r['pop']:<4} {r['sex']:<3} {r['tier']:<13} "
          f"{'ok' if has_vcf else '.':<4} {'ok' if has_arma else '.':<5} {'ok' if has_10m else '.':<4} "
          f"{'ok' if has_1kgp else '.':<5} {has_pan:<4} {has_mage:<5} {has_b2:<4}")
print("-" * 76)
print(f"Summary (N={len(rows)}): VCF={counts['vcf']}/50 | ArmA+C_vcf={counts['arma']}/50 | "
      f"Sub10M={counts['10m']}/50 | 1kGP={counts['1kgp']}/50 | Out-of-v1 Pangenome={counts['pan']}/47 | "
      f"MAGE={counts['mage']}/22 | Tier1-B2={counts['b2']}/6")
PY
}

# Phase 1: run assembly VCFs, Arm A, sub10m, MAGE STAR, and assembly-VCF adjudication, plus emit regions.bed
phase1_core() {
  while IFS=$'\t' read -r sid spop pop tier in_v1 in_mage; do
    # adjudicate_core: assembly-VCF verdicts and regions.bed; the 1000 Genomes calls come for all samples together
    on "$sid" preflight geno rna sub10m adjudicate_core mage
    if [ "${CLEAN_HEAVY:-0}" = "1" ]; then on "$sid" clean_inputs; fi
  done < <(samples)
}

# Shared 1000 Genomes remote tabix fetch across all ready samples missing $KGP/<ID>.kgp.vcf.gz
prefetch_1kgp() {
  mkdir -p "$KGP"
  missing_samples=()
  pair_args=()
  while IFS=$'\t' read -r sid _rest; do
    slc="$(echo "$sid" | tr A-Z a-z)"
    DATA="$BENCH/pig_$slc"; WORK="$DATA/refbias_3way"
    if [ ! -s "$KGP/$sid.kgp.vcf.gz.tbi" ] && [ -s "$WORK/armC_vcf/wgs.junctions.tsv" ]; then
      missing_samples+=("$sid")
      pair_args+=("$WORK/armC_vcf/wgs.junctions.tsv" "$DATA/isoquant_out/iq/iq.transcript_models.gtf")
    fi
  done < <(samples)
  if [ "${#missing_samples[@]}" -eq 0 ]; then
    echo "All ready samples already have 1000 Genomes VCFs in $KGP."
    return 0
  fi
  echo "Merging novel-isoform regions and fetching 1000 Genomes genotypes for ${#missing_samples[@]} samples in one pass..."
  union_bed="$KGP/cohort_union.regions.bed"
  python3 "$HERE/../refbias_3way/novel_isoform_regions.py" "${pair_args[@]}" > "$union_bed"
  bash "$HERE/../refbias_3way/fetch_1kgp.sh" "$KGP" "$union_bed" "${missing_samples[@]}"
}

# Phase 2: finish all PanIsoGuard post-hoc arms (1kGP, pangenome, MAGE, firewall) + optional rolling cleanup
phase2_post() {
  while IFS=$'\t' read -r sid spop pop tier in_v1 in_mage; do
    on "$sid" adjudicate realign checks
    if [ "${CLEAN_HEAVY:-0}" = "1" ]; then on "$sid" clean_final; fi
  done < <(samples)
}

tier1() {
  while IFS=$'\t' read -r sid spop pop tier in_v1 in_mage; do
    [ "$tier" = "tier1_b2_new" ] || continue
    on "$sid" b2
    if [ "${CLEAN_HEAVY:-0}" = "1" ]; then on "$sid" clean_final; fi
  done < <(samples)
}

score() {
  python3 "$HERE/analyze_cohort.py" --manifest "$MANIFEST" --bench "$BENCH" --ref-gtf "${REFGTF:-}" \
    --out-dir "${OUT_DIR:-$BENCH/pig_hprc_cohort_summary}" ${CHECK:+--check "$CHECK"}
}

all() {
  phase1_core
  prefetch_1kgp
  phase2_post
  tier1
  score
}

[ "$#" -eq 0 ] && set -- status
for cmd in "$@"; do "$cmd"; done
[ "${#FAILED[@]}" -eq 0 ] || { printf 'failed: %s\n' "${FAILED[@]}" >&2; exit 1; }
