#!/usr/bin/env bash
# The variant axis on WTC-11: an iPSC line (not an LCL), one person with PacBio cDNA, ONT cDNA
# and Illumina short reads (the LRGASP WTC11 data of ../lrgasp_wtc11), and a public phased call
# set of the same line (Allen Institute for Cell Science, 10x linked-read WGS, Long Ranger 2.2.2
# with GATK 4.0.3). The runs without genotypes are the ones lrgasp_wtc11 wrote; this protocol
# adds the same runs with the genotypes, and one control run with another person's genotypes.
# Usage: run.sh <stage>...  or  run.sh all      (stages: vcf adjudicate control score)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIG="${PIG:-$HERE/../../build/panisoguard}"
WORK="${WORK:-${BENCH:?set WORK or BENCH}/pig_lrgasp}"   # the lrgasp_wtc11 work folder
GRCH38="${GRCH38:?set GRCH38 to GRCh38.primary_assembly.genome.fa}"
REFGTF="${REFGTF:?set REFGTF to gencode.v49.annotation.gtf}"
BCFTOOLS="${BCFTOOLS:-${CONDA:-$HOME/miniconda3/envs}/pigval/bin/bcftools}"
CONTROL="${CONTROL:-${BENCH:-}/pig_hg00621/mat.hap.vcf.gz ${BENCH:-}/pig_hg00621/pat.hap.vcf.gz}"   # refbias_3way C_vcf
U=https://allencell.s3.amazonaws.com/aics/wtc11_linkedread_wgs/supporting_files
OUT=$WORK/wtc11_refbias; mkdir -p "$OUT" "$WORK/genome"; cd "$WORK"
[ "${1:-}" = all ] && set -- vcf adjudicate control score

vcf() {   # 2.1 GB; the records with FILTER PASS
  for f in phased_variants.vcf.gz phased_variants.vcf.gz.tbi summary.csv; do
    [ -s genome/$f ] || { curl -s --retry 5 -o genome/$f.part "$U/$f" && mv genome/$f.part genome/$f; }
  done
  for f in dels.vcf.gz dels.vcf.gz.tbi; do   # Long Ranger's deletion calls, read by score.py only
    [ -s genome/$f ] || { curl -s --retry 5 -o genome/$f.part "$U/$f" && mv genome/$f.part genome/$f; }
  done
  [ -s genome/wtc11.pass.vcf.gz.tbi ] || { "$BCFTOOLS" view -f PASS -Oz -o genome/wtc11.pass.vcf.gz genome/phased_variants.vcf.gz \
    && "$BCFTOOLS" index -t genome/wtc11.pass.vcf.gz; }
}
run() {   # platform, short reads (nosr|sr), output name, haplotype VCF...
  local p=$1 s=$2 name=$3; shift 3
  [ -s "$OUT/$name.adjudicated.tsv" ] && return
  local args=(--classification $p/sq/iq_classification.txt --isoforms-gtf $p/isoquant/iq/iq.transcript_models.gtf --ref-gtf "$REFGTF"
              --bam $p/$p.bam --reference "$GRCH38" --platform "$([ $p = pb ] && echo hifi || echo ont)" --haplotype-provenance wgs)
  [ $s = sr ] && args+=(--sj-tab star/SJ.out.tab)
  for v in "$@"; do args+=(--haplotype-vcf "$v"); done
  /usr/bin/time -f "%e s %M KB" -o "$OUT/$name.time" "$PIG" adjudicate "${args[@]}" --out-prefix "$OUT/$name" > "$OUT/$name.log" 2>&1
}
adjudicate() {
  for p in pb ont; do for s in nosr sr; do run $p $s ${p}_$s genome/wtc11.pass.vcf.gz & done; done; wait
}
control() { run pb nosr control_pb_nosr $CONTROL; }
score() { python3 "$HERE/score.py" --work "$WORK" --bcftools "$BCFTOOLS" --emit-metrics "$HERE/../results/wtc11_refbias/metrics.json"; }

for s in "$@"; do "$s"; done
