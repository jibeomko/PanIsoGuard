#!/usr/bin/env bash
# LRGASP WTC11: PanIsoGuard against experimentally validated isoforms on real PacBio cDNA,
# ONT cDNA and Illumina data (ENCODE, public). Stages are idempotent; each is timed with
# /usr/bin/time -v into $WORK/time.<stage>.txt.
#   reads   ENCSR507JOF (PacBio cDNA, 3 reps) ENCSR539ZXJ (ONT cDNA, rep 1) ENCSR673UKZ (Illumina, rep 1)
#   truth   LRGASP Supplementary Data 15 (WTC11 validation analysis) + the WTC11 consolidated models BED
# Usage: run.sh <stage>...  or  run.sh all   (after dl.sh has downloaded the reads into $WORK/raw)
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIG="${PIG:-$HERE/../../build/panisoguard}"
WORK="${WORK:-${BENCH:?set WORK or BENCH}/pig_lrgasp}"
GRCH38="${GRCH38:?set GRCH38 to GRCh38.primary_assembly.genome.fa}"
REFGTF="${REFGTF:?set REFGTF to gencode.v49.annotation.gtf}"
STAR_IDX="${STAR_IDX:?set STAR_IDX to a STAR index of GRCh38 with GENCODE v49}"
THREADS="${THREADS:-16}"
CONDA="${CONDA:-$HOME/miniconda3/envs}"
MM2="${MM2:-$CONDA/flair300/bin/minimap2}"
SAMTOOLS="${SAMTOOLS:-$CONDA/sqanti3/bin/samtools}"
STAR="${STAR:-$CONDA/star274/bin/STAR}"   # must be the STAR version that built $STAR_IDX (a newer index has parameters 2.7.4a rejects); the tracked run used 2.7.11b
ISOQUANT="${ISOQUANT:-$CONDA/isoquant/bin/isoquant}"
SQ3BIN="${SQ3BIN:-$CONDA/sqanti3/bin}"
export PATH="$SQ3BIN:$PATH"
ALL="targets align_pb align_ont star isoquant_pb isoquant_ont sqanti_pb sqanti_ont sqanti_filter adjudicate score"
mkdir -p "$WORK"/{pb,ont,star,targets,models,supp}; cd "$WORK"
log() { echo "[$(date '+%F %T')] $*"; }

if [ -z "${_INNER:-}" ]; then
  [ "${1:-}" = all ] && set -- $ALL
  for s in "$@"; do
    log "== $s"
    if [ -x /usr/bin/time ]; then _INNER=1 /usr/bin/time -v -o "$WORK/time.$s.txt" bash "$HERE/run.sh" "$s"
    else _INNER=1 bash "$HERE/run.sh" "$s"; fi
  done
  exit 0
fi

targets() {  # LRGASP transcript-model BEDs (public) + the two validation sheets -> target chains
  # Supplementary Data 15 of Pardo-Palacios et al. 2024 (Nat Methods 21:1349; MD5 0f86243b66939ab036ec578672edb035) -> one row per target
  [ -s supp/SD15.xlsx ] || curl -sL -o supp/SD15.xlsx 'https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-024-02298-3/MediaObjects/41592_2024_2298_MOESM18_ESM.xlsx'
  [ -s supp/gencode_validation_targets.tsv ] || python3 "$HERE/sd15.py" supp/SD15.xlsx supp
  cd models
  [ -s WTC11_consolidated.bed.gz ] || curl -sL -o WTC11_consolidated.bed.gz https://cgl.gi.ucsc.edu/data/LRGASP/consolidated-models/hg38/WTC11_consolidated.bed.gz
  for f in LRGASP_manual_annotation.human.all.bed.gz human_GENCODE_tmerge_transcripts.bed.gz; do
    [ -s $f ] || curl -sL -o $f https://cgl.gi.ucsc.edu/data/LRGASP/annotations/human/$f
  done
  cd ..
  [ -s targets/targets_gencode.tsv ] || python3 "$HERE/targets.py" supp models targets
}
align_pb() {
  [ -s pb/pb.bam.bai ] && return
  zcat raw/pb_cdna_rep1.fastq.gz raw/pb_cdna_rep2.fastq.gz raw/pb_cdna_rep3.fastq.gz \
    | $MM2 -ax splice:hq -uf --MD -t "$THREADS" "$GRCH38" - 2> pb/mm2.log \
    | $SAMTOOLS sort -@4 -m 2G -o pb/pb.bam - && $SAMTOOLS index pb/pb.bam
}
align_ont() {
  [ -s ont/ont.bam.bai ] && return
  zcat raw/ont_cdna_rep1.fastq.gz \
    | $MM2 -ax splice --MD -t "$THREADS" "$GRCH38" - 2> ont/mm2.log \
    | $SAMTOOLS sort -@4 -m 2G -o ont/ont.bam - && $SAMTOOLS index ont/ont.bam
}
star() {
  [ -s star/SJ.out.tab ] && return
  $STAR --genomeDir "$STAR_IDX" --readFilesIn raw/illumina_rep1_R1.fastq.gz raw/illumina_rep1_R2.fastq.gz \
    --readFilesCommand zcat --twopassMode Basic --outSAMtype None --runThreadN "$THREADS" --outFileNamePrefix star/ > star/star.log 2>&1
}
isoquant_pb()  { [ -s pb/isoquant/iq/iq.transcript_models.gtf ] || $ISOQUANT --reference "$GRCH38" --genedb "$REFGTF" --complete_genedb --bam pb/pb.bam --data_type pacbio_ccs -o pb/isoquant --threads 32 --prefix iq > pb/isoquant.log 2>&1; }
isoquant_ont() { [ -s ont/isoquant/iq/iq.transcript_models.gtf ] || $ISOQUANT --reference "$GRCH38" --genedb "$REFGTF" --complete_genedb --bam ont/ont.bam --data_type nanopore -o ont/isoquant --threads 32 --prefix iq > ont/isoquant.log 2>&1; }
sqanti() {  # <isoforms.gtf> <outdir>
  [ -s "$2/iq_classification.txt" ] && return
  sqanti3_qc.py --isoforms "$1" --refGTF "$REFGTF" --refFasta "$GRCH38" -o iq -d "$2" --report skip -t 4 -n 4 > "$2.log" 2>&1
}
sqanti_pb()  { sqanti pb/isoquant/iq/iq.transcript_models.gtf pb/sq; }
sqanti_ont() { sqanti ont/isoquant/iq/iq.transcript_models.gtf ont/sq; }
sqanti_filter() {  # SQANTI3's default rules filter on the same classifications, for the comparison in score_lrgasp.py
  for p in pb ont; do
    [ -s $p/sq_rules/rules_RulesFilter_classification.txt ] || sqanti3_filter.py rules --sqanti_class $p/sq/iq_classification.txt -o rules -d $p/sq_rules --skip_report > $p/sq_rules.log 2>&1
  done
}
adjudicate() {
  for p in pb ont; do
    preset=$([ $p = pb ] && echo hifi || echo ont)
    common=(--classification $p/sq/iq_classification.txt --isoforms-gtf $p/isoquant/iq/iq.transcript_models.gtf --ref-gtf "$REFGTF"
            --bam $p/$p.bam --reference "$GRCH38" --platform $preset)
    [ -s $p/adj_sr.adjudicated.tsv ]   || "$PIG" adjudicate "${common[@]}" --sj-tab star/SJ.out.tab --out-prefix $p/adj_sr   > $p/adj_sr.log 2>&1
    [ -s $p/adj_nosr.adjudicated.tsv ] || "$PIG" adjudicate "${common[@]}"                       --out-prefix $p/adj_nosr > $p/adj_nosr.log 2>&1
  done
}
score() { python3 "$HERE/score_lrgasp.py" --work "$WORK" --emit-metrics "$HERE/../results/lrgasp_wtc11/metrics.json"; }

for s in "$@"; do "$s"; done
