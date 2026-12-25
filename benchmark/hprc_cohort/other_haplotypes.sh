#!/usr/bin/env bash
# The reads of the novel junctions on other people's haplotypes and on the person's own (other_haplotypes.py has the rule).
#
# Usage: other_haplotypes.sh pick ID...      at most 20 reads per novel junction, from $KEPT/<ID>.bam (other_haplotypes.py keep)
#        other_haplotypes.sh others ID...    on the eight haplotypes of $PANEL, all people in one alignment per haplotype
#        other_haplotypes.sh own ID...       on the person's two haplotypes; fetches the assembly when it is gone
#        other_haplotypes.sh score
# Output: $OUT/<ID>/<person>.<mat|pat>.tsv, $OUT/score.*.tsv. Finished files are skipped.
# The haplotypes of $PANEL carry GENCODE (Liftoff, Arm B2 of ../refbias_3way). A person's own haplotypes do not:
# there an intron is known when it is annotated after it is lifted back to GRCh38.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
: "${BENCH:?}" "${GRCH38:?}" "${REFGTF:?}"
KEPT="${KEPT:-$BENCH/pig_candidate_reads}"
OUT="${OUT:-$BENCH/pig_other_haplotypes}"
PANEL="${PANEL:-HG00146 HG00621 HG02717 HG03516}"
THREADS="${THREADS:-16}"
JOBS="${JOBS:-8}"                       # classifications at the same time, about 4 GB each
CONDA="${CONDA:-$HOME/miniconda3/envs}"
MM2="${MM2:-$CONDA/flair300/bin/minimap2}"
SAMTOOLS="${SAMTOOLS:-$CONDA/sqanti3/bin/samtools}"
AWS="${AWS:-$HOME/.local/bin/aws}"
PY="$CONDA/sqanti3/bin/python"
export HERE BENCH GRCH38 REFGTF OUT CONDA PY SAMTOOLS
mkdir -p "$OUT"
log() { echo "[$(date '+%F %T')] $*"; }
arm() { echo "$BENCH/pig_${1,,}/refbias_3way"; }

one() {  # <ID> <haplotype> <reads on it.bam> <haplotype.fa> <its PAF on GRCh38> <--gtf-b|--gtf-grch38> <gtf>
  local o="$OUT/$1/$2"
  "$SAMTOOLS" view -b -N "$OUT/$1/names" -o "$o.bam" "$3"
  "$PY" "$HERE/../refbias_3way/classify_junctions.py" --junctions "$BENCH/pig_${1,,}/refbias_3way/armA/sq/iq_junctions.txt" \
    --bam-a "$OUT/$1/grch38.bam" --bam-b "$o.bam" --fasta-b "$4" --paf "$5" "$6" "$7" --max-reads 20 --out "$o.classes" 2> "$o.log"
  "$PY" "$HERE/other_haplotypes.py" call --classes "$o.classes" --bam-grch38 "$OUT/$1/grch38.bam" --bam-haplotype "$o.bam" --out "$o.tsv"
  [ -n "${KEEP_BAM:-}" ] || rm "$o.bam"
  rm "$o.classes" "$o.classes.summary.json"
}
export -f one
align() { "$MM2" -ax splice:hq -uf -t "$THREADS" -I 8G "$1" - 2> "$2.log" | "$SAMTOOLS" view -b -o "$2" -; }   # reads from stdin
exons() { [ -s "$2" ] || { awk -F'\t' '$3 == "exon"' "$1" > "$2.part"; mv "$2.part" "$2"; }; }

pick() {
  local id d
  for id in "$@"; do
    d="$OUT/$id"; [ ! -s "$d/grch38.bam" ] || continue
    mkdir -p "$d"
    "$PY" "$HERE/other_haplotypes.py" pick --bam "$KEPT/$id.bam" --junctions "$KEPT/$id.junctions.tsv" > "$d/names"
    "$SAMTOOLS" view -b -N "$d/names" -o "$d/part.bam" "$KEPT/$id.bam"; mv "$d/part.bam" "$d/grch38.bam"
    log "$id: $(wc -l < "$d/names") reads picked"
  done
}

others() {
  local q H h id todo
  for q in $PANEL; do for H in mat pat; do
    h="$q.$H"; todo=()
    for id in "$@"; do [ "$id" = "$q" ] || [ -s "$OUT/$id/$h.tsv" ] || todo+=("$id"); done
    [ ${#todo[@]} -gt 0 ] || continue
    for id in "${todo[@]}"; do "$SAMTOOLS" fastq "$OUT/$id/grch38.bam" 2> /dev/null; done | align "$(arm "$q")/armB2/$H.fa" "$OUT/$h.bam"
    exons "$(arm "$q")/armB2/gencode_$H.gtf" "$OUT/$h.exons.gtf"
    printf '%s\n' "${todo[@]}" | xargs -P "$JOBS" -I{} bash -euo pipefail -c 'one "$@"' _ {} "$h" "$OUT/$h.bam" "$(arm "$q")/armB2/$H.fa" "$(arm "$q")/paf/$H.asm5.paf" --gtf-b "$OUT/$h.exons.gtf"
    rm "$OUT/$h.bam" "$OUT/$h.exons.gtf"
    log "$h: ${#todo[@]} people"
  done; done
}

own() {
  local id H d a fa paf col
  exons "$REFGTF" "$OUT/grch38.exons.gtf"
  for id in "$@"; do for H in mat pat; do
    d="$OUT/$id"; [ ! -s "$d/$id.$H.tsv" ] || continue
    a="$(arm "$id")"; fa="$a/armB2/$H.fa"; paf="$a/paf/$H.asm5.paf"
    if [ ! -s "$fa" ]; then             # haplotype 1 is pat, 2 is mat, as in run_sample.sh
      fa="$d/$H.fa.gz"; col=$([ $H = pat ] && echo hap1_s3 || echo hap2_s3)
      [ -s "$fa" ] || { "$AWS" s3 cp --no-sign-request --only-show-errors "$(awk -F'\t' -v id="$id" -v c="$col" 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == c) k = i } $1 == id { print $k }' "$HERE/cohort_50.tsv")" "$fa.part"; mv "$fa.part" "$fa"; }
    fi
    if [ ! -s "$paf" ]; then
      paf="$d/$H.paf"
      [ -s "$paf" ] || { "$MM2" -cx asm5 --cs -t "$THREADS" "$GRCH38" "$fa" > "$paf.part" 2> "$paf.log"; mv "$paf.part" "$paf"; }
    fi
    "$SAMTOOLS" fastq "$d/grch38.bam" 2> /dev/null | align "$fa" "$d/own.$H.bam"
    one "$id" "$id.$H" "$d/own.$H.bam" "$fa" "$paf" --gtf-grch38 "$OUT/grch38.exons.gtf"
    rm -f "$d/own.$H.bam" "$d/$H".fa.gz{,.fai,.gzi} "$d/$H.paf"
    log "$id.$H: own haplotype"
  done; done
}

score() { "$PY" "$HERE/other_haplotypes.py" score --dir "$OUT" --out "$OUT/score"; }

"$@"
