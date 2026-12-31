#!/usr/bin/env bash
# The assemblies `panisoguard realign` aligns reads to: phased genomes of HPRC Release 2, downloaded once.
#
#   fetch_haplotype_panel.sh OUT_DIR GRCh38.fa [PERSON ...]
#
# PERSON is a name of hprc_r2_assemblies.tsv (next to this script; 50 people of 26 populations). Without
# one, the four people the method was validated with: HG00146 (EUR/GBR), HG00621 (EAS/CHS), HG02717
# (AFR/GWD) and HG03516 (AFR/ESN). Leave out the person the reads come from, and relatives.
#
# Per person: 1.8 GB on disk, and two alignments to the reference (about 10 minutes and 26 GB of memory each
# with 16 threads). Needs curl and minimap2. THREADS=N sets the threads (default 8), MM2=PATH the minimap2.
# Genomes that are there already are kept, so the same command goes on after a stop.
# Writes OUT_DIR/panel.tsv, the file for --panel: the people of this command and nobody else, so name everybody
# you want each time. It is there only when all of them are ready.
set -euo pipefail

[ $# -ge 2 ] || { sed -n '2,16s/^# \{0,1\}//p' "$0" >&2; exit 1; }
OUT=$1 REF=$2; shift 2
[ $# -gt 0 ] || set -- HG00146 HG00621 HG02717 HG03516
TABLE=$(cd "$(dirname "$0")" && pwd)/hprc_r2_assemblies.tsv
MM2=${MM2:-minimap2}
command -v "$MM2" > /dev/null || { echo "minimap2 not found (MM2=PATH)" >&2; exit 1; }
[ -s "$REF" ] || { echo "no reference FASTA: $REF" >&2; exit 1; }
for p in "$@"; do
  grep -q "^${p}_" "$TABLE" || { echo "$p is not in $TABLE" >&2; exit 1; }
done

mkdir -p "$OUT"
PANEL=$OUT/panel.tsv
rm -f "$PANEL"   # an earlier one may list people left out now
printf 'name\tpopulation\tfasta\tpaf\n' > "$PANEL.part"
for p in "$@"; do
  while IFS=$'\t' read -r name population url; do
    fa=$OUT/$name.fa.gz paf=$OUT/$name.paf.gz
    if [ ! -s "$fa" ]; then
      echo "$name ($population): downloading" >&2
      curl -fsSL --retry 5 -C - -o "$fa.part" "$url"
      gzip -t "$fa.part"
      mv "$fa.part" "$fa"
    fi
    if [ ! -s "$paf" ]; then
      echo "$name ($population): aligning to the reference" >&2
      "$MM2" -cx asm5 -t "${THREADS:-8}" "$REF" "$fa" 2> "$OUT/$name.minimap2.log" | gzip > "$paf.part"
      mv "$paf.part" "$paf"
    fi
    cut -f1 "$PANEL.part" | grep -qx "$name" ||
      printf '%s\t%s\t%s\t%s\n' "$name" "$population" "$name.fa.gz" "$name.paf.gz" >> "$PANEL.part"
  done < <(grep "^${p}_" "$TABLE")
done
mv "$PANEL.part" "$PANEL"
echo "wrote $PANEL ($(($(wc -l < "$PANEL") - 1)) haplotypes of $*)" >&2
