#!/usr/bin/env bash
# panel/fetch_haplotype_panel.sh with its genomes in place already: panel.tsv holds the people of the
# last command and nobody else, and none is left behind by a command that failed.
# Usage: fetch_panel.sh <work dir>
set -euo pipefail
P=$(cd "$(dirname "$0")/../panel" && pwd) W=$1
rm -rf "$W"; mkdir -p "$W/out"; cd "$W"
echo '>chr1' > ref.fa
printf '#!/bin/sh\nexit 1\n' > no_minimap2; chmod +x no_minimap2
for h in $(cut -f1 "$P/hprc_r2_assemblies.tsv" | grep -E '^(HG00146|HG00621|HG02717|HG03516)_'); do
  echo x | gzip > "out/$h.fa.gz"; echo x | gzip > "out/$h.paf.gz"
done
fetch() { MM2=./no_minimap2 bash "$P/fetch_haplotype_panel.sh" out ref.fa "$@"; }
people() { tail -n +2 out/panel.tsv | sed 's/_.*//' | sort | uniq -c | awk '{ printf "%s:%s ", $2, $1 }'; }
is() { [ "$(people)" = "$1" ] || { echo "expected $1, got $(people)" >&2; exit 1; }; }
fetch;                          is "HG00146:2 HG00621:2 HG02717:2 HG03516:2 "
fetch HG00621 HG02717 HG03516;  is "HG00621:2 HG02717:2 HG03516:2 "
fetch HG00146 HG00146;          is "HG00146:2 "
rm out/HG00621_*.paf.gz
if fetch HG00621 2> /dev/null; then echo "a failed alignment was not noticed" >&2; exit 1; fi
[ ! -e out/panel.tsv ] || { echo "panel.tsv is there after a failure" >&2; exit 1; }
echo ok
