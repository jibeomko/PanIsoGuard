#!/usr/bin/env bash
# LRGASP WTC11 reads from ENCODE (public), about 26 GB, into $WORK/raw: PacBio cDNA (three
# replicates), ONT cDNA (replicate 1) and the Illumina pair (replicate 1). Files already there
# are kept.
# Usage: bash dl.sh      (env: WORK as for run.sh; default $BENCH/pig_lrgasp)
set -u
WORK="${WORK:-${BENCH:?set WORK or BENCH}/pig_lrgasp}"; mkdir -p "$WORK/raw"; cd "$WORK/raw"
dl() { [ -s "$2" ] && { echo "have $2"; return; }; curl -sL --retry 5 -o "$2.part" "https://www.encodeproject.org/files/$1/@@download/$1.fastq.gz" && mv "$2.part" "$2" && echo "done $2 $(date '+%T')"; }
dl ENCFF563QZR pb_cdna_rep1.fastq.gz
dl ENCFF370NFS pb_cdna_rep2.fastq.gz
dl ENCFF245IPA pb_cdna_rep3.fastq.gz
dl ENCFF766OAK illumina_rep1_R1.fastq.gz
dl ENCFF644AQW illumina_rep1_R2.fastq.gz
dl ENCFF263YFG ont_cdna_rep1.fastq.gz
