#!/usr/bin/env bash
# Per-sample runner for the 50-individual HPRC Release 2 multi-ancestry cohort.
# Compatible with existing $BENCH/pig_<sample_lower> work folders (HG03516, HG02717, HG00621):
# haplotype 1 is stored as pat.fa.gz / pat.hap.vcf.gz and haplotype 2 as mat.fa.gz / mat.hap.vcf.gz
# so ../refbias_3way/run.sh and its scorers run unchanged on Tier-1 B2 calibration samples.
#
# Usage:
#   SAMPLE=HG00146 bash run_sample.sh [all | preflight | dl | geno | rna | sub10m | mage | adjudicate | realign |
#                                      realign_score | checks | b2 | clean_inputs | clean_final]
# Every stage returns early when its output exists, waits until NEED_GB of memory (by stage) and
# MIN_FREE_GB of disk are free, and appends its wall time, peak RSS and the sample's disk use to
# cohort_runs/stage_costs.tsv. One run per sample at a time (lock file).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MANIFEST="${MANIFEST:-$HERE/cohort_50.tsv}"
PIG="${PIG:-$HERE/../../build/panisoguard}"
SAMPLE_ID="$(echo "${SAMPLE:?set SAMPLE to an ID in cohort_50.tsv (e.g. HG00146)}" | tr a-z A-Z)"
SAMPLE_LC="$(echo "$SAMPLE_ID" | tr A-Z a-z)"
BENCH="${BENCH:?set BENCH to the benchmark work directory (source benchmark/env.local.sh)}"
GRCH38="${GRCH38:?set GRCH38 to GRCh38.primary_assembly.genome.fa}"
REFGTF="${REFGTF:?set REFGTF to gencode.v49.annotation.gtf}"
STAR_IDX="${STAR_IDX:-}"
PANGENOME_TSV="${PANGENOME_TSV:-$BENCH/pig_pangenome/wg.pangenome_junctions.tsv}"
KGP="${KGP:-$BENCH/kgp_1000g}"
DATA="${DATA:-$BENCH/pig_$SAMPLE_LC}"
WORK="${WORK:-$DATA/refbias_3way}"
COHORT_DIR="${COHORT_DIR:-$DATA/cohort_runs}"
MIN_FREE_GB="${MIN_FREE_GB:-300}"
IDENTITY_REGION=chr19:1-8000000   # near.bam of the GRCh38 run holds every alignment there (personal_star.py)

THREADS="${THREADS:-16}"
ISOQUANT_THREADS="${ISOQUANT_THREADS:-32}"
CONDA="${CONDA:-$HOME/miniconda3/envs}"
MM2="${MM2:-$CONDA/flair300/bin/minimap2}"
PAFTOOLS="${PAFTOOLS:-$CONDA/flair300/bin/paftools.js}"
K8="${K8:-$CONDA/flair300/bin/k8}"
SAMTOOLS="${SAMTOOLS:-$CONDA/sqanti3/bin/samtools}"
BCFTOOLS="${BCFTOOLS:-$CONDA/pigval/bin/bcftools}"
TABIX="${TABIX:-$CONDA/pigval/bin/tabix}"
ISOQUANT="${ISOQUANT:-$CONDA/isoquant/bin/isoquant}"
STAR="${STAR:-$CONDA/../bin/STAR}"   # must be the version that built STAR_IDX (2.7.11b here)
SQ3BIN="${SQ3BIN:-$CONDA/sqanti3/bin}"
FASTERQ="${FASTERQ:-$CONDA/sratools/bin/fasterq-dump}"   # 3.4.1
AWS="${AWS:-$(command -v aws || echo "$HOME/.local/bin/aws")}"
# sqanti3_*.py start with `#!/usr/bin/env python`: their own environment must come first (flair300 has no Bio)
export PATH="$SQ3BIN:$CONDA/flair300/bin:$PATH"

ROW="$(awk -F'\t' -v s="$SAMPLE_ID" 'NR>1 && $1==s {print; exit}' "$MANIFEST")"
[ -n "$ROW" ] || { echo "Sample $SAMPLE_ID not found in $MANIFEST" >&2; exit 1; }
IFS=$'\t' read -r _SID SUPERPOP POP SEX FAM TIER PHASING IN_V1 FLNC_READS N_BAMS IN_MAGE MAGE_SRR MAGE_READS MAGE_FTP HAP1_S3 HAP2_S3 KINNEX_S3 <<< "$ROW"

mkdir -p "$DATA" "$WORK"/{armA,armC_vcf,armC_1kgp} "$COHORT_DIR"
log() { echo "[$(date '+%F %T')] [$SAMPLE_ID/$SUPERPOP/$POP] $*"; }

# ---- 0. Every tool starts, before hours of alignment depend on it ----------------------
preflight() {
  local t f
  for t in "$PIG" "$MM2" "$K8" "$PAFTOOLS" "$SAMTOOLS" "$BCFTOOLS" "$TABIX" "$ISOQUANT" "$AWS" "$CONDA/liftoff/bin/liftoff"; do
    [ -x "$t" ] || { echo "preflight: missing $t" >&2; return 1; }
  done
  for f in "$GRCH38" "$GRCH38.fai" "$REFGTF" "$PANGENOME_TSV"; do [ -s "$f" ] || { echo "preflight: missing $f" >&2; return 1; }; done
  [ "$IN_MAGE" != "true" ] || { [ -x "$STAR" ] && [ -x "$FASTERQ" ] && [ -s "${STAR_IDX:-/nonexistent}/SA" ]; } || { echo "preflight: STAR, STAR_IDX or fasterq-dump missing" >&2; return 1; }
  if [ "$IN_MAGE" = "true" ]; then   # an older STAR stops at the index's parameter file, hours into the run
    f=$(sed -n 's/^STAR version=//p' "$STAR_IDX/Log.out" | head -1)
    [ "$("$STAR" --version)" = "$f" ] || { echo "preflight: $STAR is $("$STAR" --version), $STAR_IDX was built by $f" >&2; return 1; }
  fi
  for t in sqanti3_qc.py sqanti3_filter.py; do
    "$t" -h > "$COHORT_DIR/preflight.log" 2>&1 || { echo "preflight: $t does not start:" >&2; tail -3 "$COHORT_DIR/preflight.log" >&2; return 1; }
  done
}

# IsoQuant writes its GTF while it runs: work in <out>.tmp, rename when it has finished
isoquant_run() {  # <in.bam> <outdir> <log>
  rm -rf "$2.tmp"
  "$ISOQUANT" --reference "$GRCH38" --genedb "$REFGTF" --complete_genedb --bam "$1" --data_type pacbio_ccs \
    -o "$2.tmp" --threads "$ISOQUANT_THREADS" --prefix iq > "$3" 2>&1
  [ ! -d "$2" ] || mv "$2" "$2.unfinished_$(date +%Y%m%d%H%M%S)"
  mv "$2.tmp" "$2"
}
sqanti_run() {  # <isoforms.gtf> <outdir>: QC (no ORF, no report) + rules filter
  sqanti3_qc.py --isoforms "$1" --refGTF "$REFGTF" --refFasta "$GRCH38" -o iq -d "$2" --report skip -t 4 -n 4 > "$2.log" 2>&1
  sqanti3_filter.py rules --sqanti_class "$2/iq_classification.txt" -o rules -d "$2/rules" --skip_report > "$2.filter.log" 2>&1
}
# The verdict table appears under its final name only when the run has finished
pig_run() {  # <out-prefix> <adjudicate arguments...>
  local p="$1" x; shift
  "$PIG" adjudicate "$@" --out-prefix "$p.tmp" > "$p.log" 2>&1
  for x in provenance.log attribution.jsonl junctions.tsv adjudicated.tsv; do mv "$p.tmp.$x" "$p.$x"; done
}

# ---- 1. Download Kinnex FLNC BAM(s) & HPRC R2 diploid assembly haplotypes ---------------
dl() {
  if ! ls "$DATA"/flnc*.bam >/dev/null 2>&1; then
    IFS=';' read -r -a urls <<< "$KINNEX_S3"
    if [ "${#urls[@]}" -eq 1 ]; then
      log "Downloading Kinnex FLNC BAM -> $DATA/flnc.bam"
      "$AWS" s3 cp --no-sign-request "${urls[0]}" "$DATA/flnc.bam"
    else
      idx=1
      for u in "${urls[@]}"; do
        log "Downloading Kinnex FLNC BAM #$idx -> $DATA/flnc${idx}.bam"
        "$AWS" s3 cp --no-sign-request "$u" "$DATA/flnc${idx}.bam"
        idx=$((idx + 1))
      done
    fi
  fi
  # Store haplotype 1 -> pat.fa.gz and haplotype 2 -> mat.fa.gz for seamless refbias_3way compatibility
  [ -s "$DATA/pat.fa.gz" ] || { log "Downloading haplotype 1 assembly"; "$AWS" s3 cp --no-sign-request "$HAP1_S3" "$DATA/pat.fa.gz"; }
  [ -s "$DATA/mat.fa.gz" ] || { log "Downloading haplotype 2 assembly"; "$AWS" s3 cp --no-sign-request "$HAP2_S3" "$DATA/mat.fa.gz"; }
}

# ---- 2. Call haploid assembly VCFs (substitutions, insertions, deletions vs GRCh38) -----
geno() {
  for H in pat mat; do
    [ -s "$DATA/$H.hap.vcf.gz.tbi" ] && continue
    dl
    log "Calling assembly variants ($H vs GRCh38)"
    if [ ! -s "$DATA/$H.vcf" ]; then
      "$MM2" -cx asm5 --cs -t "$THREADS" "$GRCH38" "$DATA/$H.fa.gz" 2> "$DATA/$H.mm2.log" \
        | LC_ALL=C sort -k6,6 -k8,8n -S4G \
        | "$K8" "$PAFTOOLS" call -f "$GRCH38" -s "$H" - > "$DATA/$H.vcf" 2> "$DATA/$H.call.log"
    fi
    "$BCFTOOLS" sort "$DATA/$H.vcf" 2>/dev/null | sed 's/\t1\/1$/\t1/' | bgzip -c > "$DATA/$H.hap.vcf.gz"
    "$TABIX" -f -p vcf "$DATA/$H.hap.vcf.gz"
    rm -f "$DATA/$H.vcf"
  done
}

# ---- 3. Full-depth GRCh38 long-read pipeline (Arm A: minimap2 -> IsoQuant -> SQANTI3) ---
rna() {
  if [ ! -s "$DATA/rna.aln.bam.bai" ]; then
    dl
    log "Aligning full-depth FLNC reads to GRCh38"
    (for f in "$DATA"/flnc*.bam; do "$SAMTOOLS" fastq -@4 "$f" 2>/dev/null; done) \
      | "$MM2" -ax splice:hq -uf -t "$THREADS" -I 8G "$GRCH38" - 2> "$DATA/mm2.rna.log" \
      | "$SAMTOOLS" sort -@4 -m 2G -o "$DATA/rna.aln.bam" -
    "$SAMTOOLS" index -@4 "$DATA/rna.aln.bam"
  fi
  if [ ! -s "$DATA/isoquant_out/iq/iq.transcript_models.gtf" ]; then
    log "Running IsoQuant (full depth)"
    isoquant_run "$DATA/rna.aln.bam" "$DATA/isoquant_out" "$DATA/iq.log"
  fi
  if [ ! -s "$WORK/armA/sq/rules/rules_RulesFilter_classification.txt" ]; then
    log "Running SQANTI3 QC + default rules filter (full depth)"
    sqanti_run "$DATA/isoquant_out/iq/iq.transcript_models.gtf" "$WORK/armA/sq"
  fi
  library_qc
}

# Library quality, from about 1 % of the primary alignments on chr3: libraries differ in how many reads are spliced,
# and a group difference in the reference-bias rate must not come from that.
library_qc() {
  local out="$COHORT_DIR/library_qc.tsv"
  [ -s "$out" ] && return
  "$SAMTOOLS" view -F 0x904 -s 42.01 "$DATA/rna.aln.bam" chr3 \
    | awk -v OFS='\t' '{ n++; i = gsub(/N/, "", $6); mono += (i == 0); introns += i; len += length($10) }
        END { if (!n) exit 1; print "reads", "mono_exonic_share", "introns_per_read", "mean_read_length"
              printf "%d\t%.4f\t%.3f\t%.0f\n", n, mono / n, introns / n, len / n }' > "$out.tmp"
  mv "$out.tmp" "$out"
}

# ---- 4. Depth-matched 10,000,000-read subsampling arm (unbiased across SMRT cells) ------
sub10m() {
  local sub="$COHORT_DIR/sub10m"
  [ -s "$sub/sq/iq_classification.txt" ] && [ -s "$sub/c_sub10m_asm_vcf.adjudicated.tsv" ] && return
  mkdir -p "$sub"
  geno
  if [ ! -s "$sub/rna.10m.bam.bai" ]; then
    dl
    log "Counting exact FLNC reads and subsampling to 10,000,000 reads (seed 42)"
    local total=0
    for f in "$DATA"/flnc*.bam; do
      c=$("$SAMTOOLS" view -@4 -c "$f")
      total=$((total + c))
    done
    local seed_frac
    seed_frac=$(python3 -c "p = min(0.99999999, 10000000.0 / $total); print(f'42.{int(round(p * 1e8)):08d}')")
    (for f in "$DATA"/flnc*.bam; do "$SAMTOOLS" view -@4 -u -s "$seed_frac" "$f" | "$SAMTOOLS" fastq -@4 - 2>/dev/null; done) \
      | "$MM2" -ax splice:hq -uf -t "$THREADS" -I 8G "$GRCH38" - 2> "$sub/mm2.log" \
      | "$SAMTOOLS" sort -@4 -m 2G -o "$sub/rna.10m.bam" -
    "$SAMTOOLS" index -@4 "$sub/rna.10m.bam"
    local aligned
    aligned=$("$SAMTOOLS" view -@4 -c -F 0x904 "$sub/rna.10m.bam")
    printf '{"flnc_total": %d, "seed_frac": "%s", "primary_aligned": %d}\n' "$total" "$seed_frac" "$aligned" > "$sub/depth.json"
  fi
  if [ ! -s "$sub/isoquant/iq/iq.transcript_models.gtf" ]; then
    log "Running IsoQuant (10M depth-matched)"
    isoquant_run "$sub/rna.10m.bam" "$sub/isoquant" "$sub/isoquant.log"
  fi
  if [ ! -s "$sub/sq/rules/rules_RulesFilter_classification.txt" ]; then
    log "Running SQANTI3 QC + rules filter (10M depth-matched)"
    sqanti_run "$sub/isoquant/iq/iq.transcript_models.gtf" "$sub/sq"
  fi
  if [ ! -s "$sub/c_sub10m_asm_vcf.adjudicated.tsv" ]; then
    log "Running PanIsoGuard (10M depth-matched, assembly VCFs)"
    pig_run "$sub/c_sub10m_asm_vcf" --classification "$sub/sq/iq_classification.txt" \
      --isoforms-gtf "$sub/isoquant/iq/iq.transcript_models.gtf" --ref-gtf "$REFGTF" \
      --bam "$sub/rna.10m.bam" --reference "$GRCH38" \
      --haplotype-vcf "$DATA/mat.hap.vcf.gz" --haplotype-vcf "$DATA/pat.hap.vcf.gz" \
      --haplotype-provenance wgs
  fi
}

# ---- 5. Matched MAGE Illumina short-read RNA-seq -> STAR 2-pass SJ.out.tab --------------
# One set of options for every short-read alignment (mage, realign). GENCODE v49 has 620,000 junctions
# and the second pass adds the sample's: over STAR's default limit of one million the run would stop.
STAR_OPT=(--readFilesCommand zcat --twopassMode Basic --limitSjdbInsertNsj 2000000 --runThreadN "$THREADS")

mage_fastq() {   # from the SRA copy on AWS: ENA's server gave 0.4 MB/s and kept dropping the connection
  local raw="$COHORT_DIR/mage/raw" i n
  [ -s "$raw/R1.fastq.gz" ] && [ -s "$raw/R2.fastq.gz" ] && return 0
  mkdir -p "$raw"
  "$AWS" s3 cp --no-sign-request --only-show-errors "s3://sra-pub-run-odp/sra/$MAGE_SRR/$MAGE_SRR" "$raw/$MAGE_SRR.sra"
  "$FASTERQ" --split-files --force -e 8 -t "$raw" -O "$raw" "$raw/$MAGE_SRR.sra"
  for i in 1 2; do
    n=$(($(wc -l < "$raw/${MAGE_SRR}_$i.fastq") / 4))
    [ "$n" = "$MAGE_READS" ] || { echo "$MAGE_SRR read $i: $n reads, the manifest says $MAGE_READS" >&2; return 1; }
    "$SQ3BIN/bgzip" -@ 8 -c "$raw/${MAGE_SRR}_$i.fastq" > "$raw/R$i.part"
    mv "$raw/R$i.part" "$raw/R$i.fastq.gz"
  done
  rm -f "$raw/$MAGE_SRR.sra" "$raw/${MAGE_SRR}"_[12].fastq
}

mage() {
  [ "$IN_MAGE" = "true" ] || return 0
  local mdir="$COHORT_DIR/mage"
  [ -s "$mdir/SJ.out.tab" ] && return 0
  [ -n "$STAR_IDX" ] && [ -d "$STAR_IDX" ] || { echo "STAR_IDX is required for MAGE alignment" >&2; exit 1; }
  log "MAGE Illumina FASTQs ($MAGE_SRR), STAR 2-pass on GRCh38"
  mage_fastq
  "$STAR" --genomeDir "$STAR_IDX" --readFilesIn "$mdir/raw/R1.fastq.gz" "$mdir/raw/R2.fastq.gz" "${STAR_OPT[@]}" \
    --outSAMtype None --outFileNamePrefix "$mdir/run." > "$mdir/star.log" 2>&1
  rm -rf "$mdir"/run._STAR*
  mv "$mdir/run.Log.final.out" "$mdir/Log.final.out"
  mv "$mdir/run.SJ.out.tab" "$mdir/SJ.out.tab"   # raw/ stays until realign has read it
}

# ---- 6. PanIsoGuard post-hoc runs across all applicable evidence configurations ---------
adjudicate_core() {   # the arm that needs nothing but the sample's own data, and the regions to fetch
  geno
  rna
  local cls="$WORK/armA/sq/iq_classification.txt"
  local gtf="$DATA/isoquant_out/iq/iq.transcript_models.gtf"
  local bam="$DATA/rna.aln.bam"
  local common=(--classification "$cls" --isoforms-gtf "$gtf" --ref-gtf "$REFGTF" --bam "$bam" --reference "$GRCH38")

  # (a) Assembly diploid VCFs (wgs provenance) + circularity firewall check (unknown provenance)
  if [ ! -s "$WORK/armC_vcf/wgs.adjudicated.tsv" ]; then
    log "Adjudicating full-depth with assembly VCFs (wgs)"
    pig_run "$WORK/armC_vcf/wgs" "${common[@]}" \
      --haplotype-vcf "$DATA/mat.hap.vcf.gz" --haplotype-vcf "$DATA/pat.hap.vcf.gz" \
      --haplotype-provenance wgs
  fi
  if [ ! -s "$COHORT_DIR/c_asm_firewall.adjudicated.tsv" ]; then
    log "Adjudicating circularity firewall check (unknown provenance)"
    pig_run "$COHORT_DIR/c_asm_firewall" "${common[@]}" \
      --haplotype-vcf "$DATA/mat.hap.vcf.gz" --haplotype-vcf "$DATA/pat.hap.vcf.gz" \
      --haplotype-provenance unknown
  fi

  # Emit regions.bed for 1000 Genomes short-read VCF extraction (batch-prefetchable)
  if [ ! -s "$WORK/armC_1kgp/regions.bed" ]; then
    python3 "$HERE/../refbias_3way/novel_isoform_regions.py" "$WORK/armC_vcf/wgs.junctions.tsv" "$gtf" > "$WORK/armC_1kgp/regions.bed"
  fi
}

adjudicate() {
  adjudicate_core
  local common=(--classification "$WORK/armA/sq/iq_classification.txt" --isoforms-gtf "$DATA/isoquant_out/iq/iq.transcript_models.gtf"
                --ref-gtf "$REFGTF" --bam "$DATA/rna.aln.bam" --reference "$GRCH38")
  if [ ! -s "$KGP/$SAMPLE_ID.kgp.vcf.gz.tbi" ]; then
    log "Fetching 1000 Genomes high-coverage genotypes for $SAMPLE_ID"
    bash "$HERE/../refbias_3way/fetch_1kgp.sh" "$KGP" "$WORK/armC_1kgp/regions.bed" "$SAMPLE_ID"
  fi

  # (b) 1000 Genomes short-read VCF (phased & unphased)
  for v in phased unphased; do
    [ -s "$WORK/armC_1kgp/$v.adjudicated.tsv" ] && continue
    local f="$KGP/$SAMPLE_ID.kgp.vcf.gz"; [ "$v" = "unphased" ] && f="$KGP/$SAMPLE_ID.kgp.unphased.vcf.gz"
    log "Adjudicating with 1000 Genomes short-read VCF ($v)"
    pig_run "$WORK/armC_1kgp/$v" "${common[@]}" --haplotype-vcf "$f" --haplotype-provenance wgs
  done

  # (c) Out-of-sample HPRC v1.1 population deletions + 1000 Genomes short-read VCF (for the 47 out-of-v1 samples)
  if [ "$IN_V1" = "false" ] && [ -s "$PANGENOME_TSV" ] && [ ! -s "$COHORT_DIR/c_1kgp_pangenome.adjudicated.tsv" ]; then
    log "Adjudicating with 1000G short-read VCF + out-of-sample HPRC v1.1 population deletions"
    pig_run "$COHORT_DIR/c_1kgp_pangenome" "${common[@]}" \
      --haplotype-vcf "$KGP/$SAMPLE_ID.kgp.vcf.gz" --haplotype-provenance wgs \
      --pangenome-junctions "$PANGENOME_TSV" --pangenome-provenance population
  fi

  # (d) Matched MAGE Illumina short-read RNA-seq arms (without genotypes vs with assembly / 1000G VCFs)
  if [ "$IN_MAGE" = "true" ]; then
    mage
    local sj="$COHORT_DIR/mage/SJ.out.tab"
    if [ ! -s "$COHORT_DIR/c_mage_nohap.adjudicated.tsv" ]; then
      log "Adjudicating with MAGE short reads only (no genotypes)"
      pig_run "$COHORT_DIR/c_mage_nohap" "${common[@]}" --sj-tab "$sj"
    fi
    if [ ! -s "$COHORT_DIR/c_mage_asm_vcf.adjudicated.tsv" ]; then
      log "Adjudicating with MAGE short reads + assembly VCFs"
      pig_run "$COHORT_DIR/c_mage_asm_vcf" "${common[@]}" --sj-tab "$sj" \
        --haplotype-vcf "$DATA/mat.hap.vcf.gz" --haplotype-vcf "$DATA/pat.hap.vcf.gz" \
        --haplotype-provenance wgs
    fi
    if [ ! -s "$COHORT_DIR/c_mage_1kgp.adjudicated.tsv" ]; then
      log "Adjudicating with MAGE short reads + 1000 Genomes VCF"
      pig_run "$COHORT_DIR/c_mage_1kgp" "${common[@]}" --sj-tab "$sj" \
        --haplotype-vcf "$KGP/$SAMPLE_ID.kgp.vcf.gz" --haplotype-provenance wgs
    fi
  fi
}

# ---- 6b. The same MAGE reads on the person's own haplotypes (personal_star.py) -----------
# GRCh38 with every call of one haplotype's assembly VCF applied, GENCODE lifted through the chain, one STAR
# index per haplotype with the settings of STAR_IDX. GRCh38 is aligned again here because the comparison
# needs the alignments themselves; its SJ.out.tab must be the one of the mage stage.
realign() {
  [ "$IN_MAGE" = "true" ] || return 0
  local r="$COHORT_DIR/realign" mdir="$COHORT_DIR/mage" ps="$SQ3BIN/python $HERE/personal_star.py"
  local jx="$WORK/armC_vcf/wgs.junctions.tsv" H idx par
  [ -s "$r/metrics.json" ] && return 0
  [ -s "$jx" ] || { echo "realign needs $jx (stage adjudicate)" >&2; return 1; }
  geno; mage; mage_fastq
  par() { awk -v k="$1" '$1 == k { print $2 }' "$STAR_IDX/genomeParameters.txt"; }
  for H in ref mat pat; do
    [ -s "$r/$H/raw.tsv.json" ] && continue
    mkdir -p "$r/$H"; idx="$STAR_IDX"
    if [ $H != ref ]; then
      idx="$r/$H/index"
      if [ ! -s "$r/$H/genome.fa.fai" ]; then
        log "$H: applying the assembly calls to GRCh38"
        "$BCFTOOLS" consensus -f "$GRCH38" -c "$r/$H/genome.chain" -o "$r/$H/genome.fa" "$DATA/$H.hap.vcf.gz" 2> "$r/$H/consensus.log"
        "$SAMTOOLS" faidx "$r/$H/genome.fa"
      fi
      if [ ! -s "$idx/SAindex" ]; then
        log "$H: STAR index"
        $ps lift-gtf --chain "$r/$H/genome.chain" --gtf "$REFGTF" > "$r/$H/genes.gtf"
        rm -rf "$idx" "$idx.tmp"; mkdir "$idx.tmp"
        "$STAR" --runMode genomeGenerate --genomeDir "$idx.tmp" --genomeFastaFiles "$r/$H/genome.fa" --sjdbGTFfile "$r/$H/genes.gtf" \
          --sjdbOverhang "$(par sjdbOverhang)" --genomeSAindexNbases "$(par genomeSAindexNbases)" --runThreadN "$THREADS" \
          --limitGenomeGenerateRAM 60000000000 --outFileNamePrefix "$r/$H/index." --outTmpDir "$r/$H/_index_tmp" > "$r/$H/index.log" 2>&1
        mv "$idx.tmp" "$idx"
      fi
    fi
    log "$H: STAR 2-pass"
    "$STAR" --genomeDir "$idx" --readFilesIn "$mdir/raw/R1.fastq.gz" "$mdir/raw/R2.fastq.gz" "${STAR_OPT[@]}" \
      --outSAMtype BAM Unsorted --outStd BAM_Unsorted --outSAMattributes NH nM --outFileNamePrefix "$r/$H/" 2> "$r/$H/star.log" \
      | $ps count --targets "$jx" $([ $H = ref ] || echo --chain "$r/$H/genome.chain") --out "$r/$H/raw.tsv" --near "$r/$H/near.bam"
    rm -rf "$r/$H"/_STAR* "$r/$H/genes.gtf"; [ $H = ref ] || rm -rf "$idx"   # 30 GB
  done
  cmp <(sort "$r/ref/SJ.out.tab") <(sort "$mdir/SJ.out.tab") || { echo "realign: GRCh38 junctions differ from the mage stage's" >&2; return 1; }

  # the tool's verdicts with these reads, support taken from the own genome, no genotypes given
  $ps own-sj --dir "$r" --targets "$jx" > "$r/own.SJ.out.tab"
  if [ -s "$COHORT_DIR/c_mage_nohap.adjudicated.tsv" ] && [ ! -s "$COHORT_DIR/c_mage_own.adjudicated.tsv" ]; then
    log "Adjudicating with MAGE short reads aligned to the own genome (no genotypes)"
    pig_run "$COHORT_DIR/c_mage_own" --classification "$WORK/armA/sq/iq_classification.txt" --isoforms-gtf "$DATA/isoquant_out/iq/iq.transcript_models.gtf" \
      --ref-gtf "$REFGTF" --bam "$DATA/rna.aln.bam" --reference "$GRCH38" --sj-tab "$r/own.SJ.out.tab"
  fi
  realign_score
}

# The scores of the realignment, with Arm B2 when it exists: b2 calls this again. The haplotypes are rebuilt when
# the last scoring has removed them; the chain files stay.
realign_score() {
  local r="$COHORT_DIR/realign" H
  [ -s "$r/pat/raw.tsv.json" ] || { echo "realign_score needs stage realign" >&2; return 1; }
  for H in mat pat; do
    [ -s "$r/$H/genome.fa.fai" ] && continue
    "$BCFTOOLS" consensus -f "$GRCH38" -o "$r/$H/genome.fa" "$DATA/$H.hap.vcf.gz" 2> "$r/$H/consensus.log"
    "$SAMTOOLS" faidx "$r/$H/genome.fa"
  done
  "$SQ3BIN/python" "$HERE/personal_star.py" score --dir "$r" --targets "$WORK/armC_vcf/wgs.junctions.tsv" --genome "$GRCH38" --sample "$SAMPLE_ID" --b2 "$WORK/armB2/junction_classes.tsv" \
    --verdicts-genotypes "$COHORT_DIR/c_mage_asm_vcf.adjudicated.tsv" --verdicts-grch38 "$COHORT_DIR/c_mage_nohap.adjudicated.tsv" \
    --verdicts-own "$COHORT_DIR/c_mage_own.adjudicated.tsv" > "$r/score.log"
  rm -f "$r"/{mat,pat}/genome.fa "$r"/{mat,pat}/genome.fa.fai
}

# ---- 6c. What the GRCh38 alignments show and clean_final then removes -------------------
checks() {
  local py="$SQ3BIN/python" t="$COHORT_DIR/identity.tsv"
  local vcf=(--mat "$DATA/mat.hap.vcf.gz" --pat "$DATA/pat.hap.vcf.gz")
  if [ ! -s "$COHORT_DIR/annotation_introns.tsv" ]; then
    log "Long reads at the annotated introns that are deletion alleles"
    "$py" "$HERE/annotation_introns.py" count --introns "$HERE/annotation_introns.tsv" --bam "$DATA/rna.aln.bam" "${vcf[@]}" --genome "$GRCH38" > "$COHORT_DIR/annotation_introns.tmp"
    mv "$COHORT_DIR/annotation_introns.tmp" "$COHORT_DIR/annotation_introns.tsv"
  fi
  [ ! -s "$t" ] || return 0
  [ "$IN_MAGE" != "true" ] || [ -s "$COHORT_DIR/realign/ref/near.bam" ] || { echo "checks needs stage realign" >&2; return 1; }
  log "Sample identity of the RNA libraries"
  printf 'source\tsites\tmean_share\tsites_below_half\n' > "$t.tmp"
  "$py" "$HERE/identity.py" --source kinnex --bam "$DATA/rna.aln.bam" "${vcf[@]}" --region "$IDENTITY_REGION" >> "$t.tmp"
  [ "$IN_MAGE" != "true" ] || "$py" "$HERE/identity.py" --source mage --bam "$COHORT_DIR/realign/ref/near.bam" "${vcf[@]}" --region "$IDENTITY_REGION" >> "$t.tmp"
  mv "$t.tmp" "$t"
}

# ---- 7. Tier-1 full diploid-assembly ground-truth calibration (Arm B2) ------------------
b2() {
  if [ "$TIER" != "tier1_b2_done" ] && [ "$TIER" != "tier1_b2_new" ]; then
    log "Skipping Arm B2 ($SAMPLE_ID is $TIER, not Tier-1)"
    return 0
  fi
  if [ -s "$WORK/armB2/sq/rules/rules_RulesFilter_classification.txt" ] && [ -s "$WORK/armB2/junction_classes.tsv" ]; then
    b2_link; return 0
  fi
  dl
  rna
  adjudicate
  log "Running Tier-1 diploid-assembly standard (Arm B2 via ../refbias_3way/run.sh)"
  SAMPLE="$SAMPLE_LC" DATA="$DATA" WORK="$WORK" GRCH38="$GRCH38" REFGTF="$REFGTF" THREADS="$THREADS" CONDA="$CONDA" \
    bash "$HERE/../refbias_3way/run.sh" B2_paf B2_liftoff B2_build B2_align B2_isoquant B2_sqanti
  if [ ! -s "$WORK/armB2/junction_classes.tsv" ]; then
    log "Classifying novel junctions against personal assembly alignments (Arm B2)"
    "$CONDA/sqanti3/bin/python" "$HERE/../refbias_3way/classify_junctions.py" \
      --junctions "$WORK/armA/sq/iq_junctions.txt" \
      --bam-a "$DATA/rna.aln.bam" \
      --bam-b "$WORK/armB2/rna.aln.bam" \
      --fasta-b "$WORK/armB2/diploid.fa" \
      --gtf-b "$WORK/armB2/diploid.gtf" \
      --paf "$WORK/paf/mat.asm5.paf" "$WORK/paf/pat.asm5.paf" \
      --out "$WORK/armB2/junction_classes.tsv"
  fi
  b2_link
}

b2_link() {   # the realignment was scored before Arm B2 existed: score it again with it
  local m="$COHORT_DIR/realign/metrics.json"
  [ ! -s "$m" ] || grep -q created_confirmed_by_assembly "$m" || realign_score
}

# ---- 8. Disk, in two steps ----------------------------------------------------------------
# Finished Tier-1 samples (tier1_b2_done) belong to ../refbias_3way: only their 10 M BAM is removed.
drop() { local f; for f in "$@"; do [ ! -e "$f" ] || rm -rf -- "$f"; done; }
have() { local f; for f in "$@"; do [ -s "$f" ] || { log "not cleaning: $f is missing"; return 1; }; done; }

# After the assembly VCFs, both long-read arms and the assembly-VCF verdicts: what no later stage reads.
clean_inputs() {
  local sub="$COHORT_DIR/sub10m"
  have "$sub/c_sub10m_asm_vcf.adjudicated.tsv" || return 0
  drop "$sub/rna.10m.bam" "$sub/rna.10m.bam.bai" "$sub/isoquant/iq/aux" "$sub/isoquant/iq/iq.extended_annotation.gtf"
  [ "$TIER" != "tier1_b2_done" ] || return 0
  have "$WORK/armC_vcf/wgs.adjudicated.tsv" "$WORK/armA/sq/rules/rules_RulesFilter_classification.txt" \
       "$DATA/pat.hap.vcf.gz.tbi" "$DATA/mat.hap.vcf.gz.tbi" "$DATA/rna.aln.bam.bai" || return 0
  drop "$DATA/isoquant_out/iq/aux" "$DATA/isoquant_out/iq/iq.extended_annotation.gtf"
  if [ "$TIER" = "tier1_b2_new" ]; then have "$WORK/armB2/junction_classes.tsv" || return 0; fi   # B2 still needs the reads and assemblies
  drop "$DATA"/flnc*.bam
  drop "$DATA/pat.fa.gz" "$DATA/mat.fa.gz"
  log "inputs removed; $(du -sh "$DATA" | cut -f1) left"
}

# After every arm of the sample: the GRCh38 alignment (Tier 2), the scaffolding of Arm B2 (new Tier 1).
clean_final() {
  clean_inputs
  [ "$TIER" != "tier1_b2_done" ] || return 0
  have "$COHORT_DIR/library_qc.tsv" "$COHORT_DIR/annotation_introns.tsv" "$COHORT_DIR/identity.tsv" "$WORK/armC_vcf/wgs.adjudicated.tsv" "$COHORT_DIR/c_asm_firewall.adjudicated.tsv" "$COHORT_DIR/sub10m/c_sub10m_asm_vcf.adjudicated.tsv" \
       "$WORK/armC_1kgp/phased.adjudicated.tsv" "$WORK/armC_1kgp/unphased.adjudicated.tsv" || return 0
  if [ "$IN_V1" = "false" ]; then have "$COHORT_DIR/c_1kgp_pangenome.adjudicated.tsv" || return 0; fi
  if [ "$IN_MAGE" = "true" ]; then have "$COHORT_DIR"/c_mage_{nohap,asm_vcf,1kgp}.adjudicated.tsv "$COHORT_DIR/realign/metrics.json" || return 0; fi
  drop "$COHORT_DIR/mage/raw"
  if [ "$TIER" = "tier1_b2_new" ]; then   # keeps both alignments, diploid.fa and diploid.gtf
    local b="$WORK/armB2"
    have "$b/junction_classes.tsv" "$b/sq/rules/rules_RulesFilter_classification.txt" || return 0
    drop "$b"/liftoff_{mat,pat} "$b"/{mat,pat}.fa{,.fai,.mmi} "$b"/gencode_{mat,pat}.gtf "$b"/gencode.v49.gtf{,_db} \
         "$b/diploid.sqanti.gtf" "$b/isoquant/iq/aux" "$b/isoquant/iq/iq.extended_annotation.gtf"
  else
    drop "$DATA/rna.aln.bam" "$DATA/rna.aln.bam.bai"
  fi
  date > "$COHORT_DIR/.finished"   # the driver skips this sample from now on: its inputs are gone
  log "finished; $(du -sh "$DATA" | cut -f1) left"
}

# ---- Driver: each stage in a child under /usr/bin/time, after memory and disk are free ------
if [ -n "${_INNER:-}" ]; then "$1"; exit 0; fi

exec 9> "$COHORT_DIR/.lock"
flock -n 9 || { echo "$SAMPLE_ID is already running (lock $COHORT_DIR/.lock)" >&2; exit 1; }
need_gb() { case "$1" in geno) echo 35;; rna|sub10m|mage) echo 40;; realign) echo 60;; b2) echo 82;; adjudicate*) echo 4;; *) echo 0;; esac; }   # peak RSS of earlier runs, rounded up
wait_free() {
  local m d said=0; m=$(need_gb "$1")
  while :; do
    d=$(df -BG --output=avail "$DATA" | tail -1 | tr -dc 0-9)
    if [[ "$1" != clean_* && "$d" -lt "$MIN_FREE_GB" ]]; then echo "only $d GB free on the disk of $DATA (MIN_FREE_GB=$MIN_FREE_GB)" >&2; exit 1; fi
    awk -v m="$m" '/^MemAvailable/ { exit !($2 / 1048576 >= m) }' /proc/meminfo && return 0
    [ $said = 1 ] || { log "$1 waits for $m GB of free memory"; said=1; }
    sleep 60
  done
}
[ "$#" -eq 0 ] && set -- all
stages=()
for s in "$@"; do
  if [ "$s" = all ]; then
    stages+=(preflight geno rna sub10m adjudicate_core mage adjudicate realign checks)
    [ "$TIER" != "tier1_b2_new" ] || stages+=(b2)
    [ "${CLEAN_HEAVY:-0}" != "1" ] || stages+=(clean_final)
  else stages+=("$s"); fi
done
costs="$COHORT_DIR/stage_costs.tsv"
[ -s "$costs" ] || printf 'finished\tstage\texit\twall_s\tcpu_s\tmax_rss_gb\tdisk_gb\n' > "$costs"
for s in "${stages[@]}"; do
  if [ -e "$COHORT_DIR/.finished" ]; then log "$s: sample finished and cleaned, nothing to do"; continue; fi
  wait_free "$s"
  rc=0; t="$COHORT_DIR/.time.$s"
  _INNER=1 /usr/bin/time -f '%e %U %S %M' -o "$t" bash "${BASH_SOURCE[0]}" "$s" < /dev/null 9>&- || rc=$?
  tail -1 "$t" | awk -v OFS='\t' -v w="$(date '+%F %T')" -v s="$s" -v rc=$rc -v d="$(du -s -BG "$DATA" | tr -dc '0-9\t' | cut -f1)" \
    '{ print w, s, rc, $1, $2 + $3, sprintf("%.1f", $4 * 1024 / 1e9), d }' >> "$costs"
  rm -f "$t"
  [ $rc -eq 0 ] || { log "stage $s failed (exit $rc)"; exit $rc; }
done
