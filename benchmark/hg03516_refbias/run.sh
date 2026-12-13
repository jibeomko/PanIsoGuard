#!/usr/bin/env bash
# Reference-bias rescue on real divergent-individual long-read RNA (HG03516, HPRC R2, ESN/AFR).
# All inputs are public (HPRC open S3; GENCODE v49; GRCh38). Heavy: ~14GB download +
# whole-genome asm5 + 11.3M-read splice alignment + IsoQuant (multi-hour).
# SAMPLE=HG02717 or SAMPLE=HG00621 prepares the same folder for the other two individuals of
# ../refbias_3way and ../refbias_cohort (the envelope of this protocol is HG03516's alone).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIG="${PIG:-$HERE/../../build/panisoguard}"
WORK="${WORK:?set WORK to the folder for this individual}"; mkdir -p "$WORK"; cd "$WORK"
GRCH38="${GRCH38:?set GRCH38 to GRCh38.primary_assembly.genome.fa}"   # + .fai
REFGTF="${REFGTF:?set REFGTF to gencode.v49.annotation.gtf}"
SCAN="$HERE/../hg002/scan_variant_axis.py"
ISOQUANT="${ISOQUANT:-isoquant}"; BCF="${BCF:-bcftools}"; TBX="${TBX:-tabix}"
SAMPLE="${SAMPLE:-HG03516}"
case "$SAMPLE" in   # the Kinnex cells and the assembly version HPRC Release 2 lists for each individual
  HG03516) ASM=v1.1.0; CELLS="m84081_240703_203142_s1-m84081_240709_185528_s2" ;;
  HG02717) ASM=v1.0.1; CELLS="m84081_240703_203142_s1-m84081_240709_185528_s2" ;;
  HG00621) ASM=v1.0.1; CELLS="m84046_240713_091428_s4 m84046_240717_125059_s3" ;;
  *) echo "SAMPLE must be HG03516, HG02717 or HG00621" >&2; exit 2 ;;
esac
S3=s3://human-pangenomics/working/HPRC/$SAMPLE

# 1) download Iso-Seq flnc + phased assembly (public, no-sign-request); one cell is flnc.bam, several are flnc1.bam, flnc2.bam
n=0; for c in $CELLS; do n=$((n + 1)); done
i=0; for c in $CELLS; do
  i=$((i + 1)); [ "$n" = 1 ] && out=flnc.bam || out=flnc$i.bam
  aws s3 cp --no-sign-request "$S3/raw_data/PacBio_Kinnex/$SAMPLE.lymph.$c.flnc.bam" "$out"
done
aws s3 cp --no-sign-request "$S3/assemblies/release2/${SAMPLE}_pat_hprc_r2_$ASM.fa.gz" pat.fa.gz
aws s3 cp --no-sign-request "$S3/assemblies/release2/${SAMPLE}_mat_hprc_r2_$ASM.fa.gz" mat.fa.gz

# 2) personal SNV-consensus haplotypes (assembly -> GRCh38 variants -> length-matched consensus)
for H in pat mat; do
  minimap2 -cx asm5 --cs -t 16 "$GRCH38" $H.fa.gz | sort -k6,6 -k8,8n -S4G | \
    paftools.js call -f "$GRCH38" -s $H - > $H.vcf
  "$BCF" view -v snps $H.vcf | "$BCF" sort -Oz -o $H.snv.vcf.gz; "$TBX" -p vcf $H.snv.vcf.gz
  "$BCF" consensus -f "$GRCH38" $H.snv.vcf.gz > ${H}_consensus.fa; samtools faidx ${H}_consensus.fa
done

# 3) RNA: flnc -> splice alignment -> IsoQuant novel transcript models
for f in flnc*.bam; do samtools fastq -@8 "$f"; done | minimap2 -ax splice:hq -uf -t16 "$GRCH38" - | \
  samtools sort -@8 -m2G -o rna.aln.bam - && samtools index rna.aln.bam
"$ISOQUANT" --reference "$GRCH38" --genedb "$REFGTF" --complete_genedb \
  --bam rna.aln.bam --data_type pacbio_ccs -o isoquant_out --threads 32 --prefix iq

# 4) reference-bias scan of the novel junctions vs BOTH personal haplotypes + adjudicate
python3 - "$WORK" <<'PY'
import sys, collections
W=sys.argv[1]; src=f"{W}/isoquant_out/iq/iq.transcript_models.gtf"
def tid(a): return a.split('transcript_id "')[1].split('"')[0] if 'transcript_id "' in a else ""
by=collections.defaultdict(list)
for ln in open(src):
    if ln.startswith('#'): continue
    f=ln.rstrip('\n').split('\t')
    if len(f)<9 or f[2]!='exon': continue
    if '.nic' in tid(f[8]) or '.nnic' in tid(f[8]): by[f[0]].append(ln)
import os; os.makedirs(f"{W}/scan",exist_ok=True)
for ch,ls in by.items(): open(f"{W}/scan/{ch}.novel.gtf","w").writelines(ls)
PY
for chrom in chr{1..22} chrX; do
  g="$WORK/scan/$chrom.novel.gtf"; [ -f "$g" ] || continue
  samtools faidx "$GRCH38" $chrom > "$WORK/scan/$chrom.ref.fa"
  for H in pat mat; do
    samtools faidx ${H}_consensus.fa $chrom > "$WORK/scan/$chrom.$H.fa"
    d="$WORK/scan/$chrom.$H"; mkdir -p "$d"
    python3 "$SCAN" "$WORK/scan/$chrom.ref.fa" "$WORK/scan/$chrom.$H.fa" "$g" $chrom "$d" >/dev/null
    for prov in wgs unknown; do
      tag=$([ "$prov" = wgs ] && echo wgs || echo unk)
      "$PIG" adjudicate --classification "$d/vt.cls" --isoforms-gtf "$d/vt.gtf" \
        --ref-gtf "$d/vt.catalog.gtf" --reference "$WORK/scan/$chrom.ref.fa" \
        --reference-haplotype "$WORK/scan/$chrom.$H.fa" --haplotype-provenance $prov \
        --out-prefix "$d/adj_$tag" >/dev/null
    done
  done
done

# 5) dedup CREATED hits across pat/mat -> refbias_unique.tsv, then emit metrics
python3 "$HERE/dedup_hits.py" "$WORK"
[ "$SAMPLE" = HG03516 ] || exit 0   # the other two folders feed refbias_3way and refbias_cohort
SAMTOOLS=samtools python3 "$HERE/analyze.py" "$WORK" "$REFGTF" "$WORK/rna.aln.bam" \
  --emit-metrics "$HERE/../results/hg03516_refbias/metrics.json"
