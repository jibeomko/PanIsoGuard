# wtc11_refbias: the variant axis on an iPSC line with three sequencing platforms

The real-data checks of the reference-bias rescue so far used lymphoblastoid cell lines sequenced
with PacBio Kinnex and no short reads ([refbias_3way](../refbias_3way),
[refbias_cohort](../refbias_cohort)), or a reference-grade European sample where nothing fired
([gm12878_realdata](../gm12878_realdata)). This protocol runs the variant axis on WTC-11, an
induced pluripotent stem cell line from a Japanese man. LRGASP sequenced it with PacBio cDNA, ONT
cDNA and Illumina RNA-seq ([lrgasp_wtc11](../lrgasp_wtc11)), and the Allen Institute for Cell
Science published a phased call set of its genome.

## Data

- RNA: the lrgasp_wtc11 work folder as it stands. That is minimap2 alignments, IsoQuant 3.13
  models (PacBio 78,256, ONT 39,542), SQANTI3 6.0.1 against GENCODE v49 and the STAR SJ.out.tab of
  the Illumina reads. Its runs without genotypes (`<platform>/adj_<setting>`) are the baseline
  here; for both runs with short reads, the released 0.1.1 writes the same `adjudicated.tsv`.
- Genotypes: 10x Genomics linked-read WGS of WTC-11 (140x), Long Ranger 2.2.2 with GATK 4.0.3
  (`phased_variants.vcf.gz` on GRCh38, public S3 bucket `allencell`). The input is the 4,611,422
  records with FILTER `PASS`: 4,460,259 phased genotypes, 103,469 homozygous `1/1`, 46,768
  unphased heterozygous, 926 `2/1`. Phase blocks have an N50 of 0.6 Mb. These are small variants
  only. Long Ranger's separate deletion calls (`dels.vcf.gz`, 3,890 symbolic `<DEL>`) are not part
  of the input; only the control below reads them.
- Control genotypes: HG00621 (CHS), the two haploid VCFs of assembly calls that
  [refbias_3way](../refbias_3way) `C_vcf` writes.

`adjudicate --haplotype-vcf wtc11.pass.vcf.gz --haplotype-provenance wgs` runs on each platform
with and without the Illumina junctions, otherwise as lrgasp_wtc11 runs it (`--bam`,
`--reference`, `--platform hifi` or `ont`). It runs once more on PacBio without short reads, with
HG00621's genotypes in place of WTC-11's.

## Results

The short reads change no explained junction, so one column per platform:

| | PacBio | ONT |
|---|---:|---:|
| novel junctions | 7,134 | 2,951 |
| explained by WTC-11's genotypes | 74 | 9 |
| by a motif a variant creates (`haplotype_variant`) | 30 | 9 |
| by a deletion equal to the intron (`haplotype_deletion`) | 29 | 0 |
| by reads that fit a haplotype without a gap (`haplotype_unspliced`) | 15 | 0 |
| explained on both haplotypes | 18 | 5 |
| explained junctions with Illumina junction reads | 9 | 0 |
| isoforms moved to `REFERENCE_BIAS` | 63, all NNC | 6 |

Where the verdicts come from:

- PacBio without short reads: 46 `UNCONFIRMED`, 11 `UNRESOLVED` and 6 `NOVEL_PROBABLE` isoforms
  become `REFERENCE_BIAS`. One `NOVEL_PROBABLE` isoform becomes `UNCONFIRMED` because the genotype
  disrupts its splice motif (`haplotype_disrupted`).
- PacBio with short reads: PanIsoGuard called 56 of the 63 `ARTIFACT` without the genotypes. STAR
  aligned the Illumina reads to GRCh38 and reports only 9 of the 74 explained junctions, so the
  short-read axis read the other junctions as unsupported. With the genotypes the same isoforms still leave the
  novel set, now as reference bias rather than as artifacts.
- ONT: 6 `UNCONFIRMED` isoforms (`ARTIFACT` with short reads) become `REFERENCE_BIAS`. One more is
  demoted for a disrupted motif.
- LRGASP validation targets: none of the 248 called target rows changes class (two target sets,
  two platforms, with and without short reads).

Two further checks:

- Read phase. For a junction that only one haplotype explains, the reads that splice there are
  assigned to a haplotype by their alleles at the other heterozygous sites of the same phase
  block. The tool uses the same assignment, dropping a junction whose reads come from the other
  haplotype, so the check is not independent of the verdict; no junction was dropped here, and
  the counts are those before that step. On PacBio all 16 testable junctions are consistent: 589
  junction reads come from the explaining haplotype and none from the other. Another 15 junctions
  have too few assigned reads, and 43 cannot be tested (18 of them are explained on both haplotypes). On ONT, 2 junctions are
  consistent and 1 is mixed (4 reads from the explaining haplotype, 1 from the other). On the
  three HPRC individuals the same check passed 35 of 36 ([refbias_phasing](../refbias_phasing)).
- The second library. The ONT models contain far fewer novel junctions, and only 4 of the 74
  junctions explained on PacBio. Three of those 4 are explained in both runs. The fourth is a
  read-fit explanation (`haplotype_unspliced`), and the ONT reads do not give it.

### Control: another person's genome

With HG00621's genotypes, the same PacBio run explains 81 junctions (68 `REFERENCE_BIAS`
isoforms):

- 49 are among WTC-11's 74, with the same explanation in all 49.
- 25 are explained only by WTC-11's own genotypes (8 motif, 10 deletion, 7 read fit).
- 32 are explained only by HG00621's genotypes: 25 by a deletion equal to the intron, 7 by read
  fit, none by a created motif.

So a wrong genome adds no motif explanation that WTC-11's own calls lack. The extra deletions show
what a small-variant call set does not contain. Of the 25:

- 5 are in WTC-11's own Long Ranger deletion calls (`PASS`).
- 1 is in its small-variant calls, but an SNV called `1|1` inside the `1|0` deletion conflicts
  with it on that haplotype. The tool then leaves that haplotype's motif unknown, as documented in
  [input formats](../../docs/input_formats.md).
- 19, of 33-528 bp, are in neither file.

The deletions WTC-11's small-variant calls do explain are 19-160 bp long (23 of 29 under 50 bp).
A short-read small-variant call set therefore misses deletions in the 50-500 bp range, which an
assembly-based call set carries. Whether WTC-11 carries the 19 is not known from these files,
though its RNA reads have a gap at exactly those coordinates.

### What this does not show

- No junction-level truth. WTC-11's reads were not aligned to a genome built from its genotypes
  (arms B1 and B2 of refbias_3way), so "explained" is the rule's own statement. The read phase is
  the independent check.
- One person and one cell line.

## Reproduce

```bash
# after lrgasp_wtc11 (run.sh all), with BENCH, GRCH38 and REFGTF set (../README.md)
bash run.sh all      # vcf: 2.1 GB download and the PASS filter; adjudicate: four runs; control; score
```

`WORK` defaults to `$BENCH/pig_lrgasp`. `BCFTOOLS` defaults to the `pigval` environment and
`CONTROL` to HG00621's two VCFs under `$BENCH`. Each run uses one thread. Here, with four at once
under a load of about 33 on 32 hardware threads, a PacBio run took 5.0 min and 0.59-0.63 GB, and
an ONT run 10.7-11.0 min and 0.55 GB. Envelope:
[../results/wtc11_refbias/metrics.json](../results/wtc11_refbias/metrics.json).
