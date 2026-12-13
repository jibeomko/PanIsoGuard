# Reference bias three ways: GRCh38 pipeline vs personalized-genome pipeline vs PanIsoGuard

Status: run on HG03516, HG02717 and HG00621 (arms A, B1, B2, C and, since 0.1.1, C with the
assembly's calls as VCFs and with the 1000 Genomes short-read calls of the same people).
Numbers: [Results](#results-hg03516-and-hg02717) and
[a third individual](#a-third-individual-hg00621) below, and
[../results/refbias_3way/metrics.json](../results/refbias_3way/metrics.json).

## Question

PanIsoGuard's reference-bias rescue is so far validated against its own criterion (a
splice-site SNV that is non-canonical on GRCh38 and canonical on the person's haplotype)
plus one non-circular phasing check ([refbias_phasing](../refbias_phasing): 35 of 36
heterozygous junctions). The only head-to-head table ([sqanti3_filter_h2h](../sqanti3_filter_h2h))
is on SQANTI-SIM, which is simulated from GRCh38 and therefore contains no reference bias
by construction, so the rescue cannot show there.

This benchmark gives the rescue an independent standard: the novel isoforms that a
full personalized-genome re-analysis of the same reads retains or discards. It asks

1. how much of what the personalized pipeline changes, the post-hoc rescue recovers
   (sensitivity, precision), and at what fraction of the compute;
2. which reference-bias mechanisms the rescue cannot see by construction (indels, SVs,
   mapping shifts, motif-*disrupting* variants), and how large each is.

Expected shape of the result: with SNV-consensus FASTAs (arm C) the rescue should recover most
of the **splice-dinucleotide SNV** class (that is what a FASTA in reference coordinates can
carry) and none of the rest; with the assembly's calls as VCFs (arm C-VCF, 0.1.1) it also reads
insertions and deletions at the motif and deletions equal to a junction, and compares the
junction reads with a haplotype that has an insertion or deletion next to the junction. Arm B1
below isolates the first;
the difference B2 - B1 measures the second. A sensitivity well below 100 % against the full
personalized pipeline is the expected, reportable scope of the method, not a failure.

## Arms

All arms use the same reads (HG03516 Kinnex Iso-Seq flnc, 11.34 M aligned reads), the same
caller (IsoQuant 3.13, `pacbio_ccs`), the same annotation (GENCODE v49) and the same QC
(SQANTI3 6.0.1 + its rules filter). Only the genome the reads are aligned to differs.

| Arm | Genome | Annotation | Extra steps | What it measures |
|---|---|---|---|---|
| A | GRCh38 primary | GENCODE v49 | none | the reference-only pipeline (today's default) |
| B1 | SNV-personalized diploid: `mat_consensus.fa` + `pat_consensus.fa` (GRCh38 backbone with the haplotype's assembly SNVs applied; GRCh38 coordinates) | GENCODE v49, contigs renamed per haplotype | none (same coordinates) | SNV-mediated reference bias only, the component PanIsoGuard models |
| B2 | HPRC R2 phased assembly, diploid: `mat.fa.gz` + `pat.fa.gz` (72 + 74 contigs, chromosome-scale) | GENCODE v49 lifted per haplotype with liftoff | lift junctions back to GRCh38 (`paftools.js liftover` on the asm5 PAF) + read-level cross-check | the full personalized pipeline: SNVs, indels, SVs, assembly-specific sequence |
| C | GRCh38 (arm A's alignment and models) | GENCODE v49 | `panisoguard adjudicate --bam rna.aln.bam --reference GRCh38 --reference-haplotype mat_consensus.fa --reference-haplotype pat_consensus.fa --haplotype-provenance wgs` (no short reads exist for this sample, so the short-read axis is off) | PanIsoGuard post hoc on the reference-only pipeline |
| C-1kGP | as C | GENCODE v49 | the same with one diploid `--haplotype-vcf`: the person's genotypes in the 1000 Genomes high-coverage phased panel (30x Illumina; SNVs, indels, SVs), as phased and with the phase removed | the post-hoc run with the variant calls a short-read WGS study has, independent of the assembly |
| C-VCF | as C | GENCODE v49 | the same with `--haplotype-vcf mat.hap.vcf.gz --haplotype-vcf pat.hap.vcf.gz` instead of the FASTAs: every `paftools.js call` record of each assembly haplotype against GRCh38 (3.8-4.0 M per haplotype: substitutions, insertions, deletions), one haploid VCF per haplotype | the same post-hoc run with the indels the consensus FASTAs leave out |

Arm A alignment and IsoQuant come from [hg03516_refbias](../hg03516_refbias) (68,011
models, 37,568 novel); `A_sqanti` runs SQANTI3 and its rules filter on all of them.

Diploid rather than per-haplotype alignment for B1/B2 because that is what a personalized
pipeline does (each read picks its haplotype). Fallback if IsoQuant or SQANTI3 object to a
6.2 Gb diploid reference: run per haplotype and take the union (a junction counts as
canonical/known if it is on either haplotype, which is also the rescue's rule).

## Unit and labels

The unit is a junction (intron, GRCh38 coordinates, strand) used by at least one
caller-reported novel model (NIC/NNC) in arm A: `J_A` (98,672 for HG03516). Isoform-level
counts (what a user keeps after the SQANTI3 filter in each arm) are reported alongside.

For each `j` in `J_A`, arm A gives its status on GRCh38 (`known`, `novel-canonical`,
`novel-noncanonical`) and the filter outcome of the models that use it.

For arm B (B1 and B2), the label comes from the reads, not from coordinate liftover
alone, because IsoQuant model coordinates can be displaced from where the reads splice
(the P2RX5 case in [hg03516_refbias](../hg03516_refbias)). Take the reads that span `j`
exactly in arm A; find where the same reads splice on the personal genome; lift that
position back to GRCh38 (B2 only; B1 is already in GRCh38 coordinates). Each read falls in
one class, and the junction takes the class with the most reads (a plurality, which need
not be over half; a tie goes to the class whose name sorts last):

| class | meaning |
|---|---|
| `same-canonical` | Same junction, now canonical in the person: the non-canonical flag was reference bias |
| `same-noncanonical` | Same junction, still non-canonical: not reference bias |
| `shifted-known` | the reads splice at a different, GENCODE-annotated junction in the person: the novelty was a mapping artifact of reference bias (indel, SV) |
| `shifted-novel` | different junction, still novel: ambiguous |
| `unspliced` | the reads align through the position without an intron in the person (B2: with no gap at all, so the assembly lacks those bases, see Results) |
| `no-reads` | No read spans the junction exactly in arm A (model coordinate displaced from the reads) |
| `unassessable` | read unaligned, or region not lifted |

Reference-bias truth: `T = same-canonical (non-canonical on GRCh38) + shifted-known +
unspliced`, restricted to `j` that arm A calls novel; `T_core` leaves `unspliced` out (see
Results for why). `T_B1` (SNV only) and `T_B2` (full).

PanIsoGuard's sets, both under `wgs` provenance: `R_rule` = novel junctions that meet the
rescue's own criterion (non-canonical on GRCh38, canonical on a consensus haplotype), i.e.
what the variant axis sees; `R` = novel junctions inside isoforms that got the
`REFERENCE_BIAS` verdict (the verdict needs every novel junction of the isoform explained,
and only NIC/NNC isoforms are adjudicated). `R_unknown` (provenance `unknown`) must be
empty: the firewall check. For arm C-VCF the sets are read from the tool's own junction table:
`V_rule` = novel junctions it reports as `created`, `deleted` or `unspliced` and that the
junction reads do not contradict (`read_phase`), `V` = those inside `REFERENCE_BIAS` isoforms.

## Metrics

- sensitivity `|R and T| / |T|` and precision `|R and T| / |R|`, against `T_B1` and `T_B2`;
  bootstrap CIs over junctions.
- `T_B2 \ R` by mechanism: dinucleotide SNV missed (implementation), SNV outside the
  dinucleotide, indel at the site, SV / assembly-specific exon, alignment shift. This is the
  scope statement.
- `R \ T_B2`: every case inspected by hand (candidate false rescues).
- the blind spot in the other direction: arm-A `novel-canonical` junctions that become
  non-canonical or absent in the person (the scan's DISRUPTED class). PanIsoGuard does not
  model these; report their count.
- isoform level: novel models kept by the SQANTI3 rules filter in A, in B1, in B2, and kept
  by PanIsoGuard in C (`NOVEL_CONFIRMED` / `NOVEL_PROBABLE` + `REFERENCE_BIAS`); in
  particular "discarded in A, kept in B2" vs "rescued in C".
- cost per arm: wall time, CPU-hours, peak RSS, disk; C counted as adjudicate only (arm A
  is sunk cost for both A and C).

## Inputs on disk (HG03516, `$BENCH/pig_hg03516`, 38 GB)

| file | what | made by |
|---|---|---|
| `flnc.bam` (13.5 GB) | Kinnex Iso-Seq flnc, HPRC R2 | `../hg03516_refbias/run.sh`, step 1 |
| `rna.aln.bam` | minimap2 `splice:hq` vs GRCh38; 11,342,107 primary alignments; 66 min wall / 17.4 CPU-h / 23 GB at 16 threads | step 3 |
| `isoquant_out/iq/iq.transcript_models.gtf` | IsoQuant 3.13; 47 min at 32 threads | step 3 |
| `mat.fa.gz`, `pat.fa.gz` | HPRC R2 v1.1.0 phased assembly (`HG03516#2#` and `#1#` prefixes) | step 1 |
| `{mat,pat}.vcf`, `.snv.vcf.gz` | paftools.js call vs GRCh38 (3.2 M SNVs, 0.4 M 1-bp indels, 0.6 M longer indels, 18 k SVs ≥ 50 bp per haplotype) | step 2 |
| `{mat,pat}_consensus.fa` | bcftools consensus, SNV only, length-matched to GRCh38 | step 2 |
| `scan/`, `refbias_unique.tsv` | the 40-junction rescue subset and its per-chromosome adjudicate inputs | steps 4 and 5 |

HG02717 (`$BENCH/pig_hg02717`, made with `SAMPLE=HG02717 ../hg03516_refbias/run.sh`) has the
same set (69,228 models, 24,941 novel; 46 rescue junctions).
HG00621 (`$BENCH/pig_hg00621`, `SAMPLE=HG00621`) has two flnc files, `flnc1.bam` and
`flnc2.bam` (21 GB; `run.sh` aligns every `flnc*.bam`), 63,493 models, 20,088 novel, and 47
rescue junctions.

Reference: `$GRCH38` (`GRCh38.primary_assembly.genome.fa`) and `$REFGTF`
(`gencode.v49.annotation.gtf`).

## Prerequisites and known snags

- liftoff: `conda create -n liftoff --override-channels -c conda-forge -c bioconda liftoff=1.6.3`
  (bioconda has 1.6.3; it pulls minimap2); `run.sh` expects it at `$CONDA/liftoff/bin/liftoff`.
- SQANTI3 (`$CONDA/sqanti3`) works only with that env's `bin` first in
  `PATH`: the wrapper's `#!/usr/bin/env python` otherwise picks another python and fails on
  `BCBio`. `export PATH=$CONDA/sqanti3/bin:$PATH` as the h2h script does.
- The asm5 PAF (`B2_paf`) is kept under `paf/`; `paftools.js liftover <aln.paf>
  <query.bed>` lifts BED in query (assembly) coordinates to the target (GRCh38) and
  writes `contig_start_end[_t5][_t3]` names for partial lifts, which the classifier treats
  as locus-only.
- IsoQuant on the diploid references needs ~2× the GRCh38 run's memory; the machine has
  32 cores / 123 GB, so run arms sequentially, not in parallel with each other.
- Keep IsoQuant's `--complete_genedb` off for the lifted annotation unless liftoff output
  is checked to be complete (liftoff drops genes it cannot place; count them, and mark their
  regions `unassessable`).

## Results (HG03516 and HG02717)

Arm A reports 21,099 (HG03516) and 16,014 (HG02717) junctions used by novel models, 2,959
and 2,233 of them non-canonical on GRCh38. Where the same reads splice on the personal genome:

| label (B arm) | HG03516 B1 | HG03516 B2 | HG02717 B1 | HG02717 B2 |
|---|---:|---:|---:|---:|
| Same-canonical, canonical on GRCh38 (no reference bias) | 17,673 | 16,974 | 13,554 | 13,117 |
| Same-noncanonical, non-canonical on GRCh38 (not reference bias) | 2,727 | 2,503 | 2,058 | 1,877 |
| Same-canonical, non-canonical on GRCh38 (splice-dinucleotide SNV; the rescue's target) | 32 | 35 | 39 | 43 |
| shifted-known (reads use an annotated junction in the person) | 7 | 12 | 11 | 10 |
| Same-noncanonical, canonical on GRCh38 (motif *disrupted* in the person) | 23 | 30 | 7 | 6 |
| shifted-novel | 169 | 255 | 83 | 171 |
| unspliced | 49 | 499 | 21 | 271 |
| unassessable / no-reads | 399 / 20 | 771 / 20 | 223 / 18 | 501 / 18 |

`T_core` (SNV class + shifted-known) = 39 / 47 (HG03516 B1 / B2) and 50 / 53 (HG02717). B2
adds the SNV-class and shifted-known junctions that the SNV-only genome cannot show: indels
and assembly-specific sequence at the splice site.

`unspliced` is left out of `T_core`. B2's 499 (HG03516) are short (median 82 bp, 55 % ≤ 100
bp; median 4 reads): on the diploid assembly the reads run through the position without an
intron. 308 of them are `same-canonical` on the SNV genome (B1), which has GRCh38's sequence
there and so shows the same gap as GRCh38. On the assembly the reads cross every one of these
positions with no gap: not one unspliced read (6,991 in HG03516) has a deletion operation of
the intron's length there (column `n_unspliced_deletion_op`), so the assembly lacks those
bases at all 499 junctions and the GRCh38 pipeline reports a difference between the two
genomes as an intron. 221 of them equal a deletion in the assembly's own calls, and at 134 more
the junction reads fit a haplotype of those calls without a gap (the VCF arm below); the other
144 are written differently in the calls or are not in them
([three checks](#three-checks-on-the-standard)). `T_core` keeps to the classes that do not
depend on how a deletion is written.
HG02717 shows the same (271 on B2, 21 on B1; 130 equal a deletion, 64 more are found from the
reads).

### Rule level and verdict level

| | HG03516 B1 | HG03516 B2 | HG02717 B1 | HG02717 B2 |
|---|---:|---:|---:|---:|
| `R_rule` (junctions meeting the rescue criterion) | 35 | 35 | 42 | 42 |
| `R_rule and T` | 31 | 31 | 37 | 38 |
| rule precision | 0.886 | 0.886 | 0.881 | 0.905 |
| rule sensitivity, SNV class | 31 / 32 = 0.969 | 31 / 35 = 0.886 | 37 / 39 = 0.949 | 38 / 43 = 0.884 |
| rule sensitivity, `T_core` | 0.795 | 0.660 | 0.740 | 0.717 |
| `R` (junctions in `REFERENCE_BIAS` isoforms) | 13 (18 isoforms) | 13 | 22 (28 isoforms) | 22 |
| `R and T` | 12 | 12 | 21 | 19 |
| verdict precision (95 % CI) | 0.923 (0.77-1.00) | 0.923 | 0.955 (0.86-1.00) | 0.864 (0.73-1.00) |
| verdict sensitivity, SNV class (95 % CI) | 0.375 (0.22-0.56) | 0.343 (0.20-0.51) | 0.538 (0.38-0.69) | 0.442 (0.30-0.58) |

The motif criterion itself finds 31 of 32 (HG03516) and 37 of 39 (HG02717) SNV-class
junctions on B1. The `R_rule` junctions outside `T` (4 and 5) are `same-noncanonical` in the
person: the haplotype with the canonical motif exists, but the reads come from the other
one (the rescue is allele-agnostic; [refbias_phasing](../refbias_phasing) found
the same 1-in-10). Shifted-known junctions (indel / SV mapping shifts) are not caught: the
FASTA route cannot carry indels (the VCF arm below reads them at the splice site, not where
they move a junction to another position).

The drop from `R_rule` to `R` (35 to 13 and 42 to 22) is not the criterion. Of the SNV-class
junctions in `T_B1` without a rescue verdict (20 and 18): 15 and 10 sit in isoforms with
another novel junction the haplotypes do not explain (the verdict needs all of them), 4 and
6 are in isoforms outside NIC/NNC (not adjudicated), 1 and 2 are criterion misses. B2 adds
3 criterion misses in each individual, the non-SNV variants. `R minus T` is one junction in
HG03516 (chr6:136,665,560-136,668,208) and one locus in HG02717 (three junctions sharing the
acceptor chr6:130,022,220), all `same-noncanonical` in the person: candidate false rescues,
1 of 13 and 1-3 of 22.

### With the assembly's calls as VCFs: insertions, deletions and the reads' haplotype (0.1.1)

Arm C-VCF, against the assembly arm B2 (B1 carries GRCh38's sequence wherever the person has
an insertion or deletion, so it cannot label these):

| | HG03516 | HG02717 |
|---|---:|---:|
| `T` on B2 (SNV class + shifted-known + unspliced) | 35 + 12 + 499 = 546 | 43 + 10 + 271 = 324 |
| junctions the haplotypes explain: `created` / `deleted` / `unspliced` (from the reads) | 37 / 229 / 136 | 45 / 135 / 65 |
| of them contradicted by the junction reads | 1 | 1 |
| `V_rule` | 401 | 244 |
| `V_rule and T` | 389 | 235 |
| precision (95 % CI) | 0.970 (0.95-0.99) | 0.963 (0.94-0.98) |
| sensitivity over `T` (95 % CI) | 0.712 (0.67-0.75) | 0.725 (0.68-0.77) |
| `created`: in the SNV class / all | 33 / 36 = 0.917 | 41 / 45 = 0.911 |
| SNV-class junctions found | 33 / 35 = 0.943 | 41 / 43 = 0.953 |
| `deleted`: `unspliced` on B2 / all | 221 / 229 = 0.965 | 130 / 134 = 0.970 |
| found from the reads: `unspliced` on B2 / all | 134 / 136 = 0.985 | 64 / 65 = 0.985 |
| `unspliced` junctions of B2 found | 355 / 499 = 0.711 | 194 / 271 = 0.716 |
| `V` (junctions in `REFERENCE_BIAS` isoforms) | 161 (206 isoforms) | 108 (136 isoforms) |
| `V and T` | 159 = 0.988 | 105 = 0.972 |

- **The motif class.** Two more SNV-class junctions per individual than the FASTA route
  (33 and 41 against 31 and 38 on B2): one made canonical by a 1-2 bp insertion or deletion
  inside the motif, and chr19:41,565,056-41,565,563, where both haplotypes carry a 4-bp
  insertion exactly at the acceptor and the 491 and 1,186 junction reads show that it is
  intronic. The misses left (2 and 2) have no variant at the splice site in the call set. The
  junctions `created` outside the class are `same-noncanonical` in the person (3 and 3) and
  one `shifted-novel`; none has enough assigned reads to be contradicted.
- **The reads' haplotype.** HG03516 chr3:184,709,997-184,735,943 is canonical on the maternal
  haplotype only and all 3 assigned junction reads are paternal: `contradicted`, so the
  junction is no longer counted as reference bias (its isoform is `genic`, a category that is
  not adjudicated, so no verdict changes). That is the one junction
  [refbias_phasing](../refbias_phasing) found contradicted, an alignment artifact, and
  the precision of `created` rises from 0.886 to 0.917. Of the 37 and 45 `created` junctions,
  13 and 16 are `consistent`, 8 and 14 `uninformative`, 15 and 15 explained on both haplotypes.
- **Deletions equal to a junction.** 229 and 135 novel junctions of arm A equal a deletion one
  of the assembly haplotypes carries against GRCh38. On the assembly, 221 and 130 of them are
  `unspliced`: the reads run through without an intron, because the person's genome does not
  have those bases. The GRCh38 pipeline reports each as a novel intron. Where the deletion is
  heterozygous and at least 3 junction reads can be assigned, they come from the deletion
  haplotype only at 20 of 23 (HG03516) and 21 of 24 (HG02717) junctions; 3 and 2 are `mixed`
  and 1 (HG02717, in the IGH locus) is `contradicted`. This revises the reading of
  `unspliced` above: 44-48 % of that class equals a called deletion, and B1's `same-canonical`
  label for them says only that B1 has GRCh38's sequence there. The other 278 and 141
  `unspliced` junctions have no equal deletion in the call set, although the reads cross them
  with no gap on the assembly too ([three checks](#three-checks-on-the-standard)).
- **Junctions the reads explain.** Where no called deletion equals the intron but a haplotype
  of the calls has an insertion or deletion within 100 bases of it, the tool compares each
  junction read with that haplotype's sequence, without a gap, and with the same stretch with
  the gap. A haplotype explains the junction when at least 2 reads are compared with it and
  80 % of them are within 3 edits of it and nearer to it than to either sequence with the gap.
  136 and 65 junctions are `unspliced` in the tool's table this way, and 134 and 64 of them are
  `unspliced` on the assembly. The three others are `shifted-novel` there, the reads splice at
  another unannotated junction: chr7:1,089,401-1,089,432 in both individuals and
  chr1:24,799,645-24,800,043 in HG03516, with 2 to 4 reads each. With these, 355 of 499 and 194
  of 271 junctions of the class are found (71 % and 72 %). The `created` and `deleted` junctions
  are the ones the tool reported before it compared the reads, and the only isoforms whose
  verdict differs are the 62 and 28 that became `REFERENCE_BIAS` (49 and 20 were `UNCONFIRMED`,
  9 and 2 `UNRESOLVED`, 4 and 6 `NOVEL_PROBABLE`). Where one haplotype of two holds the reads
  and at least 3 reads can be assigned by the person's other heterozygous sites, they come
  from that haplotype at 16 of 16 and 6 of 6 junctions.
- **Verdicts.** 206 and 136 isoforms are `REFERENCE_BIAS` (18 and 28 with the FASTAs): 126 and
  80 by `haplotype_deletion`, 61 and 26 by `haplotype_unspliced`, 1 and 2 by both, 18 and 28 by
  `haplotype_variant`. SQANTI3's rules filter in arm A discards 199 and 129 of them (all of the
  `haplotype_variant` ones; 124 of 126 and 76 of 80 of the deletions; 56 of 61 and 23 of 26 of
  those found from the reads).
- **Not seen.** `shifted-known` (12 and 10: the reads use an annotated junction at another
  position in the person) stays out of reach: 1 of them equals a deletion, the rest need the
  alignment on the personal genome.
- **Cost.** One run, genome-wide with `--bam` and the two VCFs: 4.2 and 6.4 min, 0.6 GB
  (comparing the reads adds 5-13 % of CPU time).

### With a call set that does not come from the assembly: 1000 Genomes short reads (0.1.1)

In the arm above the variant calls and the standard are the same assembly. Both individuals are
also in the 1000 Genomes high-coverage panel: SNVs, indels and SVs called from 30x Illumina
reads of 3,202 samples and phased with the pedigree (Byrska-Bishop et al., Cell 2022). That is
the input a study with short-read WGS of its sample has, and it owes nothing to the assembly.
`fetch_1kgp.sh` reads each person's genotypes through the remote index (in the regions of the
isoforms that have a novel junction; the panel is 30 GB) into one diploid VCF, and `C_1kgp`
runs it twice: as phased, and with every `|` written `/`, as an unphased call set gives them.
On chr22, 98.9 % and 98.3 % of each call set's SNV alleles are also in that person's assembly
calls (the scorer's same-person check). Standard as before: where the same reads splice on the
assembly (B2).

| | HG03516: assembly calls | 1000 Genomes, phased | phase removed | HG02717: assembly calls | 1000 Genomes, phased | phase removed |
|---|---:|---:|---:|---:|---:|---:|
| `V_rule` (junctions explained, not contradicted by the reads) | 401 | 156 | 149 | 244 | 116 | 114 |
| `V_rule and T` | 389 | 148 | 140 | 235 | 110 | 107 |
| precision (95 % CI) | 0.970 (0.95-0.99) | 0.949 (0.91-0.98) | 0.940 (0.90-0.97) | 0.963 (0.94-0.98) | 0.948 (0.91-0.99) | 0.939 (0.89-0.98) |
| sensitivity over `T` (95 % CI) | 71 % (67-75 %) | 27 % (23-31 %) | 26 % (22-29 %) | 73 % (68-77 %) | 34 % (29-39 %) | 33 % (28-38 %) |
| splice-site class found | 33 / 35 | 31 / 35 | 31 / 35 | 41 / 43 | 38 / 43 | 37 / 43 |
| `unspliced` found: an equal deletion + from the reads, of all | 221 + 134 / 499 | 65 + 52 / 499 | 58 + 51 / 499 | 130 + 64 / 271 | 47 + 25 / 271 | 45 + 25 / 271 |
| novel junctions left `unlinked` | 0 | 0 | 43 | 0 | 0 | 21 |
| `REFERENCE_BIAS` isoforms (variant / deletion / reads / deletion and reads) | 206 (18 / 126 / 61 / 1) | 91 (18 / 37 / 36 / 0) | 84 (18 / 30 / 36 / 0) | 136 (28 / 80 / 26 / 2) | 77 (25 / 40 / 12 / 0) | 76 (25 / 39 / 12 / 0) |

- **What it calls is as often right.** 148 of 156 and 110 of 116 junctions are confirmed on the
  assembly (precision 0.95 and 0.95, against 0.97 and 0.96 with the assembly's own calls; the
  intervals overlap). The junctions outside `T` are the same kind as before:
  `same-noncanonical` in the person, or not assessable on the assembly, and
  chr7:1,089,401-1,089,432 in both individuals, which the reads explain here as well.
- **The splice-site class is nearly all there.** 31 of 35 and 38 of 43 are found
  (33 and 41 with the assembly's calls).
- **Most deletions are not.** Of the junctions that equal a deletion in the assembly's calls,
  69 of 222 and 51 of 130 are found (5 and 4 of them from the reads, where the call set writes
  the deletion with other coordinates), and the share falls with length:

| length of the junction | HG03516: found | no deletion in the call set | a deletion with other coordinates, overlap ≥ 80 % | other | HG02717: found | no deletion in the call set | other coordinates, overlap ≥ 80 % | other |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| under 50 bp | 56 / 89 | 30 | 0 | 3 | 44 / 65 | 18 | 0 | 3 |
| 50-99 bp | 11 / 45 | 29 | 3 | 2 | 6 / 24 | 12 | 5 | 1 |
| 100-299 bp | 1 / 38 | 30 | 6 | 1 | 1 / 24 | 20 | 2 | 1 |
| 300 bp or more | 1 / 50 | 18 | 28 | 3 | 0 / 17 | 4 | 10 | 3 |

  Under 50 bp the tool finds 6 to 7 in 10. Above that the call set mostly has no deletion there
  (107 and 54 junctions over all lengths). Where it has one, usually a `<DEL>` from an SV
  caller, its extent differs from the junction's (37 and 17 overlap it by 80 % or more). Such
  a deletion counts only when the junction reads fit the haplotype that carries it within 3
  edits, and a `<DEL>` whose length is off by more does not: at chr1:116,535,553-116,535,874
  the assembly's calls have a deletion of 321 bases and the short-read calls a `<DEL>` of 304,
  and none of the 72 junction reads of HG03516 fits it.
- **The reads explain fewer junctions than with the assembly's calls.** 53 and 26 junctions are
  `unspliced` in the tool's table (136 and 65 with the assembly's calls), and 52 and 25 of them
  are `unspliced` on the assembly. Of the `unspliced` junctions left unexplained, 272 of 382
  and 139 of 199 have no insertion or deletion of the call set inside the stretch the reads
  are compared over, so there is no haplotype to compare them with; at 89 and 50 a haplotype
  is compared and no read fits it. So overall sensitivity is 27 % and 34 % of `T`, against
  71 % and 73 %.
- **At 20 and 19 of the junctions confirmed with the assembly's calls a base at the motif is
  unknown.** The call set has a `<DEL>` at the junction that is not equal to it (a deletion that
  starts at the exon boundary and is longer than the 64 bp read on either side leaves no base
  to read on that haplotype), or it writes the region as a cluster of small records.
- **Without phase.** With every genotype unphased, 140 of 149 and 107 of 114 are confirmed.
  Where two or more records the file does not link lie under the junction reads and decide
  whether a haplotype fits them, the reads place them and the junction is `unphased`: the
  reads explain 52 and 27 junctions, against 53 and 26 with the phased file. The one of
  HG03516 that is missing has more than six such records under its reads. The extra one of
  HG02717 is chr4:184,309,377-184,309,461: the phased file puts three overlapping deletions
  on one haplotype, and all 79 reads fit a placement that separates them; on the assembly
  these reads splice at a nearby intron, so it counts against precision, as it does with the
  assembly's own calls. 43 and 21 novel junctions stay `unlinked` (two heterozygous records
  near the junction whose relation the file does not give, or more than six under its
  reads), which costs 18 and 10 of the assembly arm's junctions; 1 isoform is held for
  `haplotype_phase_unknown`. The read-haplotype check needs phased sites, so it reports
  `uninformative` throughout and the one contradicted junction is counted.
- **Verdicts.** 91 and 77 isoforms are `REFERENCE_BIAS` (84 and 76 unphased); SQANTI3's rules
  filter discards 86 and 73 of them.

So with the variant calls a WGS study has, the axis keeps its precision and its splice-site
class, and finds a quarter of the `unspliced` class (117 of 499 and 72 of 271), against seven
in ten with the assembly's calls. What limits it is the call set: most of these junctions have
no insertion or deletion in it at all. Two things would raise the share and are not done: a
tolerance for the extent of a `<DEL>` (it would have to be weighed against the exactness the
verdict rests on), and reading a haplotype's motif across a long deletion that is not the
intron. The two runs of `C_1kgp` took 7.6 min (HG03516) and 12.1 min (HG02717) in all, 0.6 GB.

### Isoform level, firewall, and what the rescue changes for a user

SQANTI3's rules filter in arm A calls `Artifact` 9,886 of HG03516's adjudicated novel models
and `Isoform` 9,253 (HG02717: 7,202 / 10,067). PanIsoGuard's `REFERENCE_BIAS` isoforms (18
and 28) are all among the `Artifact`s in both individuals: without the rescue a user
following the filter discards them. The rest (HG03516 / HG02717, 0.1.1 binary, ruleset 0.0.8):
`NOVEL_PROBABLE` 7,068 / 8,364, every one with ≥ 3 whole-chain long reads (0.0.7 chain
support; no short reads exist for these samples, so nothing is `CONFIRMED`): 5,775 / 7,007
are SQANTI3 `Isoform`s and 1,293 / 1,357 are SQANTI3 `Artifact`s whose only sign is
`RTS_stage` (`chain_support;rt_switch_sign`; held `UNCONFIRMED` before ruleset 0.0.5), which
is the real-data size of the RT-switch decision; `KNOWN_FRAGMENT` 3,925 / 1,854 (ISM carried
end to end with no intra-priming sign; 314 / 177 of them SQANTI3 `Artifact`s); `UNCONFIRMED`
11,134 / 5,725 (ISM with the intra-priming sign 6,612 / 2,273; chain-supported isoforms with
an intra-priming sign 2,892 / 1,978 or a non-canonical motif 630 / 748, both still held; the
mapping sign without short reads 738 / 601, `ARTIFACT` before 0.0.5); `UNRESOLVED` 15,414 /
8,969; `ARTIFACT` 0 / 0, because no short reads were given.

Firewall: 18 and 28 rescued under `wgs` provenance, 0 under `unknown`, all held `UNRESOLVED`
with `circularity_flag`.

### Cost (32 cores, 123 GB; `/usr/bin/time -v`)

| arm | step | HG03516 wall | peak RSS | HG02717 wall | peak RSS |
|---|---|---:|---:|---:|---:|
| A | minimap2 splice:hq (existing) | 66 min | 23 GB | 2 h 8 min | 23 GB |
| A | IsoQuant (existing) | 47 min | n/a | n/a | n/a |
| A | SQANTI3 + rules filter, all models | 5.8 min | 4.9 GB | 4.2 min | 4.9 GB |
| B1 | build diploid SNV reference + GTF | 2.1 min | n/a | 1.1 min | n/a |
| B1 | minimap2 splice:hq, 6.2 Gb diploid | 2 h 13 min | 37 GB | 4 h 31 min | 37 GB |
| B1 | IsoQuant | 8 h 55 min | 15 GB | 2 h 22 min | 15 GB |
| B1 | SQANTI3 | 5.7 min | 9.6 GB | 8.0 min | 9.6 GB |
| B2 | asm5 PAF × 2 haplotypes | 1 h 41 min | 27 GB | 32 min | 29 GB |
| B2 | liftoff × 2 | 1 h 37 min | 78 GB | 1 h 8 min | 78 GB |
| B2 | build diploid + GTF | 2.9 min | n/a | 1.1 min | n/a |
| B2 | minimap2 splice:hq | 4 h 21 min | 38 GB | 3 h 32 min | 38 GB |
| B2 | IsoQuant | 22 min (resumed after an OOM kill next to B1) | 5.9 GB | 1 h 37 min | 17 GB |
| B2 | SQANTI3 | 8.9 min | 9.5 GB | 3.7 min | 9.4 GB |
| C | `adjudicate` × 3 provenance runs, genome-wide with `--bam` | 10.9 min | 0.6 GB | 18.0 min | 0.6 GB |
| C-VCF | `adjudicate`, one run with `--bam` and the two haploid VCFs | 4.2 min | 0.6 GB | 6.4 min | 0.6 GB |

HG03516's B1 and B2 ran partly concurrently, so its walls are upper bounds; HG02717 ran
sequentially (B1 7.0 h, B2 6.9 h end to end). The personalized pipelines cost 7-12 h and
38-78 GB on top of arm A; the post-hoc rescue costs 3-6 minutes per run (the three provenance
runs above; 1.8-1.9 min each before the 0.0.7 whole-chain read pass) and under 1 GB, and recovers
31 of 32 and 37 of 39 SNV-class junctions at the rule level (12 of 32 and 21 of 39 as
isoform verdicts, because of the all-junctions rule).

B2's SQANTI3 step failed silently in the first HG03516 run (liftoff writes CDS lines without
frames, which SQANTI3's `gtfToGenePred` rejects); the scorer never reads B2's SQANTI3
output, so no number depended on it, but the cost row did. `run.sh` now feeds SQANTI3 the
gene/transcript/exon lines only, and both individuals' rows above are from that fixed step.

## A third individual: HG00621

The two individuals above are West African (ESN and GWD). HG00621 (CHS, Southern Han Chinese;
HPRC Release 2, two Kinnex cells, 15.60 M aligned reads) went through the same arms with the
scripts and the 0.1.1 binary as they are. Arm A reports 12,409 junctions used by novel models
(63,493 models, 20,088 novel), 1,681 of them non-canonical on GRCh38.

| label (B arm) | HG00621 B1 | HG00621 B2 |
|---|---:|---:|
| Same-canonical, canonical on GRCh38 (no reference bias) | 10,582 | 10,269 |
| Same-noncanonical, non-canonical on GRCh38 (not reference bias) | 1,550 | 1,439 |
| Same-canonical, non-canonical on GRCh38 (splice-dinucleotide SNV; the rescue's target) | 36 | 36 |
| shifted-known (reads use an annotated junction in the person) | 7 | 7 |
| Same-noncanonical, canonical on GRCh38 (motif *disrupted* in the person) | 3 | 3 |
| shifted-novel | 67 | 113 |
| unspliced | 16 | 185 |
| unassessable / no-reads | 132 / 16 | 341 / 16 |

With the SNV-consensus FASTAs (arm C):

| | HG00621 B1 | HG00621 B2 |
|---|---:|---:|
| `R_rule` (junctions meeting the rescue criterion) | 38 | 38 |
| `R_rule and T` | 35 | 33 |
| rule precision | 0.921 | 0.868 |
| rule sensitivity, SNV class | 35 / 36 = 0.972 | 33 / 36 = 0.917 |
| rule sensitivity, `T_core` | 0.814 | 0.767 |
| `R` (junctions in `REFERENCE_BIAS` isoforms) | 20 (22 isoforms) | 20 |
| `R and T` | 19 | 17 |
| verdict precision (95 % CI) | 0.950 (0.85-1.00) | 0.850 (0.70-1.00) |
| verdict sensitivity, SNV class (95 % CI) | 0.528 (0.36-0.67) | 0.472 (0.31-0.61) |

With variant calls as VCFs, against the assembly arm B2 (`T` = 36 + 7 + 185 = 228):

| | assembly calls | 1000 Genomes, phased | phase removed |
|---|---:|---:|---:|
| junctions the haplotypes explain: `created` / `deleted` / `unspliced` (from the reads) | 40 / 87 / 46 | 38 / 29 / 18 | 38 / 28 / 18 |
| `V_rule` (not contradicted by the reads) | 173 | 85 | 84 |
| `V_rule and T` | 167 | 79 | 78 |
| precision (95 % CI) | 0.965 (0.94-0.99) | 0.929 (0.87-0.98) | 0.929 (0.87-0.98) |
| sensitivity over `T` (95 % CI) | 73 % (68-79 %) | 35 % (29-41 %) | 34 % (29-41 %) |
| splice-site class found | 35 / 36 | 34 / 36 | 34 / 36 |
| `unspliced` found: an equal deletion + from the reads, of all | 84 + 46 / 185 | 27 + 17 / 185 | 26 + 17 / 185 |
| novel junctions left `unlinked` | 0 | 0 | 9 |
| `REFERENCE_BIAS` isoforms (variant / deletion / reads) | 114 (26 / 62 / 26) | 64 (25 / 24 / 15) | 64 (25 / 24 / 15) |
| of them discarded by SQANTI3's rules filter | 108 | 61 | 61 |

| length of the junction | found with the 1000 Genomes calls | no deletion in the call set | a deletion with other coordinates, overlap ≥ 80 % | other |
|---|---:|---:|---:|---:|
| under 50 bp | 25 / 41 | 14 | 0 | 2 |
| 50-99 bp | 5 / 21 | 13 | 1 | 2 |
| 100-299 bp | 0 / 16 | 13 | 2 | 1 |
| 300 bp or more | 0 / 8 | 3 | 5 | 0 |

- **The same picture.** 167 of 173 junctions explained from the assembly's calls are confirmed
  (0.97; 0.97 and 0.96 in the first two), 73 % of those the assembly accounts for (71 % and
  73 %). With the person's 1000 Genomes calls, 79 of 85 (0.93) and 35 % (27 % and 34 %). On
  chr22, 99.1 % of the call set's SNV alleles are in the assembly's calls.
- **The splice-site class.** 35 of 36 with the assembly's calls and 34 with the short-read
  calls; with the FASTAs 35 of 36 on B1 at the rule level. As isoform verdicts 19 of 36: 13
  sit in isoforms with another novel junction the haplotypes do not explain, 3 in categories
  that are not adjudicated, 1 is a criterion miss. `R minus T` is one junction
  (chr12:68,312,533-68,313,508, `same-noncanonical` in the person).
- **Deletions.** 87 novel junctions equal a deletion in the assembly's calls and 84 of them
  are `unspliced` on the assembly (of 185 in that class). With the short-read call set 30 of
  the 86 confirmed ones are found: 25 of 41 under 50 bp (3 of them from the reads), 5 of 45
  above.
- **Junctions the reads explain.** At 46 more junctions the reads fit a haplotype of the
  assembly's calls without a gap, and all 46 are `unspliced` on the assembly: 130 of 185 in
  that class are found. With the short-read calls 18, of which 17 are `unspliced` on the
  assembly and 1 cannot be assessed there.
- **The reads' haplotype.** No junction is contradicted. Where one haplotype explains the
  junction and at least 3 reads can be assigned, they come from that haplotype at 9 of 9
  `created`, 15 of 15 `deleted` and 5 of 5 `unspliced` junctions.
- **Without phase.** 78 of 84 confirmed; the reads place the records the file does not link
  and explain the same 18 junctions as with the phased file. 9 novel junctions stay
  `unlinked`, which costs 1 of the assembly arm's junctions.
- **Verdicts and firewall.** 114 isoforms are `REFERENCE_BIAS` with the assembly's calls (26 by
  `haplotype_variant`, 62 by `haplotype_deletion`, 26 by `haplotype_unspliced`); SQANTI3's
  rules filter discards 108. With the FASTAs 22, all of them discarded by that filter; 22
  rescued under `wgs` provenance, 0 under `unknown`.
- **Ancestry.** The splice-site class is as large as in the two West African individuals (36
  against 35 and 43). The deletion class is smaller (84 against 221 and 130), as is the number
  of novel junctions arm A reports (12,409 against 21,099 and 16,014).

| arm | step | HG00621 wall | peak RSS |
|---|---|---:|---:|
| A | minimap2 splice:hq (existing) | 3 h 58 min | 24 GB |
| A | IsoQuant | 2 h 16 min | 7.2 GB |
| A | SQANTI3 + rules filter, all models | 3.5 min | 4.9 GB |
| B1 | build, minimap2, IsoQuant, SQANTI3 | 0.7 min, 7 h 15 min, 2 h 25 min, 5.6 min | 37 GB |
| B2 | asm5 PAF, liftoff, build, minimap2, IsoQuant, SQANTI3 | 24 min, 55 min, 1.1 min, 5 h 25 min, 1 h 51 min, 5.6 min | 78 GB |
| C | `adjudicate` × 3 provenance runs | 16.7 min | 0.6 GB |
| C-VCF | `adjudicate`, the two haploid VCFs | 5.4 min | 0.6 GB |
| C-1kGP | `adjudicate` × 2 (phased, phase removed) | 10.3 min | 0.6 GB |

B2 and B1 ran one after the other: 8.7 h and 9.8 h end to end. The June IsoQuant run of arm A
had stopped before it wrote its models, so arm A's IsoQuant was run again; the 1000 Genomes
genotypes took another 33 min to fetch (5,574 regions, 293 Mb, 401,030 records).

## Three checks on the standard

All three individuals, against the assembly (B2); `score.py` writes them into the envelope.

| | HG03516 | HG02717 | HG00621 | all |
|---|---:|---:|---:|---:|
| confirmed junctions, the assembly's calls | 389 | 235 | 167 | 791 |
| confirmed junctions, 1000 Genomes calls | 148 | 110 | 79 | 337 |
| confirmed from both call sets | 145 | 110 | 79 | 334 |
| confirmed from the 1000 Genomes calls only | 3 | 0 | 0 | 3 |
| called from the assembly's calls, not confirmed | 12 | 9 | 6 | 27 |
| of them, explained from the 1000 Genomes calls too | 6 | 5 | 4 | 15 |
| `unspliced` junctions | 499 | 271 | 185 | 955 |
| of them, the reads cross with no gap on the assembly | 499 | 271 | 185 | 955 |
| equal to a deletion in the assembly's calls (explained) | 221 | 130 | 84 | 435 |
| the junction reads fit a haplotype of the assembly's calls (explained) | 134 | 64 | 46 | 244 |
| not explained: a called deletion with other coordinates overlaps 80 % or more | 11 | 3 | 5 | 19 |
| not explained: no called deletion of that extent | 133 | 74 | 50 | 257 |

- **Two sources of DNA on the same junctions.** The 1000 Genomes calls do not come from the
  assembly. 334 of the 337 junctions they confirm are confirmed from the assembly's calls as
  well (`of_the_assembly_arm_confirmed`): 103 splice-site junctions, 150 that equal a deletion
  in the assembly's calls and 81 that the reads explain with them. For those 334 an error of
  the assembly would have to be repeated by short-read calls of the same person.
- **The 27 calls the assembly does not confirm** (`of_the_assembly_arm_unconfirmed`). 15 are
  explained from the 1000 Genomes calls too, so the variant is not an artifact of the
  assembly: 9 are heterozygous splice-site variants whose junction reads sit at a still
  non-canonical intron on the assembly, that is, reads of the other haplotype, at junctions
  with no read that a heterozygous site assigns; 4 are deletions whose reads cannot be
  assessed on the assembly; 2 are chr7:1,089,401-1,089,432 in the two individuals where the
  reads fit a haplotype and splice at another junction on the assembly. In the other 12 only
  the assembly's calls hold the variant: at 8 the reads splice at another intron nearby (one
  in the IGK locus, two in the FCGR locus, and chr1:24,799,645-24,800,043 in HG03516, where 2
  reads fit a haplotype), at 3 a deletion on one haplotype equals an intron that the reads
  splice at on the other, and 1 is not assessable. A second assembly or the DNA reads would be
  needed to say more about those 12; neither was examined.
- **The deletions not found.** Every `unspliced` junction is a place where the assembly lacks
  the bases (`unspliced_junctions`: no read with a deletion operation of the intron's length),
  so none is an intron that the aligner wrote as a deletion. The tool explains a junction when
  a called deletion equals it, wherever the reference lets that deletion be written (435 of
  955), or when the junction reads fit a haplotype of the calls that has an insertion or
  deletion next to it (244 more). Of the 276 left, the calls hold a deletion with other
  coordinates that overlaps the junction by 80 % or more at 19 and no deletion of that extent
  at 257 (`unspliced_junctions_by_length`). In the tool's junction tables, 74 of the 276 have
  no insertion or deletion of the calls inside the stretch the reads are compared over, at 31
  fewer than 2 reads can be compared, at 156 no compared read fits a haplotype and at 15 some
  fit but under 80 %. One the reads now explain: at chr11:43,855,769-43,855,894 in HG03516
  the reads carry a 443-base insertion next to the 126-base gap on GRCh38 and are continuous
  on the assembly, so the person has other sequence there and no single deletion equals the
  gap; 144 of 167 compared reads fit the haplotype. The share explained falls with length,
  from 86 % under 50 bp to 55 % at 300 bp or more in HG03516.

## The standard checked on sequence, and the isoforms behind the junctions

Two more checks, after `run.sh` and both VCF runs, one individual at a time; each writes its
counts per individual and summed into the envelope (`metrics.sequence_check`,
`metrics.isoform_check`, with the fixed criteria in `criteria` and in the script's docstring).

```bash
sequence_check.py --work $WORK1 --data $DATA1 --genome GRCh38.primary_assembly.genome.fa \
    --label HG03516 --emit-metrics ../results/refbias_3way/metrics.json
isoform_check.py --work $WORK1 --data $DATA1 --annotation gencode.v49.annotation.gtf \
    --label HG03516 --emit-metrics ../results/refbias_3way/metrics.json
# the same for HG02717 ($WORK2, $DATA2) and HG00621 ($WORK3, $DATA3)
```

**Sequence** (`sequence_check.py`). The `unspliced` label rests on the reads' alignment to the
assembly. Without it: the junction reads' own bases across the GRCh38 gap, 75 on each side
when a read has them and 25 otherwise (primary), the most frequent such sequence among the
reads, searched exactly in each haplotype near the junction's projection through the
assembly-to-GRCh38 PAF and in GRCh38 within 5 kb. Controls: 300 junctions per individual that
splice in the person too (same-canonical, canonical on GRCh38), drawn with seed 1. A junction
is assessable when a read has 25 bases on both sides.

| | HG03516 | HG02717 | HG00621 | all |
|---|---:|---:|---:|---:|
| `unspliced` junctions | 499 | 271 | 185 | 955 |
| assessable | 494 | 270 | 183 | 947 |
| primary: the read sequence is in a haplotype | 428 | 228 | 164 | 820 |
| of them, not in GRCh38 within 5 kb | 361 | 196 | 139 | 696 |
| of them, in both haplotypes | 191 | 93 | 90 | 374 |
| either length (150 or 50 bases): in a haplotype | 463 | 247 | 176 | 886 |
| controls assessable | 298 | 298 | 299 | 895 |
| primary: in a haplotype | 0 | 0 | 0 | 0 |
| either length: in a haplotype | 6 | 1 | 0 | 7 |

The person's genome holds the reads' sequence without the gap at 820 of 947 junctions and at
none of 895 that splice. The 50-base sequence alone also matches 7 controls, which is why it
is the primary criterion only where no read has 75 bases on both sides. The check shows local continuity; it does not place the
sequence uniquely or give the deletion's breakpoints.

**Isoforms** (`isoform_check.py`). The models of arm A that are `REFERENCE_BIAS` in either run,
the other NIC/NNC models with a junction in T (`withT`), and 600 of the rest per individual
(seed 1). For each, the reads that carry its whole GRCh38 chain (up to 20) are found again in
their alignment to the assembly, and their intron chain there is compared with GENCODE lifted
to the assembly: annotation-compatible (a consecutive part of a lifted transcript's chain, each
intron boundary within 5 bp, ends not compared), intronless, or annotation-incompatible; the
most frequent of the three, with at least 3 reads. A `REFERENCE_BIAS` model's GRCh38 chain with
the junctions its run explains removed is also compared with GENCODE directly.

| | HG03516 | HG02717 | HG00621 | all |
|---|---:|---:|---:|---:|
| novel junctions of arm A | 21,099 | 16,014 | 12,409 | 49,522 |
| of them in T | 546 | 324 | 228 | 1,098 |
| NIC/NNC models of arm A | 19,139 | 17,269 | 14,816 | 51,224 |
| **assembly calls**: `REFERENCE_BIAS` | 206 | 136 | 114 | 456 |
| every novel junction in T | 204 | 132 | 110 | 446 |
| deletion or read fit | 188 | 108 | 88 | 384 |
| assessable | 139 | 79 | 66 | 284 |
| annotation-compatible / intronless / incompatible | 79 / 42 / 18 | 46 / 22 / 11 | 47 / 12 / 7 | 172 / 76 / 36 |
| explained gaps removed on GRCh38, same category | 135 | 68 | 65 | 268 |
| discarded by SQANTI3's rules filter | 181 | 101 | 82 | 364 |
| failing `RTS_stage` / canonical junctions / intra-priming | 135 / 93 / 68 | 79 / 48 / 34 | 65 / 48 / 28 | 279 / 189 / 130 |
| a splice site created by the variant | 18 | 28 | 26 | 72 |
| assessable | 10 | 22 | 15 | 47 |
| annotation-incompatible | 10 | 22 | 12 | 44 |
| discarded by SQANTI3's rules filter | 18 | 28 | 26 | 72 |
| failing `RTS_stage` / canonical junctions / intra-priming | 2 / 18 / 10 | 3 / 28 / 8 | 4 / 26 / 6 | 9 / 72 / 24 |
| **1000 Genomes calls**: `REFERENCE_BIAS` | 91 | 77 | 64 | 232 |
| every novel junction in T | 87 | 73 | 60 | 220 |
| deletion or read fit, assessable | 56 | 39 | 29 | 124 |
| annotation-compatible / intronless / incompatible | 30 / 14 / 12 | 21 / 10 / 8 | 20 / 5 / 4 | 71 / 29 / 24 |
| explained gaps removed on GRCh38, same category | 51 | 33 | 29 | 113 |
| **controls** with a novel junction, assessable | 163 | 230 | 207 | 600 |
| annotation-compatible | 1 | 1 | 0 | 2 |
| **models compatible or intronless on the assembly** | 143 | 84 | 76 | 303 |
| assembly calls: `REFERENCE_BIAS` / held / `NOVEL_PROBABLE` | 121 / 17 / 5 | 68 / 12 / 4 | 62 / 11 / 3 | 251 / 40 / 12 |
| 1000 Genomes calls: `REFERENCE_BIAS` / held / `NOVEL_PROBABLE` | 44 / 72 / 27 | 31 / 35 / 18 | 28 / 31 / 17 | 103 / 138 / 62 |
| SQANTI3's rules filter: `Artifact` / `Isoform` | 137 / 6 | 78 / 6 | 71 / 5 | 286 / 17 |

- **How much of the output.** The assembly accounts for 1,098 of the 49,522 novel junctions,
  2.2 % (2.6, 2.0 and 1.8 % in the three individuals). The `REFERENCE_BIAS` models are 456 of
  the 51,224 NIC/NNC models with the assembly's calls, 0.9 % (1.1, 0.8 and 0.8 %), and 232
  with the 1000 Genomes calls, 0.5 %.
- **What a rescued isoform is.** Where a deletion or the reads' fit explains the junction, the
  reads on the person's genome are mostly annotation-compatible or intronless (248 of 284):
  the apparent splice is the genome difference. Where the variant creates a splice site, 44 of
  47 keep a spliced structure that GENCODE does not have: splicing new in the person, made
  possible by the variant. `REFERENCE_BIAS` means that the GRCh38-novel junctions are
  explained by the person's genome, not that the isoform is a known transcript.
- **GRCh38 alone.** Removing the explained gaps gives the same category as the assembly for 268
  of 284; that is agreement on the category, not on the transcript.
- **Why SQANTI3 discards them.** Its rules filter discards 364 of the 384 models explained by a
  deletion or the reads' fit and all 72 with a created splice site. Of the 364, 279 fail the
  RT-switching rule (`RTS_stage`, SQANTI3's sign of a direct repeat at the junction), 88 of
  them that rule alone; 189 fail the canonical-junction rule and 130 the intra-priming rule
  (`perc_A_downstream_TTS`), and a model can fail several. The 72 with a created site all fail
  the canonical-junction rule, 9 of them `RTS_stage` too. With the 1000 Genomes calls the
  filter discards 152 of 164, 110 of them failing `RTS_stage`, and 68 of 68. Its
  `NA value in min_cov`, on all 436 because the run has no short reads, is a rule it could
  not test and is not counted (envelope: `isoform_check.<run>.<kind>.sqanti3_rules`).
- **Controls.** Of the 1,163 assessable controls, 563 have no novel junction (annotated
  junctions in a new combination, or a retained intron), and 65 of them are compatible; of the
  600 with a novel junction, 2 are.
- **The 303.** Held = `UNCONFIRMED` + `UNRESOLVED`. With the 1000 Genomes calls 62 stay
  `NOVEL_PROBABLE`: 50 of them are `REFERENCE_BIAS` with the assembly's calls (44 with a called
  deletion, 6 by the reads' fit alone), which the 1000 Genomes calls do not explain; the other 12 are
  `withT` models that neither call set explains, `NOVEL_PROBABLE` in both runs with an RT-switch
  sign.

## Two junctions followed through: HSD17B7 and TACC3

The tables above count junctions. `case.py` follows one of them through every individual, to
show what a verdict rests on (envelope block `cases`). Two were followed, one of each kind:
a splice site that a variant creates, and a gap where the person lacks the bases.

**A created splice site.** The junction is
chr1:162,806,951-162,812,297 on the plus strand, in HSD17B7.

At chr1:162,806,951 GRCh38 has A and rs74116796 has G: the first two bases of the intron read
AT on the reference and GT with the variant. In the 1000 Genomes panel the G allele is at 19 %
in the African samples, 6.7 % in all 3,202 and absent from the East Asian ones. HG03516 is
heterozygous (`1|0`); HG02717 and HG00621 are `0|0`.

The junction ends at the acceptor of the gene's last intron (chr1:162,805,493-162,812,297,
annotated in 7 transcripts) and starts 1,458 bases after that intron does: the isoform has
the exons of the MANE transcript with the eighth that much longer.

| | HG03516 (A/G) | HG02717 (A/A) | HG00621 (A/A) |
|---|---:|---:|---:|
| reads with an intron that ends at that acceptor | 396 | 535 | 1,104 |
| of them on the annotated intron | 320 | 533 | 1,101 |
| of them on the junction | 70 (17.7 %) | 0 | 0 |
| junction reads assigned to a haplotype: with G / with A | 66 / 0 | | |
| junction reads at a GT-AG intron on the person's assembly | 70 of 70 | | |

On GRCh38 the junction is AT-AG, and SQANTI3's rules filter discards the isoform
(`all_canonical: non_canonical`; without short reads its coverage rule cannot pass either).
PanIsoGuard reads the variant from the person's 1000 Genomes calls, which do not come from
the assembly, and from the assembly's own calls: canonical on one haplotype, `read_phase`
`consistent`, isoform `REFERENCE_BIAS` (`haplotype_variant`) with either. The reads say the
same thing three ways. The junction is used in the carrier only, from the haplotype with the
G only, and on that haplotype it is an ordinary GT-AG intron. The 9 reads with the isoform's
whole chain have, on the assembly, a chain that no lifted GENCODE transcript has
(`isoform_check.py`): the isoform is novel in the person too.

One individual carries the allele here, and the effect of the longer exon on the protein was
not examined.

```bash
# the panel's record at the variant; fetch_1kgp.sh leaves the names of its columns as columns.txt
tabix "$KGP_URL/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" chr1:162806951-162806951 > site.vcf
case.py --name HSD17B7 --junction chr1:162806951-162812297 --rsid rs74116796 \
    --individual HG03516=$WORK1,$DATA1 --individual HG02717=$WORK2,$DATA2 --individual HG00621=$WORK3,$DATA3 \
    --panel-record site.vcf --panel-columns columns.txt --annotation gencode.v49.annotation.gtf \
    --emit-metrics ../results/refbias_3way/metrics.json
```

**A deletion.** The junction is chr4:1,728,043-1,728,078 on the plus strand, 36 bases inside
an exon of TACC3: 25 annotated transcripts have an exon over them, 22 with the bases in the
CDS. `case.py` takes a junction of this kind when the panel's record is a deletion over it.

GRCh38 has a 36-base unit twice in a row there (chr4:1,728,038-1,728,073 and
1,728,074-1,728,109, one base apart). The panel's record at chr4:1,728,037 removes the first
copy (rs745892211), and the junction's gap leaves the same sequence. In the 1000 Genomes
panel the deletion is at 3.8 % in all 3,202 samples, 7.2 % in the South Asian and 1.2 % in the
East Asian ones. HG00621 is heterozygous (`1|0`); HG03516 and HG02717 are `0|0`.

| | HG00621 (del/ref) | HG03516 (ref/ref) | HG02717 (ref/ref) |
|---|---:|---:|---:|
| reads over the 36 bases and 10 on either side | 931 | 489 | 1,004 |
| of them with that gap | 458 (49.2 %) | 0 | 0 |
| of them with no gap there | 458 | 450 | 999 |
| of them with another gap of 5 bases or more | 15 | 39 | 5 |
| junction reads assigned to a haplotype: with the deletion / without | 200 / 0 | | |
| junction reads with no gap on the person's assembly | 458 of 458 | | |
| reads with the isoform's whole chain: an annotated chain on the assembly | 20 of 20 | | |

Most reads with another gap have the annotated intron that skips the exon
(chr4:1,723,871-1,730,886; 4, 34 and 3 reads in the three columns). In HG00621 10 of the
other 11 have a gap of 35 to 54 bases that overlaps the junction's.

On GRCh38 the gap is CG-AG, and SQANTI3's rules filter discards the isoform
(`all_canonical: non_canonical`), as in HSD17B7. PanIsoGuard finds the deletion in the
person's 1000 Genomes calls and in the assembly's: `deleted` on one haplotype, `read_phase`
`consistent`, isoform `REFERENCE_BIAS` (`haplotype_deletion`) with either. On the assembly
the 458 reads cross with no gap, and the most frequent 150 bases they have across it (455
reads have 75 on each side) are in haplotype 1 and nowhere within 5 kb in GRCh38
(`sequence_check.py`). With the gap closed the isoform's chain is an annotated one.

The two junctions look alike on GRCh38, a non-canonical novel junction in a model that
SQANTI3 discards, and differ in the person. In HSD17B7 the reads splice, at a site the
reference lacks, and the isoform is novel. In TACC3 they do not splice, and the isoform is a
known transcript of a shorter allele. One individual carries each allele.

```bash
tabix "$KGP_URL/1kGP_high_coverage_Illumina.chr4.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" chr4:1728037-1728037 > deletion.vcf
case.py --name TACC3 --junction chr4:1728043-1728078 --rsid rs745892211 \
    --individual HG03516=$WORK1,$DATA1 --individual HG02717=$WORK2,$DATA2 --individual HG00621=$WORK3,$DATA3 \
    --panel-record deletion.vcf --panel-columns columns.txt --annotation gencode.v49.annotation.gtf \
    --emit-metrics ../results/refbias_3way/metrics.json
```

## Deliverables

`run.sh` (all arms; `SAMPLE=`, `WORK=` and tool paths as env vars), `classify_junctions.py`
(read-level classes; `--same-coordinates` for B1, `--paf` liftover for B2), `score.py`
(metrics, bootstrap, cost table; `--vcf-arm armC_vcf/wgs` scores the VCF arm from the tool's
junction table and `--call-set NAME=PREFIX[,VCF]` a run with another call set;
`--label <ID> --emit-metrics` adds the individual to the tracked envelope checked by
`benchmark/results/collect.py --check`), `fetch_1kgp.sh` and `novel_isoform_regions.py` (the
1000 Genomes genotypes of the regions that hold a novel junction), `case.py` (one junction
through every individual, for a splice-site variant or a deletion), `sequence_check.py` and
`isoform_check.py` (the standard on sequence, and the whole chains on the assembly).
`classify_junctions.py` also counts, per junction, the unspliced reads that have a deletion
operation of the intron's length (`n_unspliced_deletion_op`).
