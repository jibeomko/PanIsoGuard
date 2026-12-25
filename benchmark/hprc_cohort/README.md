# HPRC Release 2 Multi-Ancestry Reference-Bias Cohort (`N = 50`)

Scales [`refbias_3way`](../refbias_3way) and [`refbias_cohort`](../refbias_cohort) from three
individuals to a balanced **50-individual, 5-superpopulation, 25-subpopulation HPRC Release 2
cohort** (`10 AFR + 10 AMR + 10 EAS + 10 EUR + 10 SAS`, `5` female and `5` male in every
superpopulation), combining same-individual PacBio Kinnex Iso-Seq, HPRC Release 2 phased diploid
assemblies, 1000 Genomes 30x short-read WGS genotypes, out-of-sample HPRC v1.1 population
deletions (`N = 47`), and matched MAGE Illumina short-read RNA-seq (`N = 22`).

**Status, 2026-12-25:** the pipeline has been run on four people (HG03516, HG02717, HG00621 and the pilot
HG00146). They gave the hypotheses and are exploratory. The other 46 have not been run. `plan_tests.py` holds
the three primary tests, written before any of the 46 was looked at.

## Cohort Design (`cohort_50.tsv`, built by `select_cohort.py`)

Every sample in [`cohort_50.tsv`](cohort_50.tsv) is selected deterministically from the public
HPRC Release 2, 1000 Genomes (`3,202`-sample high-coverage panel), and MAGE (`PRJNA851328`)
manifests under seven pre-specified criteria:

1. **Same-individual RNA + diploid assembly + 30x short-read WGS**: HPRC Release 2 LCL Kinnex
   `flnc.bam` (`check-flnc reads == True`, `>= 10,000,000` FLNC reads), both HPRC Release 2
   phased haplotypes (`haplotype 1` and `2`), and 1000 Genomes high-coverage phased calls.
2. **QC exclusions**: excludes all entries flagged in HPRC Release 2 `noteworthy_samples.md`
   (omitted, assembly anomalies, EBV integrations) and the two samples in the MAGE 2026-03
   sample-swap notice (`HG00237`, `NA11919`).
3. **Unrelatedness**: 50 distinct 1000 Genomes `FamilyID`s with no parent-child links.
4. **Full population & sex balance**: 10 individuals per continental superpopulation (`AFR`,
   `AMR`, `EAS`, `EUR`, `SAS`), **5 female and 5 male in each** (`25 F / 25 M`), covering **all
   25 1000 Genomes subpopulations** present in HPRC Release 2.
5. **Two-tier ground-truth calibration (`N = 6` Tier-1 `Arm B2` + `N = 44` Tier-2 scan)**:
   retains the 3 completed `Arm B2` individuals (`HG03516` AFR/ESN, `HG02717` AFR/GWD, `HG00621`
   EAS/CHS) and adds 3 new `Arm B2` diploid-assembly ground-truth runs (`NA19682` AMR/MXL,
   `HG00146` EUR/GBR, `NA20850` SAS/GIH) so all 5 continental groups, and both trio-phased and
   Hi-C-phased assemblies, are directly calibrated against personal-assembly splicing.
6. **Out-of-sample pangenome arm (`N = 47`)**: all 47 newly selected individuals
   are absent from the 44-individual HPRC v1.1 Minigraph-Cactus graph, allowing
   `1000G short-read VCF + HPRC v1.1 population deletions` (`c_1kgp_pangenome`) to be tested on
   people the graph does not hold. Their populations are in the graph.
7. **Matched short-read RNA-seq subset (`N = 22`)** & **10 M-read depth-matched arm (`N = 50`)**:
   22 individuals across all 5 continents include matched MAGE Illumina RNA-seq (`PRJNA851328`)
   aligned with STAR 2-pass (`c_mage_nohap` vs `c_mage_asm_vcf` / `c_mage_1kgp`), and all 50
   individuals run a subsampling arm (`sub10m`) with a target of 10,000,000 FLNC reads, so that a
   difference between groups does not come from sequencing depth. The achieved depth is recorded.

What the design does not balance, to be reported next to any difference between groups:

| | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| assemblies phased with Hi-C (the others with parents) | 7 / 10 | 2 / 10 | 6 / 10 | 10 / 10 | 4 / 10 |
| people with MAGE short reads (all Hi-C) | 7 | 1 | 6 | 5 | 3 |

- `per_sample_summary.tsv` has the phasing method and the library quality of each person (FSM share,
  share of unspliced reads, introns per read), `superpop_summary.tsv` the Hi-C count per group.

## Quick Start & Commands

```bash
source benchmark/env.local.sh

# 1) Regenerate cohort_50.tsv from public manifests (add --verify-s3 to check all 152 S3 objects)
python3 benchmark/hprc_cohort/select_cohort.py --verify-s3

# 2) Inspect live completion status across all 50 individuals (recognizes HG03516, HG02717, HG00621)
bash benchmark/hprc_cohort/run_cohort.sh status

# 3) Run a single individual end to end (or a single stage: preflight, dl, geno, rna, sub10m, mage, adjudicate, realign, checks, b2)
SAMPLE=HG00146 bash benchmark/hprc_cohort/run_sample.sh all

# 4) Run the full 50-sample batch with shared 1000G prefetch and the two-step disk cleanup
CLEAN_HEAVY=1 bash benchmark/hprc_cohort/run_cohort.sh all

# 5) Aggregate completed samples at any point into summary TSVs + atlas_junctions.tsv
bash benchmark/hprc_cohort/run_cohort.sh score

# 6) The same, checked against the tracked numbers of the three finished individuals
CHECK=benchmark/results/refbias_3way/metrics.json bash benchmark/hprc_cohort/run_cohort.sh score

# 7) The tests fixed before the batch, on the 46 people that did not give the hypotheses (needs SciPy)
python3 benchmark/hprc_cohort/plan_tests.py --summary $BENCH/pig_hprc_cohort_summary/per_sample_summary.tsv --out plan_tests.json
```

## Outputs and conventions

- `b2_calibration.tsv`: precision (confirmed / called) and recall (found / truth) of each call set
  against the personal assembly, by mechanism (`created`, `deleted`, `unspliced`), per Tier-1
  individual and pooled. The definitions are those of
  [`refbias_3way/score.py`](../refbias_3way/score.py); a junction the assembly alignment cannot
  assess counts as not confirmed.
- `atlas_junctions.tsv`: `n_individuals` counts the people whose RNA showed the junction. It is not an
  allele count: a carrier who does not express the gene is missing.
- `atlas_junctions.tsv` is 0-based half-open; the tool's `junctions.tsv` is 1-based inclusive.
- A junction whose reads come from the haplotype that does not explain it (`read_phase` =
  `contradicted`) is not counted as explained; `phase_contradicted` reports how many there are.
- `cohort_runs/stage_costs.tsv` (per sample): wall time, CPU time, peak RSS and disk use per stage.
- The batch goes on when one person's stage fails, names the failures at the end and exits with 1. Run the
  same command again: finished stages are skipped.
- MAGE reads come from the SRA copy on AWS (`s3://sra-pub-run-odp`); their number must equal `mage_reads`.

## The same short reads on the person's own genome

Stage `realign` ([`personal_star.py`](personal_star.py)) asks whether a reference-bias junction lacks
short-read support *because of* GRCh38. The MAGE reads of one person are aligned three times with the
same STAR, options and annotation: to GRCh38, and to each haplotype, which is GRCh38 with every call of
that haplotype's assembly VCF applied and GENCODE carried over through the chain file.

- Expected if the reference is the cause: `created` junctions gain support, on the haplotype that has
  the splice site and not on the other; `deleted` and `unspliced` ones lose the support they had.
- Controls that should not move: novel junctions no variant explains (canonical, non-canonical) and
  annotated ones. A few gain support where a nearby variant had kept the reads from aligning uniquely.
- Support is counted twice. `sj`: at least 3 unique reads in `SJ.out.tab`, what the tool reads. `raw`:
  at least 3 unique fragments whatever the motif, adding placements that spell the same sequence.
  STAR asks more of a non-canonical junction, so a `created` junction can be in the GRCh38 alignments
  and missing from `SJ.out.tab`; the two counts tell that case from reads that align elsewhere.
- The haplotypes see the same reads, so their counts are never added. "Own genome" is one haplotype named
  from the variants before looking at the reads, so that GRCh38 and the person's genome get one chance
  each: the one with the splice site for `created`, the first one for the controls, the one without the
  intron for `deleted` and `unspliced`. `sj_either` and `raw_either` give the larger of the two.
  The verdict run `c_mage_own` takes the better supported haplotype.
- On a haplotype that lacks the intron, a `deleted` junction has no place left, so its support there is
  zero by construction. The evidence is where its fragments go: `no_gap` means they cross the place
  without a gap.
- The verdict run `c_mage_own` differs from `c_mage_nohap` only in support and motif at the junctions of
  the long-read run; the other rows of `SJ.out.tab` are the same in both.
- `grch38_step` says where GRCh38 loses a `created` junction that has 3 fragments on the own genome:
  the fragments are not aligned there, are aligned but not in STAR's list, are listed at another placement of
  the same sequence, or are listed at the place itself.
- A person with Arm B2 is scored again when Arm B2 is done, so that the junctions it confirms are given apart.
- The haplotypes come from the calls that define the junction groups. What is independent is the
  short-read RNA, not the genome.

`cohort_runs/realign/metrics.json` has the counts, where the fragments go on the other genome, and the
tool's verdicts with either SJ table; `junction_support.tsv` has one row per novel junction;
`realign_recovery.tsv` pools the samples. `personal_star.py selftest` checks the coordinate code.

## Annotated introns that are deletion alleles

[`annotation_introns.tsv`](annotation_introns.tsv) has 167 introns of GENCODE v49 (40), RefSeq (82), CHESS 3.1.3
(62) and PODER (19) that spell the same RNA as a deletion carried by a haplotype of the HPRC v1.1 graph. The
same introns moved by 1-20 kb match less than once per annotation. Neighbouring copies of a repeat give the same
sequence whichever is removed; the column `event` counts them once (161 events, 39 for GENCODE).
[`annotation_introns.py`](annotation_introns.py) builds the list (`deletions`, `match`, `merge`) and counts, per
person, the haplotypes with the deletion and the long reads with that gap, without a gap, or with another one
(`count`, stage `checks`, `cohort_runs/annotation_introns.tsv`). RefSeq holds other alleles on purpose, so a match
there is not an error.

## Without the person's DNA: the same reads on other people's haplotypes

[`other_haplotypes.sh`](other_haplotypes.sh) aligns the long reads of the novel junctions (at most 20 per junction) to
the eight haplotypes of the four exploratory people. A junction whose reads cross the place without a gap there, or
splice at an annotated intron or at a canonical site instead, and align at least as well as on GRCh38, is called
reference bias. The rule is in the header of [`other_haplotypes.py`](other_haplotypes.py). It was fixed on HG00146
and applied unchanged to the other three. In the cohort it is a secondary analysis with no pass mark.

| person (six haplotypes of the other three) | found / truth of Arm B2 | wrong | precision |
|---|---|---|---|
| HG00146 (the rule was fixed here) | 239 / 303 | 9 | 0.964 |
| HG00621 | 194 / 228 | 8 | 0.960 |
| HG02717 | 226 / 324 | 8 | 0.966 |
| HG03516 | 393 / 546 | 15 | 0.963 |

```bash
python3 benchmark/hprc_cohort/other_haplotypes.py keep --bam $BENCH/pig_<id>/rna.aln.bam \
  --junctions $BENCH/pig_<id>/refbias_3way/armA/sq/iq_junctions.txt --out $BENCH/pig_candidate_reads/<ID>   # before clean_final
for s in pick others own; do bash benchmark/hprc_cohort/other_haplotypes.sh $s <ID>...; done
bash benchmark/hprc_cohort/other_haplotypes.sh score
```

- `score` compares with two standards: Arm B2 where it exists, and the same rule on the person's own two
  haplotypes. The second shares the aligner, the classes and the rule with the method, so it is not independent.
- `score.pooled.tsv` counts a junction once however many people have it (its weight is shared by them), with a 95 %
  jackknife interval over people. `others_without_<ID>` leaves one of the four people out (six haplotypes), and
  `score.haplotypes.tsv` gives the mean over every choice of 1, 2, ... haplotypes (on the four people 41 % of the
  truth with one, 56 % with two, 69 % with four, 75 % with six; precision 0.982, 0.977, 0.970, 0.963).
- The four people's haplotypes carry GENCODE by Liftoff. The own haplotypes of the others do not: there an intron is
  known when its coordinates lifted to GRCh38 are annotated (`classify_junctions.py --gtf-grch38`).
  On the four people this comparison changes the label of 10 of 65,037 junctions in Arm B2, and the own haplotypes find
  1,362 instead of 1,365 of the 1,401 junctions of its truth, with 27 instead of 20 wrong calls. All seven
  added ones are at two duplicated loci where the Liftoff annotation lacks the GENCODE intron.

## Is the RNA from the right person?

Stage `checks` also writes `cohort_runs/identity.tsv` ([`identity.py`](identity.py)): at SNVs that both haplotypes
of the assembly carry on `chr19:1-8000000`, the mean share of reads with the assembly's base. The right person
gives 0.97-0.99, another person 0.55-0.57. Below 0.90 `plan_tests.py` leaves the library out.

## Disk

`CLEAN_HEAVY=1` removes a sample's files in two steps, each only when the outputs that depend on
them exist: the reads, the 10 M alignment and IsoQuant's scratch after `phase1_core`, and the
GRCh38 alignment after `phase2_post`, once stage `checks` has read it. A new Tier-1 sample keeps its reads and assemblies until
Arm B2 is done, then both alignments and the diploid genome. MAGE FASTQs go once `realign` has
read them. The three finished individuals lose only their 10 M alignment.
A stage starts only when `MIN_FREE_GB` (default 300) of disk and its own memory need are free.
