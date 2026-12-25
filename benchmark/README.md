# Benchmarks

Each folder here is one protocol: the scripts that produced a result and a README that reads
it. The numbers are tracked in `results/<protocol>/metrics.json`, one envelope per protocol
with its data provenance and command ([results/README.md](results/README.md)). This page lists
what each protocol needs to be run again.

## Running a protocol again

1. Build the binary ([docs/installation.md](../docs/installation.md)). Every script uses
   `build/panisoguard` unless `PIG` names another one.
2. Create the conda environments the protocol uses, from the files in [envs/](envs):
   `conda env create -f benchmark/envs/<name>.yml`.
3. Put the protocol's inputs in the environment and run its script. A script stops at once and
   names the first variable that is missing. Inputs are variables, not edits to the script.
4. Scoring scripts write the envelope with `--emit-metrics`, so `git diff benchmark/results`
   shows what moved.

```bash
export BENCH=/data/panisoguard_bench      # where the work folders live
WORK=$BENCH/pig_sqantisim/work OUT=/tmp/bam_axis bash benchmark/bam_axis/run.sh
git diff --stat benchmark/results/bam_axis
```

The two protocols without external data, `controlled_truth` and `synthetic_axes`, are run by
CI on every commit: `python3 benchmark/results/collect.py --pig build/panisoguard --check`.

## Variables shared by the scripts

| variable | what it is | default |
|---|---|---|
| `PIG` | the `panisoguard` binary | `build/panisoguard` |
| `CONDA` | the folder that holds the conda environments | `$HOME/miniconda3/envs` |
| `BENCH` | the folder that holds the work folders of the larger runs (`pig_sqantisim`, `pig_lrgasp`, `pig_hg03516`, ...) | none |
| `GRCH38`, `REFGTF` | `GRCh38.primary_assembly.genome.fa` (with its `.fai`) and `gencode.v49.annotation.gtf` | none |
| `STAR_IDX` | a STAR index of those two, built by the STAR that reads it (2.7.4a in `star274`; the tracked `lrgasp_wtc11` run used STAR 2.7.11b, set with `STAR=`) | none |
| `SQSIM` | a checkout of SQANTI-SIM | `$HOME/SQANTI-SIM` |

A script takes a tool from `$CONDA/<environment>/bin` where it names an environment and from
`PATH` otherwise; each tool path is a variable too (`SAMTOOLS`, `ISOQUANT`, `SQANTI3_BIN`, ...).
The other variables belong to one protocol and are listed in the tables below.

## Environments

Exported with `conda env export` from the environments the tracked results were made with
(linux-64, exact builds). The first line of each file gives the date the environment last
changed. Every one of those dates is earlier than the runs that used the environment, except
for `bambu`: BiocFileCache and four dependencies were added on 2026-10-07, after the
multicaller runs of 2026-06-03. Bambu itself is 3.12.1 in both.

| file | main tools |
|---|---|
| [sqanti3.yml](envs/sqanti3.yml) | SQANTI3 6.0.1, samtools 1.23.1 (with `wgsim`), gffread 0.12.9 |
| [isoquant.yml](envs/isoquant.yml) | IsoQuant 3.13.0 |
| [flair.yml](envs/flair.yml) | FLAIR 3.0.0, minimap2 2.31 |
| [flair300.yml](envs/flair300.yml) | minimap2 2.30 with `paftools.js`, samtools 1.24 |
| [sqsim.yml](envs/sqsim.yml) | what SQANTI-SIM needs: PBSIM3 3.0.5, pbccs 6.4.0, minimap2 2.31, scikit-learn 1.7.2 |
| [star274.yml](envs/star274.yml) | STAR 2.7.4a |
| [bambu.yml](envs/bambu.yml) | Bambu 3.12.1 on R 4.5.3 |
| [espresso.yml](envs/espresso.yml) | ESPRESSO 1.6.0 |
| [talon.yml](envs/talon.yml) | TALON 6.0.1 on Python 3.7 |
| [pigval.yml](envs/pigval.yml) | PBSIM3 3.0.5, bcftools 1.23.1 |
| [mergecmp.yml](envs/mergecmp.yml) | gffcompare 0.12.10, UCSC gtfToGenePred and genePredToBed 482 |
| [liftoff.yml](envs/liftoff.yml) | Liftoff 1.6.3 |

Not from conda: SQANTI-SIM 0.3.1 (github.com/ConesaLab/SQANTI-SIM, commit 53888f9, with its
pre-trained WTC11 cDNA NanoSim model for `sqanti_sim_ont`), TAMA (github.com/GenomeRIK/tama,
commit 2fa3c30, Python 2) for `merge_comparison`, the AWS CLI for the HPRC downloads and `vg`
for the pangenome graph.

## Protocols

### Simulated chr22 (SQANTI-SIM on GENCODE v49)

In the order they build on each other. `sqanti_sim` writes the truth set (`work/`) that the
others read as `WORK`; `multicaller` adds the other four callers (`MC`); `sqanti3_filter_h2h`
adds the simulated short reads (`H2H`, and `SJ` = its `sr_1000000/SJ.out.tab`). The scorers
that import `score_h2h.py` need scikit-learn: `PY=$CONDA/sqsim/bin/python`.

| protocol | run | inputs | environments |
|---|---|---|---|
| [sqanti_sim](sqanti_sim) | `run.sh`, then `sweep.py` | `GENOME` (GRCh38), `FULL_GTF` (GENCODE v49), `SQSIM` | sqsim, flair, sqanti3 |
| [multicaller](multicaller) | `run.sh`, `score_multicaller.py` | `WORK`, `GENOME` (chr22.fa) | isoquant, bambu, espresso, talon |
| [sqanti3_filter_h2h](sqanti3_filter_h2h) | `run.sh` | `SQSIM_WORK`, `FULL_GTF` (chr22.gtf), `GENOME` (chr22.fa); `MC`, `CHAIN` optional | sqanti3, star274, sqsim |
| [chain_support](chain_support) | `run.sh` | `WORK`, `MC`, `SJ`, `GENOME` | `PY` |
| [caller_filters](caller_filters) | `run.sh` | `WORK`, `MC`, `H2H`, `GENOME`; `CHAIN` = chain_support's `OUT` | sqanti3, bambu, `PY` |
| [no_sqanti3](no_sqanti3) | `run.sh` | `WORK`, `MC`, `GENOME`, `SJ` | none |
| [bam_axis](bam_axis) | `run.sh` | `WORK` | none |
| [merge_comparison](merge_comparison) | `run.sh` | `WORK`, `MULTI` (the multicaller folder), `TAMA` | mergecmp, Python 2 |
| [sqanti_sim_heldout](sqanti_sim_heldout) | `run.sh chr20`, `run.sh chr19`, `emit_heldout.py` | `GENOME`, `FULL_GTF`, `BENCH` | sqsim, flair, sqanti3, star274 |
| [sqanti_sim_ont](sqanti_sim_ont) | `run.sh` | `BENCH`, or the output folder as the argument and `PB` (the sqanti_sim root) | sqsim, flair, sqanti3, star274 |
| [end2end](end2end) | `run_e2e.sh` | `GENOME`, `GTF` | pigval, flair, sqanti3; minimap2 and samtools on `PATH` |

### Reference bias and the variant axis

| protocol | run | inputs | environments |
|---|---|---|---|
| [hg002](hg002) | `run.sh`; `run_wholegenome.sh` | `GENOME`, `GTF`; `GENOME`, `GENCODE`, `VCF`. GIAB HG002 v4.2.1 (run.sh downloads it) | pigval |
| [giab_cohort_rescue](giab_cohort_rescue) | `run_cohort.sh` | `GENOME`, `GBC`, `GIAB`: the four GIAB v4.2.1 benchmark VCFs | bcftools, samtools |
| [hg03516_refbias](hg03516_refbias) | `run.sh` | `WORK`, `GRCH38`, `REFGTF`; `SAMPLE` = HG03516 (default), HG02717 or HG00621. Downloads that individual's HPRC Release 2 Iso-Seq reads and phased assembly (public S3), calls the variants, aligns, runs IsoQuant | isoquant, minimap2 with `paftools.js`, samtools, bcftools, tabix and the AWS CLI on `PATH` |
| [refbias_cohort](refbias_cohort), [refbias_phasing](refbias_phasing) | `analyze.py`, `phase_check.py` | the work folders of hg03516_refbias, one per individual | pysam and scipy for `phase_check.py` |
| [refbias_3way](refbias_3way) | `SAMPLE=<id> run.sh all`, `fetch_1kgp.sh`, `classify_junctions.py`, `score.py`, `case.py` | `BENCH` (or `DATA`), `GRCH38`, `REFGTF`; the folder hg03516_refbias made for that individual; 1000 Genomes high-coverage calls | flair300, sqanti3, isoquant, liftoff, pigval |
| [hprc_cohort](hprc_cohort) | `run_cohort.sh`, or `SAMPLE=<id> run_sample.sh all`; `plan_tests.py` | `BENCH`, `GRCH38`, `REFGTF`, `STAR_IDX`, the pangenome junctions; downloads 50 individuals' HPRC Release 2 reads and assemblies, 1000 Genomes calls and MAGE reads. In progress, no tracked envelope yet | flair300, sqanti3, isoquant, liftoff, pigval, sra-tools 3.4.1; STAR 2.7.11b |
| [vcf_haplotypes](vcf_haplotypes) | `run.sh` | `BENCH`, with the outputs of hg002 and hg03516_refbias | none |
| [wtc11_refbias](wtc11_refbias) | `run.sh all` | `BENCH` (or `WORK`, the lrgasp_wtc11 folder), `GRCH38`, `REFGTF`; downloads WTC-11's public linked-read genotypes (2.1 GB); `CONTROL` = another person's VCFs (default HG00621's from refbias_3way) | pigval |
| [pangenome](pangenome) | `derive_junctions.py`, `gate1_check.py` | the HPRC v1.1 Minigraph-Cactus graph | vg |

### Real long-read data

| protocol | run | inputs | environments |
|---|---|---|---|
| [lrgasp_wtc11](lrgasp_wtc11) | `dl.sh`, then `run.sh all` | `BENCH` (or `WORK`), `GRCH38`, `REFGTF`, `STAR_IDX`. ENCODE ENCSR507JOF, ENCSR539ZXJ, ENCSR673UKZ (26 GB) and LRGASP Supplementary Data 15 | flair300, sqanti3, star274, isoquant |
| [lrgasp_targets](lrgasp_targets) | `run.sh`, `score_targets.py`, `sr_absence.py` | `BENCH` (the lrgasp_wtc11 folder), `GRCH38`, `REFGTF` | sqanti3; pysam for `sr_absence.py` |
| [wholegenome_multicaller](wholegenome_multicaller) | `run.sh`, `score_wholegenome.py` | `BAM` (ENCODE ENCSR368UNC, GM12878 ONT direct RNA, aligned to GRCh38), `GENOME`, `REFGTF` | isoquant, bambu, espresso |
| [gm12878_realdata](gm12878_realdata) | `run.sh` | `WORK` (wholegenome_multicaller's data folder), `HAP` (giab_cohort_rescue's HG001 folder), `REFGTF` | pysam for `chain_wobble.py` |
| [tusco_negatives](tusco_negatives), [verdict_distribution](verdict_distribution), [rts_sensitivity](rts_sensitivity) | one scorer each | the adjudicated tables of the runs above; nothing is run again | sqsim for rts_sensitivity |

The two long ones, as their scripts timed them: `lrgasp_wtc11` about 4 h, 42 GB peak memory
(STAR) and 48 GB on disk; `refbias_3way` about 20 h for HG03516, of which 9 h is IsoQuant on
the SNV-personalized diploid genome. The chr22 protocols that only adjudicate again
(`bam_axis`, `no_sqanti3`) take under a minute.

### Without a tracked envelope

`calibration` (a calibration script), `config_equivalence` (a CTest), `variant_inject` (the
first proof of concept of the variant axis), `sirv` (input preparation for the SIRV runs
scored in `multicaller` and `chain_support`) and `lrgasp` (blocked: the caller GTFs it needs
are access-gated).
