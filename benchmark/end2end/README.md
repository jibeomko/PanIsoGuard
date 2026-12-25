# End-to-end read-simulation E1

The realistic, messy complement to [`controlled_truth`](../controlled_truth) and
[`synthetic_axes`](../synthetic_axes): instead of hand-built inputs, it runs the full
upstream pipeline and checks that PanIsoGuard behaves correctly on **real FLAIR +
SQANTI3 output** derived from simulated reads.

```
reference (1 chromosome) - hide ~20% transcripts (= genuine-novel truth)
   |
   |- PBSIM3  - simulate long reads from all chosen transcripts
   |- minimap2 - splice-aware alignment
   |- FLAIR    - collapse reads into isoforms
   |- SQANTI3  - structural QC vs the REDUCED annotation
   `- PanIsoGuard adjudicate
            |
            `- score: an isoform's intron chain matching a HIDDEN transcript = genuine;
               a novel chain matching nothing real = false (FLAIR/alignment artifact)
```

## Run

```bash
GENOME=/path/to/GRCh38.primary_assembly.genome.fa GTF=/path/to/gencode.annotation.gtf \
  bash run_e2e.sh e2e_work   # tool paths default to conda envs under $CONDA
```

Tools (each typically its own conda env): `pbsim3`, `minimap2`, `samtools`,
`FLAIR 3.x`, `SQANTI3 6.x`, and the built `panisoguard`.

> FLAIR caveat: FLAIR 3.0.0's `bam2Bed12` entry point is broken on bioconda
> (`ModuleNotFoundError: No module named 'flair.bam2Bed12'`); `bam2bed12.py` here is a
> drop-in BAM-to-BED12 converter that bypasses it and feeds `flair collapse`.
>
> Truth caveat: read-level truth bookkeeping is SQANTI-SIM's job; this
> harness labels truth by intron-chain match to the hidden transcripts instead, which
> is sufficient to score genuine-vs-artifact novelty.

## Result (GENCODE v49 chr22; 150 transcripts, 30 hidden; 6000 PBSIM3 reads)

FLAIR produced 397 isoforms (5019/6000 reads aligned). On the SQANTI-novel
(NIC/NNC) set, scored by intron-chain truth (0.1.1 binary, ruleset 0.0.8, with the BAM):

```
            pred_genuine  pred_false  abstain
genuine           19           0          1
false              0         239         10

precision(genuine) = 1.000   specificity(false) = 1.000   genuine-recall(decisive) = 1.000
```

- PanIsoGuard rejected 239/249 (96%) of FLAIR's false-novel artifacts and abstained on
  the other 10. Rejected here means `ARTIFACT` (152) or `UNCONFIRMED` (87). The SQANTI-SIM
  protocols count `UNCONFIRMED` as held, so this specificity cannot be compared with theirs.
- No genuine novel was wrongly rejected (0 false negatives) and **no artifact was called
  genuine** (0 false positives).
- 19/20 genuine novels are confirmed: 16 `NOVEL_PROBABLE` through whole-chain long-read
  support (NIC-like, every junction already in the reduced annotation, so the short-read axis
  has nothing to test; before 0.0.7 they were held `UNRESOLVED` or `UNCONFIRMED`) and 3
  `NOVEL_CONFIRMED` (a novel junction the short reads support, with no sign). The remaining
  one has fewer than 3 whole-chain reads and stays `UNRESOLVED`.
- Ruleset 0.0.7 reads the indel-near fraction in excess of each read's own indel rate. On
  these PBSIM3 reads that moved 14 isoforms out of the mapping sign: the 3 genuine novels
  above went from `NOVEL_PROBABLE` (supported, with a sign) to `NOVEL_CONFIRMED`, and 11
  false novels went from `ARTIFACT` to `UNCONFIRMED`, still rejected (152 `ARTIFACT`, 87
  `UNCONFIRMED`), so precision and specificity are unchanged.

This checks the pipeline end to end on FLAIR and SQANTI3 output from simulated reads; the clean
per-axis correctness is established in the sibling controlled benchmarks.
