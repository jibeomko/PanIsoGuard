# lrgasp_targets: the LRGASP validation targets as would-be isoforms

[../lrgasp_wtc11](../lrgasp_wtc11) scores the amplicon-validated LRGASP WTC11 targets that IsoQuant
reconstructed, which leaves the unsupported targets (the only amplicon-tested negatives) mostly
untested because the caller did not report them. This protocol removes the caller from the loop:
every multi-exon target chain of both Supplementary Data 15 sheets (`targets.py` of lrgasp_wtc11
writes them as GTFs) is classified by SQANTI3 against GENCODE v49 and adjudicated by PanIsoGuard
with the PacBio and the ONT library, with and without the Illumina junctions, as if a caller had
reported it. For the chains novel against v49: supported = positives, unsupported = negatives.
SQANTI3's default rules filter runs on the same classification.

```
bash run.sh /mnt/Data/PanIsoGuard_bench/pig_lrgasp                      # -> /mnt/Data/PanIsoGuard_bench/pig_lrgasp/targets_run
score_targets.py --lrgasp /mnt/Data/PanIsoGuard_bench/pig_lrgasp --emit-metrics ../results/lrgasp_targets/metrics.json
sr_absence.py --lrgasp /mnt/Data/PanIsoGuard_bench/pig_lrgasp --annotation gencode.v49.annotation.gtf \
    --genome GRCh38.primary_assembly.genome.fa \
    --emit-metrics ../results/lrgasp_targets/metrics.json                 # metrics.sr_absence
```

Envelope: `benchmark/results/lrgasp_targets/metrics.json`.

## The supported targets that short reads reject

Without short reads no amplicon-supported target is called `ARTIFACT`; with the Illumina
junctions 6 are on PacBio and 5 on ONT, as are 3 of the 26 unsupported ones on each. An
`ARTIFACT` needs a sign and no short read at a covered locus, so `sr_absence.py` looks at what
lies behind each of them: the sign, the long reads at every novel junction in the platform's own
library and in the other platform's, the short reads there and the short reads the long reads
lead one to expect (the target's ratio of short to long reads at its annotated junctions, times
the long reads at the novel one), the reads that carry the whole chain in each library, and an
annotated exon inside a novel intron whose insertion would turn the chain into an annotated one,
with the long reads at the junction that hold the exon's bases as an insertion within 20 bp of
either end.

| | PacBio, supported | PacBio, unsupported | ONT, supported | ONT, unsupported |
|---|---:|---:|---:|---:|
| `ARTIFACT` with the Illumina junctions | 6 | 3 | 5 | 3 |
| sign: RT switching / non-canonical / mapping | 3 / 2 / 1 | 2 / 1 / 0 | 3 / 2 / 0 | 2 / 1 / 0 |
| an annotated exon placed inside a novel intron gives an annotated chain | 1 | 0 | 0 | 0 |
| the others: most long reads at a novel junction, either library | 2 | 0 | 2 | 0 |
| the others: most short reads expected at a novel junction | 0.31 | 0 | 0.20 | 0 |

- **CIBAR1+1.** 180 PacBio and 169 ONT reads carry the novel junction
  chr8:93,705,011-93,709,770 and 159 and 144 the whole chain, yet no short read does, where
  about 82 were expected. GENCODE has a 6-base exon inside it (chr8:93,708,011-93,708,016); with
  it the chain is CIBAR1-206, and 58 and 48 short reads splice at its two junctions. The long
  reads skip an exon too short for the aligner to place: all 180 PacBio reads have an indel
  next to the junction (the sign), and 171 of them hold the exon's six bases, TCACAG, as an
  insertion there. The chain as reported is wrong, and the amplicon cannot tell 6 bases apart.
  On ONT 117 of the 169 reads hold the same insertion, the tool finds no sign there, and the
  target is `UNCONFIRMED`.
- **The other five supported targets** (PSMD2+1, HSPA9+1, TNPO3+1, MPZL3+B, B2M+1) carry at most
  two long reads at a novel junction in either library, so no short read was expected there: the
  short reads say nothing about them, and the call rests on the sign. The three unsupported
  targets (HBEGF+B, HBEGF+D, ZSCAN21+1) look the same, with no long read at all, so nothing in
  these data tells the five from the three. Two of the five, PSMD2+1 and HSPA9+1, skip an
  annotated exon whose own junctions carry 759 to 956 short reads, with none on the skip.
- The targets were nominated by other pipelines and libraries; a caller reconstructs an isoform
  from reads, and none of the validated isoforms IsoQuant reconstructed from these libraries is
  called `ARTIFACT` (benchmark/lrgasp_wtc11).
