# Reference-bias rescue on real long-read RNA: a cohort of HPRC individuals

**The positive real-data application, in three unrelated individuals. On real PacBio Kinnex
Iso-Seq from** HG03516 (ESN, Esan in Nigeria), HG02717 (GWD, Gambian Mandinka) and HG00621
(CHS, Southern Han Chinese), all HPRC Release 2 with same-individual Iso-Seq and a HiFi
de-novo phased assembly, PanIsoGuard's reference-bias rescue fires on real caller-reported
novel splice junctions, with no false rescue on the control junctions of any scan. The
reference-grade European control GM12878 (= NA12878) yields 0
([gm12878_realdata](../gm12878_realdata)).

Each individual is processed identically (see [hg03516_refbias](../hg03516_refbias) for the
single-individual analysis and review): `flnc, then minimap2
splice:hq, then IsoQuant` for the novel junctions, and `assembly, then minimap2 asm5 + paftools.js
call, then SNV-consensus haplotype` for the personal genome.

## Cohort result

| individual | population | novel junctions scanned | reference-bias | novel vs GENCODE | rescued (indep-DNA) | false | firewall-held |
|------------|-----------|------------------------:|-------------------:|-----------------:|--------------------:|------:|--------------:|
| HG03516 | ESN (Nigeria) | 98,672 | 40 | 35 | 40/40 | 0 | 40/40 |
| HG02717 | GWD (Gambia) | 88,622 | 46 | 42 | 46/46 | 0 | 46/46 |
| HG00621 | CHS (China) | 80,643 | 47 | 38 | 47/47 | 0 | 47/47 |
| cohort | 3 individuals | 267,937 | 133 | 115 | 133/133 | 0 | 133/133 |
| GM12878 (control) | European, reference-grade | 1,364 | 0 | n/a | n/a | n/a | n/a |

Reading. In three unrelated genomes, 133 caller-reported novel splice junctions are
reference bias, 115 of which a reference-only pipeline would report as novel discoveries.
Each is non-canonical on GRCh38 but canonical on that individual's own HiFi-assembly
haplotype via a real personal SNV at the splice dinucleotide. PanIsoGuard exonerates all 133
with 0 false rescues, and the circularity firewall holds every one under circular-risk
provenance. The rescue fires at a similar rate in the three genomes (40, 46 and 47) with no
false rescue in any scan.

The yield does not follow ancestry here: the East Asian individual gives as many junctions as
the two West African ones. An earlier version of this page read the cohort as showing that the
yield rises with divergence from the reference. That reading rested on the comparison with
GM12878's 0, which is not a controlled one (see the caveats), and the third individual does
not support it.

Aggregator correction (2026-10-31). Two errors in `analyze.py` were corrected: the
cohort total `rescued_unique` was the number of candidate junctions, not of junctions
actually rescued, and the DISRUPTED / CONTROL negatives at other coordinates were dropped
before the false-rescue count. Both are fixed; the envelope now carries per-junction
`rescued_junctions`, `firewall_held_junctions` and `missing_scan_rows`. Recounting the
original per-individual results gives the same numbers: 40 and 46 rescued, 0 false, all
held under circular-risk provenance.

## Caveats (carried from [hg03516_refbias](../hg03516_refbias); apply to all three)

- A read-support filter drops any candidate with **0 exact-coordinate
  spanning reads (a displaced-coordinate caller-model artifact)**: 1 in HG03516, 1 in
  HG02717, none in HG00621. All 133 reported have ≥ 2 exact spanning Iso-Seq reads (medians
  5 / 9 / 6).
- The contrast with GM12878's 0 is directional, not a controlled rate:
  the arms differ in scan denominator (~137× vs GM12878's 1,364), chemistry (PacBio Kinnex
  vs ONT direct-RNA), caller set, and variant source (HiFi assembly genome-wide vs GIAB
  v4.2.1 high-confidence SNPs that exclude segdups). Inside the cohort, where the three
  individuals are processed identically, the yield is 40, 46 and 47.
- "Independent-DNA provenance" = HiFi de-novo assembly variant calls (paftools.js
  placeholder QC, SNV-only, so indel-mediated reference bias is invisible), not short-read WGS
  genotyping. The firewall's independence is molecule independence (DNA assembly vs RNA),
  which holds; both arms share the GRCh38 + minimap2 backbone.

## Reproduce

```bash
# per individual: downloads HPRC flnc + assembly from public S3
WORK=/path/to/hg03516 ../hg03516_refbias/run.sh
WORK=/path/to/hg02717 ../hg03516_refbias/run.sh   # edit the S3 sample id
WORK=/path/to/hg00621 ../hg03516_refbias/run.sh   # two flnc files: align both
# then the cohort envelope:
analyze.py /path/to/gencode.v49.annotation.gtf HG03516:/path/to/hg03516 HG02717:/path/to/hg02717 \
  HG00621:/path/to/hg00621 --emit-metrics ../results/refbias_cohort/metrics.json
```

Public HPRC Release 2 + GENCODE v49 + GRCh38 only; no private data. Result envelope:
[../results/refbias_cohort/metrics.json](../results/refbias_cohort/metrics.json).
