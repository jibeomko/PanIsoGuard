# PanIsoGuard on a real published ONT dataset (GM12878): robustness

Applies PanIsoGuard's axes to a real, public, whole-genome ONT direct-RNA dataset,
ENCODE GM12878 (`ENCFF440ZML`, `minimap2 -ax splice -uf`), and reports what
each axis does on real data: a chemistry-calibration finding for the BAM axis, and the
scope of the reference-bias rescue on a reference-grade sample.

Section 4 (0.0.7) adds the whole-chain read support on the same reads. The inputs are the
285 caller-novel chains from the
[wholegenome_multicaller](../wholegenome_multicaller) combine (IsoQuant + Bambu + ESPRESSO),
adjudicated with the real ONT BAM, plus a reference-bias scan of every novel junction
against NA12878's own genome (GM12878 = NA12878 = GIAB HG001).

## 1. The BAM mapping thresholds were chemistry-dependent; the indel-near excess removes that

Running the mapping axis (`--bam`) on the real ONT reads, fraction of the 190
BAM-evaluable novel junctions (at least one spanning read) each signal flags at the shipped
0.5 gate, from the envelope:

| BAM signal | Fires on real ONT (frac > 0.5) | status |
|------------|:------------------------------:|--------|
| soft-clip (removed in 0.0.8) | 134 / 191 (70 %) in the last run that measured it | never a default gate |
| indel-near, raw fraction | 128 / 190 (67 %) | the gate reads the excess over the reads' own indel rate since ruleset 0.0.7, which fires on 0 / 190 |
| low-MAPQ | 9 / 190 (5 %) | default-on |
| supplementary | 3 / 190 (2 %) | default-on |

Two things this shows:

- The soft-clip gate was right to be off. At 134 of 191 evaluable junctions (70 %) more than
  half of the spanning ONT direct-RNA reads carried a terminal soft-clip (adapter / poly-A).
  Had the gate shipped on (it did,
  briefly, before the code review), it would have demoted nearly every novel call on real
  ONT data, because the feature was a terminal soft-clip anywhere on the read, not near the
  junction. It was off by default through 0.0.7 and the fraction was removed in 0.0.8; this
  run is the evidence.
- The raw indel-near fraction over-flags on ONT. ONT's intrinsic indel error rate makes
  "indel adjacent to junction" pervasive, so the raw fraction exceeds the HiFi-calibrated 0.5
  gate (genuine max 0.19 on clean HiFi; see [bam_axis](../bam_axis)) at 67 % of ONT junctions
  and does not separate single-caller (mean 0.63) from ≥ 2-caller (mean 0.67) novels; through
  ruleset 0.0.6 the mapping sign fired on 17 / 31 = 55 % of ≥ 2-caller vs 112 / 254 = 44 % of
  single-caller chains. Since ruleset 0.0.7 the gate reads the fraction in excess of what each
  read's own indel rate predicts (the background is 0.94 per junction here), and it fires on
  none of the 190 junctions: the mapping sign now rests on low-MAPQ / supplementary alone,
  which barely fire (5 % / 2 %; the sign is on 0 / 31 ≥ 2-caller and 9 / 254 single-caller
  chains). The `--platform ont` preset is kept for compatibility but changes nothing.

## 2. The consensus axis is the chemistry-independent signal

The same 285 real novel chains separate cleanly at the sequence level, no read-chemistry
calibration required: 254 single-caller vs 31 reproducible (≥ 2-caller), the 9.2×
decision impact quantified in [wholegenome_multicaller](../wholegenome_multicaller). This is
why PanIsoGuard leads with consensus + reference-bias (sequence-level) and treats the BAM
read-level axis as an optional, chemistry-sensitive corroborator.

## 3. Reference-bias rescue: 0 / 1364 (correctly) on a reference-grade sample

Scanning all 1,364 caller-reported novel junctions against NA12878's own SNV-consensus
haplotype (HG001 GIAB v4.2.1) finds 0 reference-bias (`CREATED`) junctions. This is the
expected result: GM12878 = NA12878 is the GIAB reference-grade sample (about
as concordant with GRCh38 as a human genome gets), so the rescue's base rate is ~0, matching
the `pangenome_public` null. On personalized genomes it fires at a similar rate per genome with
no false rescue in those scans ([giab_cohort_rescue](../giab_cohort_rescue): 137 across 4
individuals, 0 false), and on the real RNA calls of three HPRC individuals with a matched
personal genome 40, 46 and 47 times ([refbias_cohort](../refbias_cohort)). The East Asian
individual there gives as many as the two West African ones, so these counts do not show the
yield rising with divergence from the reference.

## 4. Whole-chain read support works on real ONT with exact coordinates (0.0.7)

The 0.0.7 chain axis counts reads whose alignment carries the isoform's entire intron chain
at exact coordinates. ONT reads are expected to wobble at splice sites, so this is the
test of whether the axis is usable on ONT at all. On the 285 real novel chains
(`chain_wobble.py`, reads at each chain's first donor site, median 17):

| per-site tolerance | chains with ≥ 1 full-chain read | chains with ≥ 3 |
|---|---:|---:|
| Exact (`chain_wobble.py`) | 268 / 285 | 155 / 285 |
| ± 1 bp | 269 | 155 |
| ± 2 bp | 271 | 155 |
| ± 5 bp | 281 | 175 |
| ± 10 bp | 282 | 188 |

Among reads that match a chain within 10 bp, 94.5 % of the splice sites are exact; 1-2 bp
offsets are rare (0.1 %), the rest sit at 3-7 bp. These are caller chains built
from the same splice-aware alignment (`minimap2 -ax splice -uf`), so the aligner has already
placed the sites consistently; a tolerance of ± 1-2 bp would change nothing, ± 5 bp would add
20 chains at the cost of accepting neighbouring alternative sites. No tolerance is shipped.
PanIsoGuard itself counts 267 and 154 chains: it also requires the read's strand to agree
with the isoform's, which drops one chain. Exact full-chain support is more frequent among
the ≥ 2-caller chains (22 / 31, 71 %) than the single-caller ones (133 / 254, 52 %), the
same direction as the consensus signal.

What the two presets do with it (no short reads exist for this sample, so every call is
`UNKNOWN` support):

| preset | UNCONFIRMED (`mapping_without_short_reads`) | NOVEL_PROBABLE | UNRESOLVED |
|---|---:|---:|---:|
| `--platform hifi` (default) | 9 | 147 | 129 |
| `--platform ont` | 9 | 147 | 129 |

Since ruleset 0.0.7 the two presets give the same verdicts: the indel-near excess does not fire
on these reads (section 1), so the 9 `UNCONFIRMED` rest on low-MAPQ or supplementary reads.
Through ruleset 0.0.6 the HiFi default held 129 chain-supported isoforms `UNCONFIRMED` through
the raw indel-near fraction (before ruleset 0.0.5 they were `ARTIFACT`; this dataset is one
reason a mapping sign alone no longer rejects a call), and the ONT preset, which turned the
gate off, gave the 9 / 147 / 129 row. There is no truth
for these chains, so this section is about whether the axis functions on ONT (it does), not
about accuracy.

## Reproduce

```bash
WORK=/path/to/gm12878_mc ./run.sh   # needs the wholegenome_multicaller combine + the ONT BAM
# the data dir of wholegenome_multicaller/run.sh: gm.main.bam + matrix.tsv; override with BAM=... MATRIX=... when named otherwise
                                     # + the HG001 SNV-consensus haplotypes (see giab_cohort_rescue)
                                     # PY=<python with pysam> for chain_wobble.py
```

All inputs are public (ENCODE GM12878 ONT dRNA `ENCFF440ZML`; GIAB HG001 v4.2.1; GENCODE v49);
no private data. Result envelope:
[../results/gm12878_realdata/metrics.json](../results/gm12878_realdata/metrics.json).
