# Head-to-head vs the SQANTI3 filter (and a one-line short-read rule)

Question: on the same truth set and the same inputs, is PanIsoGuard more accurate than
what users already run (the SQANTI3 rules / ML filter) or than the simplest possible
rule? Answer: no. With short reads its ranking ties a one-line short-read rule; without them
it ranks above SQANTI3's default rules only when it is given the BAM, and then level with the
caller's own read count. At its default operating point it trades recall for precision.

## Setup

Truth set = [../sqanti_sim](../sqanti_sim) (GENCODE v49 chr22, SQANTI-SIM, FLAIR, SQANTI3
6.0.1), scored with the same exact-intron-chain labels. Task: genuine vs false among the
870 non-FSM multi-exon isoforms (730 genuine / 140 false).

Short-read settings (every method gets the same junctions):

| setting | junctions |
|---|---|
| `none` | No short reads |
| `oracle` | the truth-derived SJ.tab of `../sqanti_sim` (every simulated junction, 50 reads) |
| `sr_N` | realistic: N wgsim 2×100 pairs from the simulated transcripts, weighted by their long-read counts, STAR 2-pass, `SJ.out.tab` |

Methods:

| name | what |
|---|---|
| `SQ3rules` | `sqanti3_filter.py rules`, default JSON |
| `SQ3strict` | `sqanti3_filter.py rules` with `min_cov ≥ 3` required |
| `SQ3ml` | `sqanti3_filter.py ml`, defaults |
| `allSJ3` | One line: keep an isoform iff every junction has ≥ 3 unique short reads (SQANTI3 `min_cov`) |
| `SRcount` | the same call as `allSJ3`, ranked by `min_cov` itself instead of by the call |
| caller's read count, `SQ3rules` with `FL ≥ k` | no short reads only: [below](#is-this-a-read-count-filter-no-short-reads) |
| `PIG` / `PIG+bam` | `panisoguard adjudicate` (± `--bam`); positive = `NOVEL_CONFIRMED` / `NOVEL_PROBABLE`, ranked by class |

## Result (non-FSM, n = 870)

| short reads | method | precision | recall | F1 | AUPRC |
|---|---|---:|---:|---:|---:|
| none | SQ3rules | 0.918 | 0.886 | 0.902 | 0.909 |
| none | PIG | n/a (0 calls) | 0.000 | n/a | 0.824 |
| none | PIG+bam | 0.993 | 0.748 | 0.853 | 0.953 |
| sr_1M | SQ3rules | 0.918 | 0.890 | 0.904 | 0.909 |
| sr_1M | SQ3strict | 0.978 | 0.840 | 0.903 | 0.955 |
| sr_1M | allSJ3 | 0.976 | 0.945 | 0.960 | 0.968 |
| sr_1M | PIG | 0.990 | 0.545 | 0.703 | 0.970 |
| sr_1M | PIG+bam | 0.993 | 0.752 | 0.856 | 0.975 |
| oracle | allSJ3 | 0.976 | 1.000 | 0.988 | 0.976 |
| oracle | PIG | 0.989 | 0.589 | 0.738 | 0.971 |
| oracle | PIG+bam | 0.991 | 0.782 | 0.874 | 0.977 |

250k and 4M pairs give the same picture (chr22 junction discovery saturates by ~1M); full
tables, per SQANTI category, in
[../results/sqanti3_filter_h2h/metrics.json](../results/sqanti3_filter_h2h/metrics.json).

AUPRC difference vs `allSJ3`, bootstrap 95 % CI (2000 resamples):

| | oracle | sr_250k | sr_1M | sr_4M |
|---|---|---|---|---|
| PIG | [-0.015, +0.005] | [-0.008, +0.014] | [-0.010, +0.011] | [-0.010, +0.011] |
| PIG+bam | [-0.009, +0.011] | [-0.001, +0.020] | [-0.003, +0.017] | [-0.004, +0.017] |

Against `min_cov` as a ranking (`SRcount`: 0.962, 0.965 and 0.963 at 250 k, 1 M and 4 M
pairs), PIG+bam [-0.004, +0.027], [-0.004, +0.026] and [-0.003, +0.029]: a tie as well
(block `bootstrap_auprc_diff_vs_SRcount_95ci`).

With no short reads, vs `SQ3rules`: PIG [-0.105, -0.066] (worse), PIG+bam [+0.029, +0.061]
(better, since the 0.0.7 whole-chain read support). Before 0.0.6 the BAM gain with short
reads was significant at 250k pairs ([+0.002, +0.021]); the 0.0.6 rule that a junction feeds
the BAM gate only with ≥ 3 spanning reads removed that.

### Risk-coverage (1 M pairs)

PanIsoGuard abstains (`UNRESOLVED`, `UNCONFIRMED`); the other methods decide every isoform.
Coverage = share of the 870 isoforms given a decisive class (`NOVEL_CONFIRMED`,
`NOVEL_PROBABLE`, `ARTIFACT`); selective risk = wrong decisive calls among them.

| method | coverage | selective risk |
|---|---:|---:|
| SQ3rules | 1.000 | 0.159 |
| SQ3strict | 1.000 | 0.151 |
| allSJ3 | 1.000 | 0.066 |
| PIG | 0.544 | 0.015 |
| PIG+bam | 0.737 | 0.014 |
| PIG+bam, no short reads | 0.632 | 0.007 |

Every setting's point is in the envelope (`coverage`, `selective_risk` per method).

### Is the lower risk only the holding?

The rows above set a method that holds against methods that decide everything. The one-line
rule, made to hold as well, is the like-for-like comparison (envelope block `holding_rules`):
`allSJ3` accepts where it does now and holds what it would reject. As the most a short-read
count could do, the block also has the pair of thresholds on `min_cov` (accept at or above
one, reject at or below another, hold between) that is wrong least among the pairs deciding
at least PanIsoGuard's share, chosen on the truth.

| 1 M pairs | decided | wrong among them | difference from PIG+bam, 95 % CI |
|---|---:|---:|---|
| allSJ3, decides all | 870 (100 %) | 57 (6.6 %) | |
| allSJ3, holding what it would reject | 707 (81.3 %) | 17 (2.4 %) | [-0.022, +0.003] |
| best thresholds on the truth (accept ≥ 1, never reject) | 709 (81.5 %) | 17 (2.4 %) | |
| PIG+bam | 641 (73.7 %) | 9 (1.4 %) | |

Most of the gap to the one-line rule is the holding. The 40 genuine isoforms that rule
rejects are 40 of its 57 errors; a rule that holds them instead is wrong 2.4 % of the time
and decides more isoforms than PanIsoGuard does. The difference that remains (1.4 % against
2.4 %) is inside the bootstrap interval, at 250 k and 4 M pairs too ([-0.022, +0.005] and
[-0.021, +0.005]). With short reads, then, PanIsoGuard adds a held class to filters that have
none; it does not hold better than a short-read count would. Without short reads the same
comparison comes out differently
([below](#is-this-a-read-count-filter-no-short-reads)).

## Is this a read-count filter? (no short reads)

Without short reads PanIsoGuard's positive calls rest on reads that carry the whole intron
chain. A caller already reports a read count per isoform, and SQANTI3's rules filter can
require one (the `FL` descriptor), so the question is what the whole-chain evidence adds to a
plain count. `count_baseline.py` scores, on the same truth set: the caller's own count as a
filter at several thresholds and as a ranking; SQANTI3's rules filter run with its default
rules plus `FL ≥ k` in every rule (the `FL` column filled from the caller's counts, as
`sqanti3_qc.py --fl_count` fills it); the whole-chain read count with no other rule; and
PanIsoGuard with the BAM. The AUPRC of a count row ranks by the count itself; a rules-filter
row has one operating point. Envelope block `read_count_baseline`.

| no short reads | FLAIR: genuine / false kept | precision | recall | AUPRC | IsoQuant: genuine / false kept | precision | recall | AUPRC |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SQANTI3 rules, default | 647 / 58 | 0.918 | 0.886 | 0.909 | 538 / 10 | 0.982 | 0.886 | 0.982 |
| caller's read count ≥ 3 | 730 / 140 | 0.839 | 1.000 | 0.958 | 607 / 10 | 0.984 | 1.000 | 0.992 |
| caller's read count ≥ 5 | 730 / 108 | 0.871 | 1.000 |  | 607 / 7 | 0.989 | 1.000 |  |
| caller's read count ≥ 10 | 729 / 68 | 0.915 | 0.999 |  | 605 / 7 | 0.989 | 0.997 |  |
| caller's read count ≥ 20 | 726 / 43 | 0.944 | 0.995 |  | 604 / 6 | 0.990 | 0.995 |  |
| SQANTI3 rules with FL ≥ 3 | 647 / 58 | 0.918 | 0.886 | 0.909 | 538 / 9 | 0.984 | 0.886 | 0.983 |
| SQANTI3 rules with FL ≥ 10 | 646 / 34 | 0.950 | 0.885 | 0.937 | 536 / 7 | 0.987 | 0.883 | 0.987 |
| whole-chain reads ≥ 3, nothing else | 730 / 41 | 0.947 | 1.000 | 0.964 | 607 / 8 | 0.987 | 1.000 | 0.988 |
| PanIsoGuard + BAM | 546 / 4 | 0.993 | 0.748 | 0.953 | 430 / 4 | 0.991 | 0.708 | 0.988 |

- **As a ranking it is level with the count.** The caller's read count alone ranks FLAIR's
  isoforms above SQANTI3's default rules (AUPRC 0.958 against 0.909, difference [+0.028, +0.070]),
  and PanIsoGuard does not rank them better than the count does (0.953, difference
  [-0.023, +0.015]; IsoQuant 0.988 against 0.992, [-0.013, +0.007]). "Above SQANTI3's
  rules filter" in the table above is a statement about the default rules, not about what a
  count can do.
- **At the same threshold the two counts are different evidence.** FLAIR reports no isoform
  with fewer than three supporting reads, so a count of three removes nothing: all 140 false
  isoforms pass. 41 of them have three reads that carry the whole chain; every one of the
  730 genuine isoforms does. A caller assigns a read to the isoform it is compatible with; a
  whole-chain read has every intron of the chain at exact coordinates in one alignment. The
  count needs a threshold near 20 to come close (precision 0.944 against 0.947), and that
  number moves with depth.
- **The verdict is a stricter operating point than a count threshold.** PanIsoGuard keeps
  546 genuine and 4 false isoforms (precision 0.993 at recall 0.748). The caller's count cannot
  be set to that recall, because many isoforms share a count: at ≥ 64 it keeps 518 and 19
  (recall 0.710) and at ≥ 63, 586 and 20 (recall 0.803). The whole-chain count alone keeps 537
  and 14 at ≥ 40 and 554 and 14 at ≥ 39 (`around_the_recall_of_PIG+bam`).
- **At an equal share decided the count is wrong more often.** Without short reads
  PanIsoGuard decides 63.2 % of the isoforms and 0.7 % of those calls are wrong. The caller's
  count at its two thresholds around that share is wrong 3.5 % (≥ 64, 61.7 % decided) and
  3.3 % (≥ 63, 69.7 %) of the time, and 3.0 % with an accept and a reject threshold chosen on
  the truth; the whole-chain count, 2.4 %, 2.5 % and 2.0 %. Each of those differences is below
  zero in the bootstrap (block `holding` of `read_count_baseline`). The difference comes from
  the rules around the count: an artifact sign holds the call, and an incomplete splice match
  is a known fragment, not a novel call. On IsoQuant, whose output has 11 false isoforms,
  every method is within about 0.01 of the others, and at an equal share the count is wrong as
  seldom as the verdict (0.8-0.9 % against 0.9 %).
- **SQANTI3's rules with a count are a sound filter.** With `FL ≥ 10` they reach precision
  0.950 at recall 0.885 on FLAIR. A user who wants one keep-or-discard list without short reads
  and tunes that threshold on their own data gets most of the precision. What PanIsoGuard adds
  to that is not accuracy: the evidence per junction, the held class, and the genome.

## ISM and NIC+NNC apart

The 870 isoforms are two populations with different questions: 167 incomplete splice matches
(ISM; 154 genuine / 13 false) and 700 NIC+NNC (576 / 124), with 3 in other categories. An ISM
has no junction or combination that is not already in a known transcript, so PanIsoGuard
makes no novel call on it; with the BAM, an ISM that reads carry whole is `KNOWN_FRAGMENT`
(153 of the genuine and 11 of the false ones), which is the base rate (precision 0.933 against
0.922) and is not counted as a decision. 154 of the 730 genuine isoforms are ISMs: that is
most of the recall the overall table does not reach. Envelope block `by_category` (every
method, every setting; risk-coverage and the AUPRC intervals on NIC+NNC) and
`read_count_baseline.<caller>.nic_nnc`.

| NIC+NNC, n = 700 | precision | recall | AUPRC | decided | wrong among them |
|---|---:|---:|---:|---:|---:|
| none: SQ3rules | 0.914 | 0.868 | 0.902 | 100 % | 17.6 % |
| none: caller's read count | | | 0.961 | | |
| none: whole-chain reads | | | 0.987 | | |
| none: PIG+bam | 0.993 | 0.948 | 0.984 | 78.6 % | 0.7 % |
| 1 M: SQ3rules | 0.915 | 0.873 | 0.903 | 100 % | 17.1 % |
| 1 M: allSJ3 | 0.991 | 0.938 | 0.980 | 100 % | 5.9 % |
| 1 M: allSJ3, holding what it would reject | | | | 77.9 % | 0.9 % |
| 1 M: SRcount | | | 0.979 | | |
| 1 M: PIG+bam | 0.993 | 0.953 | 0.988 | 91.6 % | 1.4 % |

- On the isoforms where a novel call is possible, recall is 0.95 at precision 0.993, with or
  without short reads. Of the 27 genuine NIC+NNC isoforms not called at 1 M pairs, 5 are
  `ARTIFACT` and 22 are held.
- With short reads the verdict ranks at or above the short-read count: AUPRC difference
  against `SRcount` [+0.001, +0.017] and against `allSJ3` [+0.000, +0.016] at 1 M pairs
  (250 k: [+0.002, +0.017], [+0.004, +0.021]; 4 M: [+0.001, +0.020], [+0.000, +0.016]; oracle:
  [-0.007, +0.007]). At an equal footing on holding it decides more (91.6 % against 77.9 %) at
  a risk the bootstrap does not separate from the rule's ([-0.004, +0.014]). The held-out
  chromosomes and the ONT set are in their own READMEs.
- Without short reads, on FLAIR's NIC+NNC the verdict ranks above the caller's read count
  ([+0.003, +0.045]; on all 870 the two tie) and level with the whole-chain count alone. At the
  share the verdict decides, the caller's count with both thresholds chosen on the truth is
  wrong 2.4 % of the time ([-0.029, -0.004]); the whole-chain count 0.8 % at 84.4 % decided
  ([-0.008, +0.004]). On IsoQuant's 458 NIC+NNC isoforms (9 false) every method ties.
- Counting `KNOWN_FRAGMENT` as a kept call would add 153 genuine and 11 false isoforms here,
  but on TALON's output 834 of its 1,016 fragments are false
  ([../caller_filters](../caller_filters#isms-and-nicnnc-apart)): a fragment carried whole by
  reads is a piece of a known transcript, not evidence that the fragment is an isoform.

## Reading

- Ranking: PanIsoGuard ties `allSJ3` in every setting, with or without the BAM
  (every AUPRC difference is within the bootstrap interval).
- Operating point: PanIsoGuard's precision is the highest (0.990-0.992 vs 0.976).
  Without the BAM it holds nearly all NIC isoforms `UNRESOLVED` (no individually-novel
  junction to corroborate) and all ISM isoforms `UNCONFIRMED`, so it recalls ~0.55 against
  `allSJ3`'s ~0.94. With the BAM (0.0.7), NIC isoforms whose whole intron chain is carried
  by ≥ 3 long reads become `NOVEL_PROBABLE`: recall 0.75, 151 genuine gained, 0 false
  ([../chain_support](../chain_support)). ISM carried end to end becomes `KNOWN_FRAGMENT`,
  which is not a novel call. On NNC it has the same TP/FP
  counts as `allSJ3`.
- No short reads: without the BAM PanIsoGuard makes no positive calls (everything is
  held `UNRESOLVED` unless `--caller-support` is given) and ranks below SQANTI3's default
  rules. With the BAM it keeps 546 genuine / 4 false (recall 0.75 at precision 0.993) and
  ranks above them, level with the caller's read count (the section above); those calls rest
  on the caller's own reads, hence `NOVEL_PROBABLE`.
- `SQ3ml` is not used for conclusions: its default training labels (FSM = TP, NNC = TN)
  are wrong for this simulation, where most NNC are genuine.

So PanIsoGuard is not a more accurate filter. SQANTI3's rules filter also says why it
discards an isoform (`*_filtering_reasons.txt`: the descriptor that failed). What PanIsoGuard
adds is evidence that filter does not read (the long-read alignments, the sample's genome,
other callers), a record for every isoform and junction including the ones it keeps, and
explicit abstention.

## Fixed along the way

The first run of this comparison exposed a projection bug: `PARTIAL` short-read support
(some but not all novel junctions corroborated) was promoted to `NOVEL_PROBABLE`.
Those were exactly PanIsoGuard's extra NNC false positives (oracle run: 6 vs 3 for the
short-read rule; 3 vs 3 after the fix). Since 0.0.4, `PARTIAL` to `UNCONFIRMED`.

## Caveats

- Single simulated truth set (chr22, PBSIM3 HiFi, FLAIR). Simulated short reads are clean
  (no intron retention, pre-mRNA, or mapping-hard regions), so `allSJ3` may look better
  here than on real data.
- The BAM axis thresholds are HiFi-calibrated and over-fire on ONT
  ([../gm12878_realdata](../gm12878_realdata)).

## Reproduce

```bash
bash ../sqanti_sim/run.sh     # the truth set (once)
bash run.sh                   # env: SQSIM_WORK, FULL_GTF, GENOME; MC= and CHAIN= add IsoQuant to the count baselines
```

## Per-class precision (`per_class.py`)

The same truth, split by PanIsoGuard class (1 M simulated pairs; `pig` = no BAM, `pigbam` = with
the BAM). The classes are not an ordered scale: without the BAM, `UNRESOLVED` (mostly NIC
isoforms with no novel junction to test) is more precise than `UNCONFIRMED` at every depth
(250 k, 1 M, 4 M pairs and the oracle give the same order).

| class | genuine | false | precision (no BAM) | genuine | false | precision (BAM) |
|---|---:|---:|---:|---:|---:|---:|
| NOVEL_CONFIRMED | 357 | 3 | 0.992 | 351 | 3 | 0.992 |
| NOVEL_PROBABLE | 41 | 1 | 0.976 | 198 | 1 | 0.995 |
| KNOWN_FRAGMENT | n/a | n/a | n/a | 153 | 11 | 0.933 |
| UNRESOLVED | 160 | 7 | 0.958 | 0 | 6 | 0.000 |
| UNCONFIRMED | 169 | 61 | 0.735 | 23 | 36 | 0.390 |
| ARTIFACT | 3 | 68 | 0.042 | 5 | 83 | 0.057 |

With the BAM (0.0.7), the genuine `UNRESOLVED` NIC isoforms move to `NOVEL_PROBABLE` through
whole-chain read support (151 of the 198), the ISM isoforms carried end to end move to
`KNOWN_FRAGMENT` (153 of the 154 genuine and 11 of the 13 false: the simulator does not model
intra-priming, so the 3' sign cannot separate them here), and `UNRESOLVED` keeps the 6 false
ones. Without the BAM `UNCONFIRMED` is two populations: ISM pass-through (154 / 13, 0.92) and
novel isoforms with weak support (15 / 48, 0.24); with the BAM what remains is the weak-support
novel set (23 / 36, 0.39), below the 0.83 base rate. Numbers from the 0.1.1 binary (ruleset
`builtin-0.0.8`); `per_class_v011.txt` of `run.sh`'s work dir has every depth.
