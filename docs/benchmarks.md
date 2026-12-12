# Benchmarks and limitations

[Back to the README](../README.md#benchmark--limitations).

## When to use PanIsoGuard

Use PanIsoGuard to inspect the evidence and reasoning behind novel-isoform verdicts,
including possible reference bias and candidates held for review. The comparisons below
show the precision-recall trade-offs under each tested input configuration.

- **You ran more than one caller** (FLAIR, IsoQuant, Bambu, ESPRESSO, TALON and others) and they
  disagree about the novel isoforms. PanIsoGuard matches isoforms across callers by their
  intron chains and records how many callers found each one. On the five-caller chr22 simulation, novel chains unique to one
  caller have much lower precision than consensus chains under the tested matching rules ([benchmark/multicaller](../benchmark/multicaller)).
- **You want a clear class and reason for each novel isoform**, not just a filtered GTF. Each
  isoform gets one of 8 classes and a `rule_trace` that scripts can read. You can keep `NOVEL_CONFIRMED` and `NOVEL_PROBABLE` and
  review the rest, instead of looking at reads one by one.
- **You have the sample's haplotypes or a pangenome** and want to investigate possible
  *reference bias*: splice motifs made canonical by sample variants, deletions in the sample
  that a reference pipeline reports as introns, or junctions supported by population paths.
  Population support does not establish the sample's genotype or expression. A provenance gate
  prevents RNA-derived or unknown-source genomic inputs from providing an independent rescue
  explanation. Against a full personalized-genome re-analysis of the same reads (HG03516 and
  HG02717, [benchmark/refbias_3way](../benchmark/refbias_3way)), with the assembly's variant
  calls given as VCFs, 389 of 401 and 235 of 244 junctions PanIsoGuard attributes to the
  genome are confirmed on the person's assembly (precision 0.97 and 0.96). That is 71 % and
  73 % of the junctions the assembly accounts for: 33 of 35 and 41 of 43 made canonical by a
  variant at the splice site, 221 and 130 that equal a deletion in the person, and 134 and 64
  whose reads fit one of the person's haplotypes without a gap. One run takes 4-6 minutes
  instead of the 7-11 hours of the personalized pipeline. With the 1000 Genomes short-read
  calls of the same two people, an input that does not come from the assembly, 148 of 156 and
  110 of 116 called junctions are confirmed (0.95) and 27 % and 34 % of the assembly's are
  found: nearly all the splice-site junctions (31 of 35, 38 of 43) and about a quarter of the
  junctions where the person's genome has no intron, most of which have no insertion or
  deletion in a short-read call set; with the phase removed from that call set, 140 of 149 and
  107 of 114. A third individual of another ancestry (HG00621, East Asian; the first two are
  West African) gives the same picture: 167 of 173 confirmed with the assembly's calls (73 %
  of the assembly's found) and 79 of 85 with its short-read calls (35 %). Consensus FASTAs
  carry substitutions only and reach the splice-site SNV class alone (31 of 32, 37 of 39 and
  35 of 36 on an SNV-personalized genome). As isoform verdicts fewer are recovered, because a
  verdict needs every novel junction of the isoform explained (206, 136 and 114 isoforms). The
  reads that use a splice-site junction explained on one haplotype come from that haplotype at
  35 of 36 testable junctions ([benchmark/refbias_phasing](../benchmark/refbias_phasing));
  `adjudicate --bam` makes the same check per junction of every kind and does not count a
  contradicted one. Homozygous junctions cannot be checked this way. A junction that an indel
  or structural variant moves to another position it does not see.

PanIsoGuard evaluates existing caller output. It can consume SQANTI3's QC results or compute
structural categories, splice motifs and downstream A content with `--no-sqanti3`; that mode
does not evaluate SQANTI3's RT-switch flag. See the
[SQANTI3 comparison](relationship_to_sqanti3.md) and the
[comparison with merge tools](relationship_to_merge_tools.md) for the scope of each tool.

## How it compares

Test data: simulated reads with known answers (SQANTI-SIM on GENCODE v49 chr22, FLAIR +
SQANTI3), 870 isoforms that do not fully match a known transcript (730 real, 140 false). All
methods got the same inputs. "1M" means 1 million simulated Illumina read pairs aligned with
STAR. AUPRC measures how well a method ranks real isoforms above false ones (1 is perfect).
Full tables, bootstrap confidence intervals and caveats are in
[benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h).

| short reads | method | precision | recall | F1 | AUPRC |
|---|---|---:|---:|---:|---:|
| none | SQANTI3 rules filter | 0.918 | 0.886 | 0.902 | 0.909 |
| none | PanIsoGuard | n/a (0 calls) | 0.000 | n/a | 0.824 |
| none | PanIsoGuard + BAM | 0.993 | 0.748 | 0.853 | 0.953 |
| 1M | SQANTI3 rules filter | 0.918 | 0.890 | 0.904 | 0.909 |
| 1M | Every junction ≥ 3 short reads | 0.976 | 0.945 | 0.960 | 0.968 |
| 1M | PanIsoGuard | 0.990 | 0.545 | 0.703 | 0.970 |
| 1M | PanIsoGuard + BAM | 0.993 | 0.752 | 0.856 | 0.975 |

- In this comparison, PanIsoGuard is the most precise, but it keeps fewer of the real isoforms (lower recall).
  With short reads alone it holds back on NIC isoforms that only combine known junctions
  (there is no new junction to confirm) and on ISM isoforms. With the BAM (0.0.7), NIC
  isoforms whose whole intron chain is carried by at least 3 long reads are kept as
  `NOVEL_PROBABLE`; that is the recall difference between the last two rows (151 real
  isoforms gained, 0 false).
- For ranking (AUPRC) it ties the one-line short-read rule, with or without the BAM
  (every difference is within the bootstrap interval).
- Without short reads it confirms nothing unless you give it the BAM or caller agreement.
  With the BAM it keeps 546 of the 730 real isoforms at precision 0.993 and ranks above
  SQANTI3's default rules filter (0.953 vs 0.909); the long reads are the caller's own, so
  these calls are `NOVEL_PROBABLE`, never `NOVEL_CONFIRMED`.
- A read count does as well at ranking. The caller's own count per isoform ranks them at
  0.958, and SQANTI3's rules with `FL ≥ 10` added reach precision 0.950 at recall 0.885. The
  whole-chain evidence differs at the operating point: at three reads the caller's count
  passes all 140 false isoforms and whole-chain reads pass 41, and the verdict passes 4 at
  recall 0.75, where the count passes 19 at recall 0.71 and 20 at 0.80, its two nearest
  thresholds
  ([benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h#is-this-a-read-count-filter-no-short-reads)).
- The same thresholds on two chromosomes they never saw (chr20, chr19) give the same picture:
  without short reads AUPRC 0.962 and 0.957 against 0.946 and 0.928 for SQANTI3's rules filter,
  both bootstrap intervals above zero; with 1 M pairs a tie with the one-line rule
  ([benchmark/sqanti_sim_heldout](../benchmark/sqanti_sim_heldout)).
- The same thresholds on the same chr22 design re-simulated as ONT cDNA (NanoSim) keep the
  ordering: without short reads precision 0.76 against 0.18 for SQANTI3's rules filter (AUPRC
  0.549 vs 0.172), with 1 M pairs 0.88 and a tie with the one-line rule on AUPRC; the `hifi` and
  `ont` presets give the same class to every isoform, because the indel-near sign is read in
  excess of the reads' own indel rate ([benchmark/sqanti_sim_ont](../benchmark/sqanti_sim_ont)).
- On the other callers' output (IsoQuant, Bambu, ESPRESSO, TALON, same alignment, no short
  reads) it raises precision every time, by 0.01-0.02 on IsoQuant, Bambu and ESPRESSO and by
  0.32 on TALON, where SQANTI3's rules filter adds 0.01; +0.30 of that is not calling TALON's
  1,022 incomplete splice matches novel (on its NIC and NNC isoforms, 0.698 to 0.716). It is not
  a substitute for a caller's own read-count filter but stacks on it
  ([benchmark/caller_filters](../benchmark/caller_filters#isms-and-nicnnc-apart)).
- Incomplete splice matches and NIC/NNC isoforms ask different questions. On FLAIR's 700 NIC and
  NNC isoforms it keeps 549 of 576 genuine and 4 of 124 false at 1 M pairs (recall 0.95); the
  recall the overall table does not reach is mostly the 154 genuine incomplete splice matches,
  which are known fragments, not novel calls. Reads that carry a fragment whole do not tell a
  genuine one from a false one, so `--write-kept`, which keeps `known_fragment` by default, keeps
  834 false fragments on TALON's output; leave it out of `--keep-verdicts` for such callers
  ([benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h#ism-and-nicnnc-apart)).
- It decides fewer isoforms and is wrong less often on those it decides: at 1 M pairs with
  the BAM it gives a decisive class to 74 % of the isoforms and 1.4 % of those are wrong;
  the one-line rule decides all of them and 6.6 % are wrong. Most of that gap is the holding
  itself: the same rule, holding what it would reject, decides 81 % with 2.4 % wrong, inside
  the bootstrap interval of PanIsoGuard. Without short reads, at the share PanIsoGuard decides
  (63 %, 0.7 % wrong), the caller's read count is wrong 3.3-3.5 % of the time on FLAIR's
  output and as seldom as the verdict on IsoQuant's
  ([benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h), risk-coverage).
- On real data with experimentally validated isoforms (LRGASP WTC11, PacBio and ONT), none
  of the validated isoforms the caller reconstructed is called an artifact, and without
  short reads the whole-chain reads keep all 17 (PacBio) and 16 (ONT) as
  `NOVEL_PROBABLE`, where SQANTI3's default rules filter discards 2 and 4 of them for its
  RT-switch flag; with the other platform's reads as an independent library
  (`--validation-bam`) 13 of 17 and 14 of 16 are still carried by at least 3 reads
  ([benchmark/lrgasp_wtc11](../benchmark/lrgasp_wtc11)).
- Real-data negative controls are limited: failure of amplicon support does not prove a
  transcript is absent. The 26 amplicon-unsupported LRGASP chains, adjudicated
  as would-be isoforms with no caller in the loop, are lifted to probable 0 times on PacBio and
  3 times on ONT, where 8-60 reads carry them end to end; SQANTI3's rules filter keeps 18 of the
  26 ([benchmark/lrgasp_targets](../benchmark/lrgasp_targets)). Of the 13 novel isoforms
  IsoQuant reports in TUSCO's 46 single-isoform genes, PanIsoGuard lifts 3 to probable and
  SQANTI3's filter keeps 8 ([benchmark/tusco_negatives](../benchmark/tusco_negatives)).

These comparisons support a conservative operating point with explicit abstention.
With short reads, AUPRC is similar to the simple junction-support rule within bootstrap
uncertainty; the benefits include per-call reasoning and genomic reference-bias assessment.

## Validation

[docs/validation.md](validation.md) lists what has been checked and what is planned
(SQANTI-SIM, HG002/HPRC, LRGASP).

**Thresholds.** On SQANTI-SIM (GENCODE v49 chr22), trying a grid of threshold values changes
AUPRC very little (0.970-0.971), and the default is within 0.0001 of the best
([benchmark/results/sqanti_sim/sweep.tsv](../benchmark/results/sqanti_sim/sweep.tsv)); that
grid's short-read junctions come from the truth with 50 reads each, so it tests the
degradation threshold, not the short-read ones. The whole-chain read threshold is flat from 2
to 10 ([benchmark/chain_support](../benchmark/chain_support)).
The same thresholds, untouched, hold on chr20 and chr19
([benchmark/sqanti_sim_heldout](../benchmark/sqanti_sim_heldout)) and on the chr22 design re-simulated
as ONT reads ([benchmark/sqanti_sim_ont](../benchmark/sqanti_sim_ont)).

**Pangenome.** The pangenome reference-bias check was tested on the real HPRC v1.1 chr22 graph
(GATE-1): no false rescues on real FLAIR novel junctions, correct rescues on real population
deletions, and the circularity guard held when the junction file was marked as not independent
([benchmark/pangenome](../benchmark/pangenome)). It has been tested on chr22 only; reading the
graph (GBZ) directly is future work.

The confidence classes are labels, not an ordered scale or probabilities. Their observed
precision depends on which inputs are supplied; see the
[per-class results](usage.md#confidence-classes). Motif-defined rescue counts check the
implementation of the rescue rule, not independent biological accuracy. The
[phasing analysis](../benchmark/refbias_phasing) tests 36 heterozygous junctions from three
individuals, with 35 consistent and one contradicted; homozygous and insufficiently covered
junctions cannot be checked this way. See [validation](validation.md) for the distinction
between implementation checks and independent evidence.

## Runtime & memory

One thread, one `adjudicate` run with the long-read BAM, measured with `/usr/bin/time`
(GENCODE v49 unless noted; version 0.1.1, each run alone with its inputs in the page cache;
read from disk, a genome-wide run takes up to 1.5 times as long). The wall times are from
2026-12-06, before the reads at a chain's first donor were kept for the chains that start
there. Next to that build under the same load, the release took 0.7-1.0 times as long on
four of the `adjudicate` runs and 0.3-0.6 times on two of the `decoys` runs. Peak RAM is the
release's. The VCF row is the `C_vcf` cost in [refbias_3way](../benchmark/refbias_3way),
which includes the reads' fit against each haplotype:

| Data set | Isoforms | BAM | Other inputs | Wall time | Peak RAM |
|---|---:|---:|---|---:|---:|
| SQANTI-SIM chr22, FLAIR | 1,579 | 14 MB | SJ.tab | 0.4 s | 45 MB |
| GM12878 ONT direct RNA, 285 novel chains | 285 | 0.27 GB | | 3 s | 0.53 GB |
| LRGASP WTC11 PacBio, IsoQuant | 78,256 | 3.5 GB | SJ.tab | 2.1 min | 0.61 GB |
| LRGASP WTC11 ONT, IsoQuant | 39,542 | 12.4 GB | SJ.tab | 5.8 min | 0.55 GB |
| HG03516 Kinnex, IsoQuant | 68,011 | 5.1 GB | Two haplotype FASTAs | 3.3 min | 0.57 GB |
| HG03516 Kinnex, IsoQuant | 68,011 | 5.1 GB | Two haploid VCFs (8.0 M records) | 4.2 min | 0.6 GB |
| `decoys` on the same BAMs | 139,003 decoys | | | 1-11 min | 0.53-0.56 GB |

Building the GENCODE v49 catalog takes about 3 s of that; the rest is reading the BAM at each
junction and chain. The callers and the alignment take most of the total time of a study.
The measured adjudication runs in the table used 0.61 GB of peak RAM or less; runtime and memory
on other inputs depend on their size and coverage.
