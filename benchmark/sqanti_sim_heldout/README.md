# sqanti_sim_heldout: the chr22 protocol on chromosomes it never saw

PanIsoGuard's thresholds (whole-chain reads ≥ 3, the mapping gates, the support axis) were set on
the SQANTI-SIM chr22 truth set of [../sqanti_sim](../sqanti_sim) and compared there against the
SQANTI3 filters and a one-line short-read rule ([../sqanti3_filter_h2h](../sqanti3_filter_h2h)).
This protocol repeats both, unchanged, on other chromosomes of GENCODE v49 with nothing re-tuned:
the same SQANTI-SIM design (`equal`, 1,500 deleted transcripts: 300 NIC, 300 NNC, 200 ISM; 100,000
PBSIM3 reads; design seed 1; read-simulation seed 93 on chr19 and 217 on chr20, the ones SQANTI-SIM
drew for the tracked runs and `run.sh` now passes), FLAIR, SQANTI3 6.0.1, and the two short-read settings of the main text
(none; 1 M wgsim pairs through STAR 2-pass). Scoring and bootstrap CIs are imported from the chr22
head-to-head so the numbers are directly comparable.

```
bash run.sh chr20          # -> $BENCH/pig_sqantisim_chr20/{work,h2h} (env: GENOME, FULL_GTF)
bash run.sh chr19
emit_heldout.py chr20=$BENCH/pig_sqantisim_chr20 chr19=$BENCH/pig_sqantisim_chr19 \
    --emit-metrics ../results/sqanti_sim_heldout/metrics.json
```

Envelope: `benchmark/results/sqanti_sim_heldout/metrics.json`.

## ISM and NIC+NNC apart

As on chr22 ([../sqanti3_filter_h2h](../sqanti3_filter_h2h#ism-and-nicnnc-apart)), the ISMs are
`KNOWN_FRAGMENT` at the base rate (chr20: 135 genuine / 5 false of 147; chr19: 168 / 9 of 184) and
take no novel call. On NIC+NNC alone (block `by_category`):

| NIC+NNC | chr20 (695, 594 genuine) | chr19 (705, 596 genuine) |
|---|---|---|
| none: SQ3rules, P / R / AUPRC | 0.953 / 0.882 / 0.941 | 0.936 / 0.864 / 0.924 |
| none: PIG+bam, P / R / AUPRC | 0.985 / 0.988 / 0.983 | 0.986 / 0.977 / 0.983 |
| 1 M: allSJ3, P / R / AUPRC; decided, wrong | 0.986 / 0.949 / 0.979; 100 %, 5.5 % | 0.990 / 0.970 / 0.985; 100 %, 3.4 % |
| 1 M: allSJ3 holding what it would reject; decided, wrong | 82.3 %, 1.4 % | 82.8 %, 1.0 % |
| 1 M: SRcount, AUPRC | 0.984 | 0.984 |
| 1 M: PIG+bam, P / R / AUPRC; decided, wrong | 0.986 / 0.976 / 0.988; 93.7 %, 1.2 % | 0.988 / 0.968 / 0.988; 92.2 %, 1.2 % |
| 1 M: AUPRC difference PIG+bam - SRcount, 95 % CI | [-0.003, +0.010] | [-0.003, +0.011] |
| 1 M: AUPRC difference PIG+bam - allSJ3, 95 % CI | [+0.004, +0.015] | [-0.002, +0.008] |
| 1 M: risk difference PIG+bam - allSJ3 holding, 95 % CI | [-0.003, -0.001] | [-0.001, +0.007] |

On all non-FSM isoforms at 1 M pairs the verdict ties `min_cov` as a ranking (chr20 0.979 against
0.979, [-0.010, +0.012]; chr19 [-0.010, +0.018]). On chr19 the one-line rule is level with the
verdict on NIC+NNC (precision 0.990 / recall 0.970 against 0.988 / 0.968).
