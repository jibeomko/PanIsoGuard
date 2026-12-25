# Pangenome reference-bias rescue: GATE-1 (real HPRC graph)

Validates the file-based pangenome reference-bias axis on the real
[HPRC v1.1 Minigraph-Cactus GRCh38 graph](https://github.com/human-pangenomics/hpp_pangenome_resources),
satisfying GATE-1 in [../../docs/decision_engine.md](../../docs/decision_engine.md).

## Idea

A population deletion carried on a pangenome haplotype is the genomic form of a
reference-bias "novel intron": an RNA read from a haplotype that carries the deletion,
aligned to the linear reference, spans the deleted span as an apparent novel intron,
though no new splice site exists. So a novel junction that exactly matches a population
deletion is reference bias, not new splicing, and only independent (non-circular)
evidence if it comes from haplotypes *other than the sample being adjudicated*.

## Pipeline

```
HPRC v1.1 MC GRCh38 graph (hprc-v1.1-mc-grch38.gbz)
  -> vg chunk (chr22)  ->  vg deconstruct (GRCh38 chr22 path)  ->  chr22.graph.vcf
  -> derive_junctions.py  (population deletions >= 50 bp -> graph-supported junctions,
                           both strands, n_haplotypes = AC)
  -> panisoguard adjudicate --pangenome-junctions ... --pangenome-provenance population
```

Non-circular by construction: the adjudicated sample is out of the graph;
the HPRC v1.1 graph was built from 44 individuals (88 haplotypes) plus GRCh38 and CHM13, and
HG002/NA24385, HG005 and NA19240 were left out of it for evaluation, so any graph support
comes from *other* population haplotypes.

## Validation (GENCODE v49 chr22; HPRC v1.1 chr22, 1,520 graph junctions)

| Axis | Setup | Result |
|------|-------|--------|
| Specificity | Real FLAIR chr22 isoforms (1,579; 730 genuine-novel) run through the HPRC junctions, provenance `population` | 0 false rescues: no genuine novel junction coincides with a population deletion (0 rescued overall) |
| Sensitivity | constructed isoforms whose novel intron is a real HPRC deletion ([gate1_check.py](gate1_check.py)) | 6/6 rescued `REFERENCE_BIAS` under `population` provenance |
| Circularity firewall | Same isoforms, default `unknown` provenance | 6/6 held `UNRESOLVED` with `circularity_flag=true` (never promoted) |
| Exactness | near-miss (5 bp off) and off-graph control introns | 0 false rescues (exact junction match required) |

So the pangenome axis rescues an apparent novel junction only when it is a real
population deletion realizable on the graph, only when the provenance is declared
independent, and never spuriously on genuine novel junctions.

## Reproduce

```bash
# 1) graph -> deconstruct VCF (heavy; needs vg + the HPRC gbz)
vg chunk -x hprc-v1.1-mc-grch38.gbz -p GRCh38#0#chr22 ... > chr22.vg
vg deconstruct -p GRCh38#0#chr22 chr22.vg > chr22.graph.vcf
# 2) derive graph-supported junctions
python3 derive_junctions.py chr22.graph.vcf chr22.pangenome_junctions.tsv 50
# 3a) specificity on a real chr22 FLAIR set (see ../sqanti_sim)
panisoguard adjudicate --classification flair_classification.txt --isoforms-gtf flair.isoforms.gtf \
  --ref-gtf chr22_modified.gtf --pangenome-junctions chr22.pangenome_junctions.tsv \
  --pangenome-provenance population --out-prefix spec
# 3b) sensitivity + firewall (self-contained on the committed sample)
python3 gate1_check.py /path/to/panisoguard testdata/sample_junctions.tsv
```

`testdata/sample_junctions.tsv` is a 50-junction slice of the real HPRC-derived set
(genomic coordinates only) so `gate1_check.py` runs self-contained (it is also the
`integration_pangenome_gate1` CTest).

## Whole-genome check on real public data (GM12878 + K562)

Extends the GATE-1 check from chr22 to whole-genome on **two independent,
fully public** samples: GM12878 (NA12878) and K562 ONT direct-RNA from ENCODE
(ENCSR368UNC, ENCSR917JIA), each classified with SQANTI3 vs GENCODE v49 and adjudicated
against the whole-genome HPRC v1.1 deletion junctions (distributed with each release since
0.1.0; `vg deconstruct` of all GRCh38
chr1-22/X/Y paths, 71,435 junctions). Both samples are out of the HPRC graph (non-circular).

```text
                       novel isoforms   pangenome false rescues   novel jx within +/-2bp of a deletion
GM12878                    13,017                  0                          0
K562                       62,723                  0                          2  (of 42,301 novel)
combined                   75,740                  0                          2  (of 53,203 novel)
GM12878 BAM mapping axis: no isoform is called a mapping artifact (without short reads a sign
                           holds an isoform UNCONFIRMED, and with ruleset 0.0.7 the indel-near
                           sign does not fire on ONT reads; 390 were ARTIFACT under 0.0.3).
```

No isoform of the 75,740 is rescued, and none of their 53,203 novel junctions matches a
population deletion exactly. Two in K562 lie within 2 bp of a deletion at both ends
(chr17:82,081,902-82,081,960 and chr22:19,136,311-19,136,390, 2 bp longer than the deletion).
Chance does not explain them: moved by 100-5,000 bp at random, the same junctions give 0.03
such pairs on average over 40 draws. They may be deletions the aligner placed a little
differently, which the exact rule does not match. These samples have no truth set, so the zero
is an observation and not an estimate of specificity. Reference bias through population deletions is rare in typical samples, and the
pangenome axis is a check with a low base rate rather than a discovery axis. Recorded in
[../results/pangenome_public](../results/pangenome_public); fully reproducible from
public ENCODE/HPRC inputs (no private data).

## Scope / what remains

Validated for specificity at chr22 (constructed sensitivity/firewall) and
whole-genome scale (two real public samples, GM12878 + K562) on real HPRC v1.1. The
derivation uses graph
deletions (the dominant reference-bias mechanism); insertion/inversion-based
junctions and an in-process graph traversal
remain future work; today the axis consumes the pre-extracted junction file.
