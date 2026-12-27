# The PanIsoGuard decision engine

This document describes the adjudication logic, the methodological contribution.
It is intentionally readable so any verdict can be audited without reading C++:
all thresholds live in [`config/rules.default.toml`](../config/rules.default.toml)
and the engine emits a per-isoform `rule_trace`.

## Framing constraints (non-negotiable)

- PanIsoGuard reports **orthogonal attribution + confidence + provenance**.
- It never claims to beat the SQANTI3 random-forest filter or FLAIR2; the
  head-to-head is in [benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h).
- With `--classification`, it **does not recompute SQANTI3 QC descriptors** (TSS/TTS, ORF/NMD,
  polyA/splice motif): those are consumed as priors, while the verdict rests on independent
  path-level evidence ([relationship_to_sqanti3.md](relationship_to_sqanti3.md)). With
  `--no-sqanti3`, it derives `structural_category` (and, with `--reference`, `all_canonical`
  and `perc_A_downstream_TTS`) using SQANTI3's definitions, leaving `RTS_stage` and
  `polyA_motif_found` unevaluable.
- Validation uses **public + simulated** data (SQANTI-SIM; HG002/HPRC; LRGASP). A
  clinical cohort is at most a real-world demo / engineering scale test, never the
  source of mechanistic ground truth.

## Two-axis evidence space

Each *novel* isoform (SQANTI `novel_in_catalog` / `novel_not_in_catalog`) is scored
on two axes; the binned pair is projected to one confidence class.

- **Axis A, novelty support** (from short-read `SJ.tab` corroboration of the
  isoform's novel junctions): `SUPPORTED` / `PARTIAL` / `UNSUPPORTED`, or `UNKNOWN`
  when the axis is not evaluable. `UNSUPPORTED` (0 of N novel junctions corroborated)
  counts as evidence *against* only when the locus is covered: if none of the isoform's
  known junctions has short-read support either, or no short-read junction splices
  anywhere within the isoform's span (same strand or unstranded), the sample is too
  shallow there and the support stays `UNKNOWN` (reason `no_coverage`). The span test is
  what an isoform whose junctions are all novel is gauged by; an `SJ.tab` with no
  junctions at all leaves the axis not evaluable rather than marking every junction
  unsupported. When short-read
  corroboration is `UNKNOWN`, multi-caller consensus (`--caller-support`, from a
  `panisoguard combine` matrix) can stand in as a *weaker, methodological* form of
  support: a novel chain independently recovered by ≥ `consensus_min_callers` callers
  is corroborated, but only enough to reach `NOVEL_PROBABLE`, never `NOVEL_CONFIRMED`
  (caller agreement is not orthogonal experimental evidence).
- **Axis B, artifact mechanism**: `none` / `mapping_or_repeat` / `noncanonical` /
  `rt_switch` / `degradation` / `variant_created`. An axis whose input is absent is
  `not_evaluable`, a soft-skip, never silently counted for or against.

## Evidence axes and where they come from

| Mechanism | Source | Evaluable when |
|-----------|--------|----------------|
| short-read support | STAR `SJ.tab` exact junction match (strand-aware) vs the reference catalog | `--sj-tab` + `--ref-gtf` |
| mapping_or_repeat | BAM reads spanning the junction; the **low-MAPQ / supplementary / indel-near** fractions gate this mechanism (> 0.5 each), taken only over novel junctions with ≥ `min_spanning` (3) reads: with one or two reads a single indel is a fraction of 1.0, and 45 % of HG03516's mapping-artifact calls rested on < 3 reads before 0.0.6. The indel-near fraction is taken in excess of its background: for each spanning read, the chance of an indel inside the two windows at the read's own indel rate (1 - exp(-rate × 4 × window)), averaged (since ruleset 0.0.7; the junction table reports the raw fraction and the background). `--platform ont`, which turns the indel-near gate off, is deprecated and removed in 0.2: with the excess the gate does not fire on ONT reads by chemistry (GM12878, the chr22 ONT re-simulation), so the two presets give the same verdicts. A read whose aligner wrote the transcript strand (STAR/HISAT2 `XS:A`, minimap2 `ts:A`) counts only for junctions and chains on that strand; untagged reads count for either. | `--bam` |
| noncanonical / rt_switch | SQANTI3 priors `all_canonical` / `RTS_stage`; `noncanonical` also when a novel junction is canonical on the reference but non-canonical on every haplotype of the sample (`evidence.n_novel_jx_variant_disrupted`, reason suffix `;haplotype_disrupted`; needs `wgs`/`external` haplotype provenance) | always (from classification); the haplotype form with `--reference-haplotype` or `--haplotype-vcf` |
| degradation (intra-priming) | SQANTI3 `perc_A_downstream_TTS ≥ 60` and no polyA motif upstream of the 3' end (`polyA_motif_found`, present when SQANTI3 ran with `--polyA_motif_list`; without it perc_A alone decides and `provenance.log` says so). On HG03516, 70-80 % of perc_A-flagged ends lack any of the 12 polyA hexamers (clean ends: 11-17 %), so the sign is real, but the 20-30 % with a motif are kept | always; the motif column when supplied |
| variant_created | the sample's haplotypes against the reference at each novel junction: a canonical splice motif the reference lacks (a substitution, insertion or deletion at the motif), a deletion equal to the intron, or junction reads that fit a haplotype's own sequence without a gap | `--reference` + `--reference-haplotype` (substitutions) or `--haplotype-vcf`; the read comparison with `--haplotype-vcf` and `--bam` |
| the haplotype of the junction reads | the reads that use a junction explained on some haplotypes only, assigned by the sample's other heterozygous sites (`read_phase` in the junction table); reads of a haplotype that does not explain it take the explanation away | `--bam` with either haplotype input |
| caller consensus | a `panisoguard combine` matrix: how many independent callers recovered the isoform's intron chain (`n_callers`) | `--caller-support` |

## Mechanism priority and its rationale

When several mechanisms fire, one is reported as `primary_mechanism`; the order is
**mapping > noncanonical > rt_switch > degradation** (and the variant rescue, below,
preempts all of them). Rationale: **alignment reliability is the most upstream
concern**: if the spanning reads do not map confidently, the junction may be a
mapping artifact and downstream motif/QC signals are moot; non-canonical motif is the
next strongest structural signal; RT-switching and intra-priming degradation are
softer biochemical signals. Only the first-matching mechanism is reported, both as
`primary_mechanism` and in `rule_trace` (the check stops at the first match); the other
flags stay visible in the `evidence` block of `attribution.jsonl`.

## Projection to confidence classes (7 reachable)

1. **Reference-bias rescue (highest priority).** A novel-vs-linear-reference
   junction explained by reference bias is `REFERENCE_BIAS`, via either:
   - *Pangenome axis* (`--pangenome-junctions`): all of the isoform's novel
     junctions are realizable on a pangenome graph haplotype path (mechanism
     `population_known`), consistent with reference bias, not proof the splice is
     used. Independent only if the junction set is from population assemblies, which
     PanIsoGuard cannot verify, so it is gated by the same circularity firewall
     as the variant axis: `--pangenome-provenance population`/`external` promote,
     while `sample_derived`/`unknown` (the default) are held `UNRESOLVED`. Checked on
     real HPRC v1.1 chr22 graph junctions (GATE-1; see
     [benchmark/pangenome](../benchmark/pangenome)). The junction set may come from
     `panisoguard realign`, which aligns the sample's reads to other people's genomes: the
     genomes are independent of the sample, so its provenance is `population`.
   - *Variant axis* (`--reference-haplotype`, `--haplotype-vcf`): a haplotype of the sample
     explains the junction. Either the junction is non-canonical on the reference but
     canonical on the haplotype (a substitution, or with a VCF an insertion or deletion,
     at the motif; reason `haplotype_variant`), or the haplotype carries a deletion equal to
     the intron, so its reads lack those bases without a splice (VCF only; reason
     `haplotype_deletion`), or the junction's reads fit the haplotype's own sequence without a
     gap, and better than with the junction's gap: an insertion or deletion nearby that is not
     equal to the junction holds them (VCF with `--bam`; reason `haplotype_unspliced`; the test is
     in [input formats](input_formats.md#junction-reads-against-a-haplotypes-sequence---bam-with---haplotype-vcf)).
     Mechanism `variant_created` in every case.
     **Circularity firewall:** if the haplotype provenance is
     RNA-derived/unknown this is *not* independent evidence, so it is held
     `UNRESOLVED` with `circularity_flag=true` and never promoted; only
     `wgs`/`external` provenance promotes. A splice dinucleotide that contains an N, a
     junction of unknown strand, or a haplotype whose contig cannot be read is *not
     evaluable*: `created` needs one readable canonical haplotype, while `disrupted`
     and `none` are statements about every haplotype and need every haplotype readable.
     With `--haplotype-vcf` whatever the file leaves open is unknown (not evaluable, never
     reference): a missing or undefined allele, a REF that is not the reference, two records
     that disagree on one base, an allele without a sequence. Heterozygous records are linked
     only inside one phase set (`PS`): when what a haplotype carries at a junction depends
     on how two unlinked groups of records lie to each other, the motif is not evaluable on
     any haplotype (`unlinked` in the junction table; for the junction reads' fit, the
     reads place such groups, as they lie under them), and a rescue of two or more
     explained junctions that rest on heterozygous alleles needs those alleles in one phase
     set; unphased alleles or different sets do not establish a common haplotype, so the
     call is held (`haplotype_phase_unknown`). In every case the call is the same whichever
     haplotype index the alleles are written on and however an indel is placed in a repeat
     ([input formats](input_formats.md#sample-vcfbcf---haplotype-vcf-optional-repeatable);
     CTest `integration_vcf_random_invariance`).

   Independent evidence on either axis promotes. A circular-risk rescue holds the call only
   when neither axis offers an independent one (so an unknown-provenance pangenome file
   does not block a rescue by the sample's WGS haplotypes, and the other way round).

   Both rescues need all of the isoform's novel junctions explained, **by one
   haplotype or one graph path**: a transcript is one molecule from one allele, so
   junction 1 fixed on haplotype A plus junction 2 fixed on haplotype B explains
   nothing. The adjudicator intersects the per-junction haplotype sets
   (`evidence.haplotype_consistent`); when every junction is explained but the
   intersection is empty the call is held `UNRESOLVED` with reason
   `haplotype_inconsistent`. The pangenome file may list the path ids per junction
   (optional 6th column); the rows that list them must share one path
   (`evidence.pangenome_path_consistent`, reason `path_inconsistent`). A row without ids
   cannot confirm a path, but it cannot hide a contradiction between rows that have them;
   only when no row lists ids does the rescue rest on the counts alone
   (`pangenome_path_consistent = null`). `evidence.pangenome_path_complete` says whether
   every supporting junction listed its ids, so "consistent" can be told from "all on one
   path". The
   per-junction count is in `evidence.n_novel_jx_variant_created` /
   `n_novel_jx_variant_deleted` / `n_novel_jx_variant_unspliced` / `n_novel_jx_pangenome`. A rescue is not blocked by a BAM mapping sign (that blocked
   a correct rescue in [benchmark/refbias_phasing](../benchmark/refbias_phasing)), but
   the sign is appended to the reason (`haplotype_variant;mapping_sign`) so the call
   can be reviewed. Without `--bam` the rescue is allele-agnostic: a haplotype that explains
   the junction suffices, and the reads may come from the other one. With `--bam` the reads
   that use a junction explained on some haplotypes only are assigned to a haplotype by the
   sample's other heterozygous sites; when at least `phase_min_reads` (3) are assigned and
   none of them to a haplotype that explains the junction, it is not counted as explained
   (`evidence.n_novel_jx_read_phase_contradicted`, `read_phase` in the junction table), and
   the isoform goes on to the grid below
   ([benchmark/refbias_phasing](../benchmark/refbias_phasing),
   [benchmark/refbias_3way](../benchmark/refbias_3way)).
2. Otherwise project (Axis A × Axis B):
   - `SUPPORTED`, mechanism `none`: `NOVEL_CONFIRMED`
   - `SUPPORTED`, a mechanism: `NOVEL_PROBABLE`
   - `PARTIAL`, any mechanism: `UNCONFIRMED` (an uncorroborated novel junction leaves the
     chain unconfirmed; before 0.0.4 `PARTIAL × none` promoted to `NOVEL_PROBABLE`,
     which produced false positives; see
     [benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h))
   - `UNSUPPORTED`, mechanism `none`: `UNCONFIRMED`
   - `UNSUPPORTED`, a mechanism: `ARTIFACT`
   - `UNKNOWN` support: `UNRESOLVED`, except:
     - `UNKNOWN`, strong mapping artifact: `UNCONFIRMED` (reason
       `mapping_without_short_reads`): the mapping sign preempts consensus and whole-chain
       support, but without short reads it holds the call instead of rejecting it. Before
       ruleset 0.0.5 this cell was `ARTIFACT`; on SQANTI-SIM 11 of the 31 isoforms it
       rejected were genuine, and on real ONT data the HiFi-calibrated gate fires on most
       junctions; and
     - `UNKNOWN`, caller consensus (≥ `consensus_min_callers`, no mapping artifact):
       `NOVEL_PROBABLE` (mechanism `none`, or an RT-switch sign, noted as
       `caller_consensus;rt_switch_sign`) or `UNCONFIRMED` (`noncanonical` or
       `degradation`, reason `consensus_with_<mechanism>`). Multi-caller agreement corroborates the chain methodologically
       when the short-read axis is silent; a strong mapping artifact still preempts
       it. It applies only to a chain that was examined: if the caller's chain did
       not join (`caller_chain_absent`) or no `--ref-gtf` was given, the count is
       reported in `evidence.n_callers` but the call stays `UNRESOLVED`. The matrix
       is joined by intron-chain fingerprint (the `fingerprint` column `combine`
       writes since 0.0.6), not by native id, because two callers may reuse one name
       for different chains.
     - `UNKNOWN`, whole-chain long-read support (≥ `chain_min_full_reads`, no mapping
       artifact, no consensus): `NOVEL_PROBABLE` (mechanism `none`, or an RT-switch sign,
       `chain_support;rt_switch_sign`) or `UNCONFIRMED` (`noncanonical` or `degradation`,
       `chain_support_with_<mechanism>`), since 0.0.7. The RT-switch sign stopped demoting
       methodological support in ruleset 0.0.5: on SQANTI-SIM every isoform it held was
       genuine (26 / 0 with short reads, 57 / 0 without), and SQANTI3's `RTS_stage` is TRUE
       on 12-18 % of LRGASP's experimentally validated isoforms that IsoQuant reconstructed,
       known ones included (what the choice moves per dataset:
       [benchmark/rts_sensitivity](../benchmark/rts_sensitivity)). The intra-priming sign still
       holds: the simulator does not model it (4 / 0 there says nothing), and on real Iso-Seq
       it marks 2,000-3,000 chain-supported isoforms per sample that SQANTI3's filter also
       rejects ([benchmark/refbias_3way](../benchmark/refbias_3way)). With `--bam`, the adjudicator counts the
       primary reads whose alignment carries the isoform's entire intron chain
       (`evidence.chain_n_full_reads`; `chain_n_partial_reads` are shorter reads
       consistent with it). These are the caller's own reads, so like consensus it is
       methodological support and never reaches `NOVEL_CONFIRMED`; it never overrides a
       short-read verdict (`UNSUPPORTED`, `PARTIAL`). On SQANTI-SIM chr22 it lifts
       151 genuine and 0 false FLAIR isoforms with 1 M short-read pairs (546 / 4 without), but the false
       chains of Bambu, ESPRESSO and TALON are read-supported too (alignment-level
       artifacts), so it separates caller-level from alignment-level false chains only
       ([benchmark/chain_support](../benchmark/chain_support)). Coordinates are exact: on
       real ONT direct-RNA 94.5 % of splice sites among near-matching reads are exact and a
       ± 5 bp tolerance would add 7 % of chains, so none is shipped
       ([benchmark/gm12878_realdata](../benchmark/gm12878_realdata) section 4). With
       `--validation-bam` (libraries the caller did not see, one option per library; each is
       counted on its own and one must reach the threshold alone) the reads are counted
       there instead; the evidence is then independent (`evidence.chain_independent`,
       reason `chain_support;independent_library`), but the class is still `PROBABLE`. On
       LRGASP WTC11, with the other platform's library as the independent one, 13 of 17
       (PacBio to ONT) and 14 of 16 (ONT to PacBio) validated novel isoforms are carried by
       ≥ 3 independent reads (the misses have 0-2), and within genes the other library
       covers the novel lifts reproduce like known transcripts; but a second library attests
       expression, not correct splicing, so the evidence is recorded rather than promoted ([benchmark/lrgasp_wtc11](../benchmark/lrgasp_wtc11)).
       Same chain+catalog requirement as consensus.
       `panisoguard decoys` measures the lift's false-fire rate on a user's own BAM: it
       recombines each gene's annotated transcripts at a shared intron into
       novel-in-catalog chains and reports the fraction that ≥ `chain_min_full_reads` reads
       carry end to end (an upper bound; some decoys are real, unannotated isoforms).
       `evidence.chain_n_spanning_reads` is the depth the chain is seen at (reads at its
       first donor that reach past its last intron). With `--validation-bam` one library
       speaks for the chain, with its counts and its depth: the one with the most
       whole-chain reads, among equals the one with more partial reads, then the one with
       the smaller depth, whatever the order of the options. `[axis_chain] min_fraction` can
       ask that the whole-chain reads be a share of the depth; it is 0 by default, because
       amplicon-validated chains go down to 0.2 % of the spanning reads while unvalidated
       ones that reach three reads sit higher
       ([benchmark/chain_support](../benchmark/chain_support), "Depth").
- Pass-through: `full-splice_match` is `KNOWN`; `incomplete-splice_match` is
  `KNOWN_FRAGMENT` (verdict `known_fragment`, reason `ism_chain_support`) when
  ≥ `chain_min_full_reads` long reads carry its whole intron chain and the 3' end shows
  no intra-priming sign (an RTS sign is noted, `;rts_sign`), since ruleset 0.0.5;
  otherwise `UNCONFIRMED` (a truncated known transcript; the intra-priming / RTS sign is
  reported in the reason, `ism_intrapriming` / `ism_rts`, but does not change the class,
  because the splice structure is known and only the 3' end is unreliable); non-targeted
  categories (genic, antisense, fusion, intergenic, genic_intron) are `UNRESOLVED` with
  verdict `not_adjudicated`.

## `verdict` and `verdict_reason` (since 0.0.6)

The class is the detailed label; two more columns give the user's decision unit and the
one rule that decided it:

| `verdict` | classes | meaning |
|---|---|---|
| `known` | KNOWN | matches a known transcript |
| `known_fragment` | KNOWN_FRAGMENT | a truncated known transcript whose whole intron chain the long reads carry (since ruleset 0.0.5); a known structure, not a novel isoform |
| `confirmed` | NOVEL_CONFIRMED, NOVEL_PROBABLE | keep (PROBABLE via `caller_consensus` or `chain_support` is methodological, not experimental, support) |
| `reference_bias` | REFERENCE_BIAS | genomic evidence supports a reference-bias explanation; this does not independently confirm the full isoform or establish the sample's genotype from a population path |
| `unconfirmed` | UNCONFIRMED, UNRESOLVED | review |
| `artifact` | ARTIFACT | discard |
| `not_adjudicated` | UNRESOLVED | a SQANTI3 category PanIsoGuard does not judge |

`verdict_reason` codes: `full_splice_match`, `ism`, `ism_intrapriming`, `ism_rts`,
`ism_chain_support[;rts_sign]`,
`category_<category>`, `pangenome_path`, `haplotype_variant`, `haplotype_deletion`,
`haplotype_unspliced` (the kinds that explain an isoform's junctions joined in that order, as in
`haplotype_variant;haplotype_deletion`; each also with `;mapping_sign`), `haplotype_phase_unknown`,
`firewall_held`, `haplotype_inconsistent`, `path_inconsistent`, `all_junctions_supported`
(a `noncanonical` reason carries `;haplotype_disrupted` when the sign came from the
haplotypes rather than SQANTI3),
`supported_with_<mechanism>`,
`partial_support[_with_<mechanism>]`, `unsupported_no_sign`, `unsupported_<mechanism>`,
`mapping_without_short_reads`, `caller_consensus[;rt_switch_sign]`,
`consensus_with_<mechanism>`, `chain_support[;rt_switch_sign]`,
`chain_support_with_<mechanism>` (each `;independent_library` with `--validation-bam`), and the
`UNKNOWN`-support reasons `no_short_reads`, `no_coverage`, `no_novel_junction`,
`caller_chain_absent`. The classes are not an ordered scale: on SQANTI-SIM truth
`UNRESOLVED` (mostly NIC with no novel junction to test) has precision 0.96 while
`UNCONFIRMED` novel isoforms have 0.36-0.56 (see
[benchmark/sqanti3_filter_h2h](../benchmark/sqanti3_filter_h2h), `per_class.py`).

**`ARTIFACT` semantics (read carefully).** `ARTIFACT` denotes *(UNSUPPORTED × any
mechanism)*: short reads were checked at a covered locus, none supports the novel
junction, and an artifact sign is present, i.e. a **combined confidence × mechanism**
signal, not a standalone claim that the call is spurious. Since ruleset 0.0.5 no
isoform is `ARTIFACT` without short reads (the mapping sign alone holds it
`UNCONFIRMED`). A novel isoform with an unusual motif but no short-read backing lands
here; users should cross-check `ARTIFACT` calls against the original reads before hard
filtering.

**NIC behaviour.** A `novel_in_catalog` isoform's novel junction is a *novel pairing
of known splice sites*, i.e. a novel intron not present in the catalog, so it IS
counted as a novel junction and does receive short-read / BAM / variant evaluation
(it is not auto-`UNRESOLVED`). The residual `UNRESOLVED` set is non-targeted categories
plus isoforms whose every junction is an already-known intron (no novel junction to
evaluate). `rule_trace` and `verdict_reason` record which `UNKNOWN` reason applies
(`caller_chain_absent` / `no_short_reads` / `no_novel_junction` / `no_coverage`).

## Provenance and circularity

Every reclassification records its driving axis and (for the variant axis) a
provenance/circularity flag. A verdict resting solely on variants derived from the
same RNA reads being adjudicated is flagged (`circularity_flag = true`) and is not
promoted to a hard class. `provenance.log` reports which axes were evaluable.

## Evidence gates

- **GATE-0**: the variant-injection proof-of-concept (does a variant create/destroy
  a canonical GT-AG?) is verified deterministically at the motif level
  (`tests/unit/variant_motif_test.cpp`; see [benchmark/variant_inject](../benchmark/variant_inject)).
- **GATE-1 (met)**: the pangenome reference is the **HPRC v1.1 Minigraph-Cactus
  GRCh38** graph, with HG002/NA24385 confirmed out-of-graph (absent from the 47
  assembly samples, so non-circular). On chr22, `vg deconstruct` gives population deletions, then
  graph-supported junctions: the rescue produces **0 false rescues** on real FLAIR novel
  junctions, fires correctly when a novel intron is a real population deletion
  (population provenance), and is held by the circularity firewall under
  circular-risk provenance; see [benchmark/pangenome](../benchmark/pangenome) and
  [benchmark/results/pangenome](../benchmark/results/pangenome).

## Future work

- **In-process pangenome tier**: the pangenome axis consumes graph-supported junctions
  pre-extracted with vg/rpvg (`--pangenome-junctions`) and emits `REFERENCE_BIAS`
  (mechanism `population_known`); traversing a GBZ graph in-process is not implemented.
- **Table-driven projection**: move the (Axis A × Axis B) grid fully into the TOML.
- **SQANTI RF concordance**: optionally annotate `rule_trace` with agreement vs the
  SQANTI3 `filter_result`, reinforcing the orthogonal-attribution framing.
- **Variant-disrupted junctions as a rescue-side signal**: since 0.0.7 a motif that is
  canonical on the reference only is a `noncanonical` sign (below); whether such
  junctions should also block a `KNOWN` pass-through is not decided.
