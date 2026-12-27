# Changelog

All notable, user-facing changes. Format follows [Keep a Changelog](https://keepachangelog.com);
this project uses [Semantic Versioning](https://semver.org) (pre-1.0: minor/patch only).

## [Unreleased]

### Added
- `panisoguard realign`: a reference-bias check that needs no DNA of the sample. The reads of each
  novel junction (at most 20) are aligned with minimap2 to phased genomes of other people. Where
  they have no gap, splice at an annotated intron, or splice at a canonical motif the reference
  lacks, the junction goes into a list for `adjudicate --pangenome-junctions`. minimap2 is run as
  a program and is needed for this command only.
- [panel/](panel): the script that downloads the genomes (HPRC Release 2, 50 people to choose
  from; 7 GB for the default four) and a list of 417,080 deletions of 20 bp or more in 172 other
  people, which `realign` looks up by default. Both are installed with the program.
- A 7th column `kind` in the `--pangenome-junctions` file: `created` when the junction is a splice
  on those haplotypes, another word when it is none. `--write-kept` leaves the isoforms of the
  second sort out, as it does for the sample's own deletions. Files without the column work as
  before.

### Changed
- `adjudicate --write-kept` leaves out the `reference_bias` isoforms with a novel intron that is
  no splice in the sample: its genome lacks those bases (`haplotype_deletion`) or holds the reads
  without a gap (`haplotype_unspliced`). They were kept by default since 0.1.1, so introns that
  are deletions went back into the annotation. `--keep-verdicts ...,reference_bias_deletion`
  keeps them. The number left out is on stderr and in the provenance log
  (`kept_reference_bias_deletion_left_out`). Verdicts, classes and rules are unchanged.

## [0.1.2] - 2026-12-13

The program is that of 0.1.1 with another version string: no rule, option or output changed,
and the tracked envelopes keep `tool_version` 0.1.1, the binary that made them. This release
puts the benchmark protocols added or corrected since 0.1.1 into the archive.

### Benchmarks
- [benchmark/wtc11_refbias](benchmark/wtc11_refbias): the variant axis on WTC-11, the LRGASP
  cell line, with the public phased call set of its genome (10x linked reads) and no assembly.
  PacBio: 74 of 7,134 novel junctions are explained and 63 isoforms move to `REFERENCE_BIAS`;
  no call on an LRGASP validation target changes. A run with another person's genotypes is the
  control.
- What a protocol needs to be run again: [benchmark/README.md](benchmark/README.md) lists the
  shared variables and each protocol's script, inputs and conda environments, and
  [benchmark/envs](benchmark/envs) holds one export per environment. The run scripts take
  their inputs from the environment (`BENCH`, `GRCH38`, `REFGTF`, `STAR_IDX`, `CONDA`, `PIG`)
  and stop with the name of a missing one.
- `lrgasp_wtc11/run.sh targets` runs in an empty folder: it fetches Supplementary Data 15 of
  the LRGASP paper, and `sd15.py` writes the two target tables from it.
- `hg03516_refbias/run.sh` prepares HG02717 and HG00621 as well (`SAMPLE=`).
- The SQANTI-SIM read simulation takes a seed (`SIM_SEED`; 93 on chr19 and 217 on chr20, the
  seeds of the tracked runs). The seed of the tracked chr22 reads was not kept.
- The TUSCO gene list is fetched from SQANTI3 6.0.1 and checked by SHA-256; the README had
  pointed at a file that is not in the repository.
- The `sqanti3_filter_h2h` envelope lists the verdicts of each PanIsoGuard run, and
  `collect.py --check` compares every manifest row with its envelope.

### Fixed
- README: on the chr22 truth set 62 isoforms are held and 3 are not adjudicated (it said 65
  held). Its reference-bias and phasing counts follow the 0.1.1 envelopes, and the overview
  grid draws a long-read sign without short reads as held.
- Docs: the HPRC v1.1 graph holds 44 individuals (88 haplotypes) plus GRCh38 and CHM13, not 47
  assemblies, and the junction set is attached to the releases since 0.1.0.
- `refbias_3way`: the junction label of the standard is the class with the most reads, which
  need not be a majority.

## [0.1.1] - 2026-12-11

### Added
- The variant axis reads insertions and deletions. `--haplotype-vcf` applies every allele that
  has a sequence: substitutions, insertions, deletions and other replacements (a symbolic
  `<DEL>` with `END` or `SVLEN` is a deletion). An insertion or deletion is moved towards the
  intron as far as the reference sequence allows, and a haplotype's motif is the two bases next
  to the last exonic base on each side, so the same haplotype gives the same call however an
  indel is placed in a repeat. An insertion that ends up exactly at an exon boundary is intronic
  or exonic according to the junction reads (`--bam`: at least `min_spanning` reads, the
  insertion in at most 20 % or at least 80 % of them); without reads that haplotype's motif is
  not evaluable. The provenance log counts the records used
  (`haplotype_vcf_indels_applied_at_motifs`).
- A junction that equals a deletion the sample carries is reference bias. When a haplotype has
  a deletion equal to the intron (wherever the reference lets the same deletion be written), its
  reads lack those bases without a splice. The junction table says `deleted` (haplotype motif
  `DEL`), the junction counts as explained like a created motif, and the verdict reason is
  `haplotype_deletion` (`n_novel_jx_variant_deleted` in the JSONL,
  `haplotype_vcf_deletions_equal_to_junctions` in the provenance log).
- Junction reads against a haplotype's own sequence. A haplotype can hold a junction's reads
  without a splice although no record equals the junction: its deletion has other coordinates,
  where the reference does not let it be written at the intron, or another length with other
  bases in between, or it carries an insertion that the aligner wrote on the reference as a
  longer insertion and a gap. With `--bam` and `--haplotype-vcf`, the reads of a novel junction
  that neither a motif nor an equal deletion explains are compared with each haplotype that
  has an insertion or deletion within 100 bases of it. A read fits when the haplotype's
  sequence over its aligned stretch (up to 100 reference bases on either side of the intron)
  is within `fit_max_distance` = 3 edits of it and closer than the same stretch with the
  junction's bases left out; a haplotype explains the junction when at least
  `fit_min_reads` = 2 reads are compared with it and `fit_min_share` = 0.8 of them fit. The
  junction table says `unspliced` (haplotype motif `UNSPLICED`; new columns `read_fit_n` and
  `read_fit_n_fit`), the junction counts as explained like the other two kinds, and the verdict
  reason is `haplotype_unspliced` (`n_novel_jx_variant_unspliced` in the JSONL,
  `haplotype_vcf_junctions_unspliced_on_a_haplotype` in the provenance log). As at the motifs,
  every placement of the phase groups under the reads is read, so the call does not depend on
  how records the file does not link are written. With two or more groups that decide which
  haplotype holds the reads, the reads place them, since the groups lie under the reads and the
  reads carry or lack each of them (read-backed phasing): the placement the reads fit is taken
  and the junction is `unphased`, so a claim across junctions is held as for any unphased
  allele; more than six groups leave it `unlinked` and not explained (54 more inputs in CTest
  `integration_vcf_phase_matrix`). The thresholds are in `[axis_variant]`;
  `fit_max_distance` is set for HiFi reads.
- The haplotype of the junction reads. With `--bam` and either haplotype input, the reads that
  use a junction explained on some haplotypes only are assigned to a haplotype by the sample's
  other heterozygous single-base sites (a read needs `phase_margin` = 2 more agreeing sites for
  one side). The junction table gains `read_phase` (`consistent`, `contradicted`, `mixed`,
  `uninformative`, `NA`), `read_phase_n_motif` and `read_phase_n_other`. A junction whose
  assigned reads (`phase_min_reads` = 3 or more) all come from a haplotype that does not
  explain it is not counted as explained (`n_novel_jx_read_phase_contradicted`, with a line in
  the rule trace). Both thresholds are in the new `[axis_variant]` section of the rules TOML.
- On HG03516 and HG02717, with every call of the HPRC assembly as haploid VCFs and judged by
  where the same reads splice on that assembly ([benchmark/refbias_3way](benchmark/refbias_3way)):
  389 of 401 and 235 of 244 junctions the axis explains are confirmed (precision 0.97 and
  0.96), 71 % and 73 % of the junctions the assembly accounts for. 33 of 35 and 41 of 43
  splice-site variant junctions are found (31 and 38 with SNV-consensus FASTAs), 221 and 130
  junctions equal a deletion and are `unspliced` on the assembly, at 134 and 64 more the
  junction reads fit a haplotype and the junction is `unspliced` on the assembly (2 and 1 that
  fit are not: the reads splice at another junction there), and the one junction the phasing
  benchmark found contradicted is no longer counted by the tool. `REFERENCE_BIAS` isoforms:
  206 and 136 (18 and 28 with the FASTAs).
- The same benchmark with a call set that does not come from the assembly: the 1000 Genomes
  high-coverage short-read calls of the two people (`fetch_1kgp.sh`, stage `C_1kgp`). 148 of
  156 and 110 of 116 explained junctions are confirmed (0.95); 27 % and 34 % of the assembly's
  are found, 31 of 35 and 38 of 43 splice-site junctions and about a quarter of the junctions
  that have no intron on the assembly: short reads rarely call a deletion above 50 bp, and
  most of these junctions have no insertion or deletion in the call set to compare the reads
  with. With the phase removed from every genotype, 140 of 149 and 107 of 114.
- A third individual in the reference-bias benchmarks: HG00621 (CHS, East Asian; the first two
  are West African). 167 of 173 junctions explained from the assembly's calls are confirmed
  (0.97), 73 % of those the assembly accounts for, and 79 of 85 with its 1000 Genomes calls
  (0.93, 35 %). The SNV scan finds 47 reference-bias junctions, all rescued and none falsely
  (133 in the three individuals; [benchmark/refbias_cohort](benchmark/refbias_cohort)), and
  the read-haplotype check passes at 8 of 8 testable junctions (35 of 36 in all;
  [benchmark/refbias_phasing](benchmark/refbias_phasing)). The East Asian individual yields as
  many junctions as the West African ones, so the benchmark pages no longer say that the yield
  rises with divergence from the reference. `run.sh` aligns the reads of several cells
  (`flnc*.bam`), and `fetch_1kgp.sh` keeps one working directory per request.
- `evidence.chain_n_spanning_reads`: the depth a chain is seen at (reads at its first donor
  that reach past its last intron), also as `n_spanning_reads` in the `decoys` table.
  `[axis_chain] min_fraction` asks that the whole-chain reads be at least that share of them.
  It is 0 by default: among the amplicon-validated LRGASP chains the share goes down to 0.2 %,
  so a floor removes validated chains before unvalidated ones
  ([benchmark/chain_support](benchmark/chain_support), "Depth").
- CTest `integration_vcf_random_invariance`: 400 random VCF files per run (substitutions,
  indels, symbolic alleles, every way of writing a genotype). The call must not depend on row
  order, haplotype labels, the orientation of unlinked groups, repeated rows, records away
  from the motifs, or the placement of an indel in a repeat; every haplotype motif the tool
  reports must equal the one read off the haplotype sequence; `REFERENCE_BIAS` is allowed
  only when every reading of the file has a haplotype that explains each junction; and two
  files given together are `REFERENCE_BIAS` exactly when one of them is alone.
- CI builds and runs the whole test suite under AddressSanitizer and UndefinedBehaviorSanitizer.
- Read-count baselines in the head-to-head
  ([benchmark/sqanti3_filter_h2h](benchmark/sqanti3_filter_h2h), `count_baseline.py`). Without
  short reads the caller's own read count ranks FLAIR's isoforms as well as PanIsoGuard does
  (AUPRC 0.958 against 0.953, both above SQANTI3's default rules at 0.909), and SQANTI3's rules
  filter run with `FL >= 10` required reaches precision 0.950 at recall 0.885. The whole-chain
  evidence differs at the operating point: at three reads the caller's count passes all 140
  false isoforms and whole-chain reads pass 41, and the verdict passes 4 at recall 0.75, where
  the count passes 19 at recall 0.71 and 20 at 0.80, its two nearest thresholds (many isoforms
  share a count). The documents now say "above SQANTI3's default rules" where
  they said "above SQANTI3's rules filter", and docs/relationship_to_sqanti3.md notes that
  SQANTI3's rules filter records why it discards an isoform.
- The same head-to-head at an equal share decided (`holding_rules` and the `holding` block of
  `read_count_baseline` in the envelope). With 1 M short-read pairs the one-line rule, holding
  what it would reject, decides 81 % of the isoforms with 2.4 % wrong against PanIsoGuard's
  74 % with 1.4 %. The difference is inside the bootstrap interval, so most of the gap to the
  rule that decides everything (6.6 % wrong) is the holding itself. Without short reads the
  caller's read count at PanIsoGuard's share is wrong 3.3-3.5 % of the time against 0.7 % on
  FLAIR's output (3.0 % with thresholds chosen on the truth) and as seldom as the verdict on
  IsoQuant's.
- Three checks on the standard of [benchmark/refbias_3way](benchmark/refbias_3way), in the
  envelope for all three individuals. 334 of the 337 junctions confirmed from the 1000 Genomes
  calls are confirmed from the assembly's calls too. Of the 27 calls the assembly does not
  confirm, 15 are explained from the 1000 Genomes calls as well (9 of them heterozygous
  splice-site variants whose reads come from the other haplotype). And at all 955
  junctions that the reads cross without an intron on the assembly they cross with no gap
  (`classify_junctions.py`, new column `n_unspliced_deletion_op`): the assembly lacks those
  bases, and none is an intron that the aligner wrote as a deletion, as the README had allowed.
  435 equal a called deletion, at 244 the junction reads fit a haplotype of the calls, and 276
  are not explained (19 overlap a called deletion with other coordinates by 80 % or more).
- One reference-bias junction followed through the three individuals
  ([benchmark/refbias_3way](benchmark/refbias_3way), `case.py`, envelope block `cases`). In
  HSD17B7 a variant at 19 % in the African samples of the 1000 Genomes panel (rs74116796)
  turns AT into a GT donor. The carrier, HG03516, has 70 of 396 reads at that acceptor on the
  junction, 66 of 66 assigned reads from the haplotype with the variant and all 70 at a GT-AG
  intron on the assembly; the two non-carriers have none in 1,639 reads. SQANTI3's rules
  filter discards the isoform as non-canonical.
- A second junction followed the same way, of the other kind (`case.py` now also takes a
  deletion of the panel over the junction; envelope block `cases.TACC3`). In TACC3 a 36-base
  deletion inside a coding exon (rs745892211, 3.8 % in the panel) leaves a CG-AG gap on
  GRCh38. The carrier, HG00621, has it in 458 of 931 reads over those bases, 200 of 200
  assigned reads from the haplotype with the deletion and none of the 458 with a gap on the
  assembly; the two non-carriers have none in 1,493 reads. With the gap closed the isoform is
  an annotated transcript. `cases` also gains, per isoform, the row of `isoform_check.py`.
- Why SQANTI3's rules filter discards the `REFERENCE_BIAS` models of that benchmark
  (`isoform_check.py`, envelope `isoform_check.<run>.<kind>.sqanti3_rules`). With the
  assembly's calls it discards 364 of the 384 models explained by a deletion or the reads' fit,
  279 of them failing its RT-switching rule (88 that rule alone), and all 72 with a created
  splice site for a non-canonical junction. The block also holds what those counts are a
  share of: the assembly accounts for 1,098 of 49,522 novel junctions (2.2 %), and the 456
  models are 0.9 % of the 51,224 NIC/NNC models.
- Ruleset `builtin-0.0.8` (TOML `default-0.0.8`). Every tracked benchmark envelope was
  regenerated with the 0.1.1 binary: no verdict and no score of 0.1.0 changed; `refbias_3way`
  gains the VCF arm and `chain_support` the read-share analysis. Junction reads are compared
  with a haplotype only when `--bam` comes with a VCF that has insertions or deletions, which
  among the tracked benchmarks is `refbias_3way`'s VCF arms alone.
- The `caller_filters` envelope holds PanIsoGuard's AUPRC, ranked by verdict class, and the
  verdicts of the genuine isoforms it does not lift (`genuine_not_passed`).

### Changed
- What a VCF leaves open stays unknown, never reference, in every way of writing it:
  - Two records that give one haplotype different content at one base make the spans of both
    unknown, in whichever order the rows come (before, the later row won). An allele states
    the sequence over its whole REF span, so the unchanged bases of an MNP count; two
    substitutions that agree are one statement.
  - A REF that is not the reference sequence makes the record's span unknown on every haplotype
    (`haplotype_vcf_ref_mismatches_at_motifs`).
  - An allele index the record does not define (`2|0` with one ALT) is unknown, as a missing
    allele is (before, it read as reference).
  - An unphased genotype states its alleles in no order: `0/1` and `1/0` at one site are the
    same record, not a contradiction.
  - A `*` allele is the deletion that removes it when the file carries that deletion on the
    same haplotype, and unknown otherwise; an allele without a sequence is unknown
    (`haplotype_vcf_unapplied_alleles_at_motifs`, which replaces
    `haplotype_vcf_non_snv_skipped_at_motifs`).
  - Two different insertions at one point on one haplotype leave that point and the base on
    either side unknown; the same insertion written twice is one statement.
- A `--haplotype-vcf` that cannot be read whole is refused when it is opened: a BGZF file
  without its end-of-file block (a file cut short) and a record htslib cannot parse. Before,
  the records after the break read as reference.
- A FORMAT `PS` declared as a String is read by its value, each distinct value a phase set (a
  number the set of that number); a `PS` of another type is refused. Before, a String `PS` was
  skipped and every phased genotype fell into one set.
- A VCF or haplotype FASTA that names none of the isoforms' contigs (`1` for `chr1`) gets a
  warning; the variant axis is not evaluable with it.
- With several `--haplotype-vcf` files, each file answers for the phase of its own haplotypes.
  A haplotype that explains every novel junction stands when its own file links the alleles it
  rests on. Before, a second file that gave one of the junctions another phase set, or left it
  unphased, held the isoform (`haplotype_phase_unknown`).
- The REF of a record is compared with the reference over its whole length. Before, a long
  deletion written out was compared only in the bases read around the junction, so one that
  differed from the reference between its ends could still explain a junction.
- With several `--validation-bam` libraries the counts and the depth of a chain are those of
  one library, chosen the same way in any order of the options: the most whole-chain reads,
  then the most partial reads, then the smaller depth. Before, libraries with equal counts
  were taken in the order given, which could change a call under `[axis_chain] min_fraction`;
  a chain no library carries now reports its depth instead of 0.
- `panisoguard decoys` leaves decoys on a contig the BAM header does not name out of the table
  and of every fraction, and counts them (`decoys_built`, `decoys_not_evaluable` in the JSON).
  Before, they counted as decoys without reads and lowered the reported rate.
- A haplotype id written twice in one row of `--pangenome-junctions` counts once.
- Linkage is decided by placement. Heterozygous and partly missing records are linked only
  inside one phase set; at each junction every placement of the groups within 64 bp of either
  boundary is tried, and the motif is known only if at most one group changes what a haplotype
  carries. A record that changes nothing under any placement no longer makes a junction
  `unlinked`, and two groups that interact through an indel do.
- A haplotype FASTA whose contig length differs from the reference's is not read on that
  contig: the haplotype is not evaluable there, a warning names the file and the contig, and
  the provenance log counts them (`reference_haplotype_contig_length_mismatches`). Before, the
  bases at the reference's coordinates were read from the shifted sequence.
- The `haplotype_vcf_*` counters in the provenance log count each junction once, not once per
  isoform that uses it.
- The reads at a chain's first donor are read from the BAM once and kept for the chains that
  start there (the most recent donors, up to 32 MiB). Before, every isoform and every decoy
  read them again. No count changes. Next to the build before it under the same load,
  `adjudicate` took 0.7-1.0 times as long and `decoys` 0.3-0.6 times; peak memory rises by up
  to 32 MiB.
- With `--vcf-sample`, only that sample's genotypes are unpacked from a record, in the scan
  when the file is opened and in every window. Before, every sample's were.
- The build needs htslib 1.17 or newer (before, 1.18) and checks for the functions it calls;
  the newest of them, `faidx_seq_len64`, came with 1.17.

### Fixed
- `examples/tiny/run.sh` compares the provenance log without `diff -I`, which BusyBox `diff`
  (the BioContainers image) does not have.

## [0.1.0] - 2026-11-14

### Added
- `adjudicate --haplotype-vcf PATH` (repeatable) with `--vcf-sample NAME`: the variant axis
  reads the sample's haplotypes from an indexed VCF or BCF instead of consensus FASTAs. The
  genotype's first and second alleles are haplotypes 1 and 2, as `bcftools consensus -H 1` and
  `-H 2` build them; same-length substitutions are applied at the splice dinucleotides, indels
  and symbolic alleles are skipped and counted, unphased heterozygous genotypes are applied by
  allele order, counted, and marked in the new `variant_phase` column of the junction table
  and in the rule trace of a rescue that rests on them (`n_novel_jx_phase_uncertain` in the
  JSONL). On HG002 chr22 and on both HG03516 haplotypes the verdicts and motifs equal the
  FASTA route's; a consensus FASTA that also applied indels was shifted by 50 bp on chr22 and
  read wrong bases at 7 junctions, which the VCF route cannot do.
- Ruleset `builtin-0.0.7` (TOML `default-0.0.7`): the indel-near gate reads the fraction of
  spanning reads with an indel next to the junction in excess of the reads' own indel rate
  (per read, the chance of an indel inside the two windows, 1 - exp(-rate × 4 × window),
  averaged over the spanning reads). On HiFi the background is near 0 and the gate behaves as
  before (bam_axis chr22: the same 14 of 120 false junctions caught, 0 genuine flagged); on
  ONT, whose reads carry indels everywhere, the raw fraction fired on 67 % of GM12878
  junctions by chemistry alone and the excess fires on none (background 0.94 per junction, so
  the gate cannot reach 0.5 there; `--platform ont` is kept but changes nothing). The JSONL
  gains `bam_frac_indel_near_excess`, the
  junction table `bam_indel_near_background`; the raw fraction stays. The worked-locus check
  and the replayed rulebook compute the same excess. Every tracked benchmark envelope was
  regenerated with the 0.1.0 binary; the change shows wherever the raw fraction used to fire
  on noisier reads: end2end chr22 (PBSIM3) moves 14 isoforms out of the mapping sign (3
  genuine `NOVEL_PROBABLE` to `NOVEL_CONFIRMED`, 11 false `ARTIFACT` to `UNCONFIRMED`; precision
  and specificity unchanged), the SQANTI-SIM per-class table shifts by a few isoforms, the
  SIRV-Set4 chain lifts become evaluable (3 genuine and 5 false lifted without short reads),
  LRGASP PacBio loses 24 `ARTIFACT` calls to `UNCONFIRMED` and gains 6 `NOVEL_CONFIRMED`, and
  on GM12878 ONT the hifi and ont presets now give the same verdicts (9 / 147 / 129). HiFi
  envelopes (bam_axis, h2h, held-out, caller filters, reference-bias cohorts) are unchanged;
  multicaller's engine demo, last emitted under ruleset 0.0.3, reads 0.763 recall (571 lifted
  to `NOVEL_PROBABLE`, 22 to `UNCONFIRMED`) under the current rules.

- A whole-genome GRCh38 pangenome junction set is attached to each release: the 71,435 splice
  junctions implied by deletions of 50 bp or more in the HPRC v1.1 Minigraph-Cactus graph
  (`vg deconstruct` against the GRCh38 path, `benchmark/pangenome/derive_junctions.py`), with
  the number of carrying haplotypes, for `--pangenome-junctions` with `population` provenance.
  The README gives the download command and sha256.

- `--validation-bam` is repeatable. Whole-chain reads are counted in each independent
  library on its own; the isoform's count is the largest, a library supports the chain when
  it reaches `chain_min_full_reads` alone, and the attribution JSONL carries the count per
  library (`chain_full_reads_by_library`) and the caller's own BAM count
  (`chain_n_full_reads_own`) when `--bam` is also given, so same-library and independent
  support are read from one run. The class a lift reaches is unchanged (`NOVEL_PROBABLE`
  with `;independent_library`). The provenance log lists every library; a file given twice,
  or the `--bam` file, is refused.

- Two tracked protocols for the new inputs. `benchmark/sqanti_sim_ont`: the chr22 SQANTI-SIM design
  re-simulated as ONT cDNA (NanoSim, SQANTI-SIM's WTC11 cDNA model) with the PacBio-set thresholds
  untouched; the ordering of the filters holds (without short reads PanIsoGuard with the BAM is the
  more precise filter, precision 0.76 against 0.18 for SQANTI3's rules; with short reads it ties the
  one-line rule on AUPRC), the hifi and ont presets give the same class to every isoform, and the raw
  indel-near fraction would fire at 354 of 635 gated junctions where the excess fires at none.
  `benchmark/vcf_haplotypes`: `--haplotype-vcf` against `--reference-haplotype` on every variant-axis
  run on disk (HG002 chr22, HG03516 and HG02717 all chromosomes): 767 of 767 isoforms and junctions
  agree.

- `adjudicate --no-sqanti3`: the classification rows are computed instead of read. The
  structural category comes from the intron chain against the reference GTF (annotated chain,
  contiguous part of one, new combination of annotated introns, novel intron in an annotated
  locus, antisense, intergenic; mono-exonic isoforms are not adjudicated), the splice motif
  and the 3' A content from `--reference` with SQANTI3's definitions; the RT-switch flag and
  the polyA motif are not evaluable. The caller's isoform file now carries each transcript's
  span, and the reference catalog answers sub-chain and locus-overlap questions. The
  provenance log records that the rows were computed. On the five chr22 callers the categories equal
  SQANTI3's for 98.6 % of 7726 multi-exon isoforms and the splice-motif prior wherever both
  evaluate it; the differing isoforms are retained-intron sub-chains SQANTI3 files under ISM,
  which this mode adjudicates (FLAIR recall 0.748 to 0.778 at precision 0.993;
  benchmark/no_sqanti3, a new tracked protocol).

### Changed
- `attribution.jsonl` carries two inputs the rules read that it did not record: `catalog_evaluable`
  (a reference GTF was given, so junctions could be told known from novel) and
  `sj_no_junction_in_span` (short reads were given but none splices within the isoform's span).
  With them the replayed rulebook (`examples/worked_locus/rules_replay.py`, now 50 lines) decides
  every record from the JSONL alone, including the coverage rule and the "examined chain" gate on
  caller agreement and whole-chain reads.
- The reference catalog keeps every transcript's span and exons only when `--no-sqanti3` needs
  them; a GENCODE v49 run otherwise takes about half the memory it did at 0.1.0's first build
  (the catalog with transcripts is what the runtime table measured at 0.85-1.0 GB).
- **Ruleset `builtin-0.0.6`.** The two reference-bias fixes above (independent rescue on
  either axis first; ambiguous or unreadable splice sites not evaluable) change verdicts only
  in those cases. On the worked locus and on SQANTI-SIM chr22 with short reads, BAM and
  reference every class and reason is unchanged; the strand-aware read counting moved the
  whole-chain count of 5 and the spanning-read count of 4 of 1,579 isoforms without changing
  a verdict.
- **The toy locus moved to [examples/worked_locus](examples/worked_locus/README.md).** The nine
  Korean study notes are gone from the repository; what they verified stays: the toy data, the
  stdlib recomputation of every verdict (`check_worked_locus.py`, CTest `integration_worked_locus`)
  and, new as a file of its own, the Python replay of the rulebook (`rules_replay.py`,
  CTest `integration_rules_replay`). `panisoguard example worked_locus` replaces `notes-data`.


### Deprecated
- `--platform ont`. Since ruleset 0.0.7 the indel-near gate reads the excess over each read's
  own indel rate, and on ONT reads (GM12878 direct RNA, the chr22 design re-simulated as ONT
  cDNA) the preset no longer changes a single verdict; it still turns the gate off, prints a
  warning, and will be removed in 0.2.

### Fixed
Each entry has a regression test.
- A base set unknown by a contradiction (or a missing allele, or a record without GT) was
  restored when a later record wrote an allele over it, so the first genotype written again
  after its contradiction, or another ALT at the same base, rescued a motif the file does not
  support and the call depended on row order. An unknown base is never restored by a later
  record.
- A site written twice with the same position and alleles but another genotype or phase set
  was counted once (the second record's phase was dropped while its alleles were applied), so
  a canonical motif the file does not support could be composed and the call depended on row
  order. Such a repeat is a contradiction: the bases are unknown on every haplotype and the
  provenance log counts it (`haplotype_vcf_conflicting_records_at_motifs`); an identical
  repeat is one record.
- The once-per-junction record count told records apart by position alone, so two records at
  one position (different ALT alleles, different phase sets) were counted as one and the call
  depended on their row order. A record is its position and its alleles.
- A single MNP covering both windows of a junction was read once per window and counted as two
  records, so an unphased MNP that creates a canonical motif on its own was held as `unlinked`
  (the phased writing and the same sequence as a FASTA were rescued). A record is counted once
  per junction; its bases are still applied in both windows.
- A partly missing genotype (`1|.`, `0|.`, `1/.`) placed its known allele by haplotype index
  without entering the phase bookkeeping, so two such records in different phase sets, or one
  of them next to a heterozygous record, composed a canonical motif the file does not support,
  and the call changed with the order the alleles were written in. Such records now count like
  heterozygous ones: two or more that shape a motif need one phase set (`unlinked` otherwise),
  a `/` before a missing allele is unphased, and a single partly missing record stays certain.
- `compare_routes.py` tallied the new `unlinked` phase state as `NA`.
- New CTest `integration_vcf_phase_matrix` (`tests/vcf_phase_matrix.py`): on a junction whose
  canonical motif needs a donor and an acceptor variant, every pair of diploid genotypes
  (including partly and fully missing ones) in one phase set, in two sets and unphased, 243
  inputs plus the swapped writings; the verdict must be `REFERENCE_BIAS` exactly when a
  canonical haplotype is guaranteed under every completion and orientation, and the same for
  either writing of the alleles. Needs bgzip and tabix; skipped where they are absent.
- Two heterozygous variants inside one splice motif (a donor and an acceptor variant) were
  combined by their position in the genotype even when their phase sets differed or they were
  unphased, so a canonical motif was composed that no read supports, and the call changed with
  the order the alleles were written in. Such a motif is now not evaluable on every haplotype
  (`unlinked` in the junction table) unless the records share one phase set; a single
  heterozygous variant is certain on its own, whichever haplotype carries it.
- A record with no `GT` field (a variant named without a genotype) was read as the reference
  base; its bases are unknown on every haplotype now, counted with the missing alleles.
- `--no-sqanti3`: a 3' window with fewer than half of its 20 bases known is `NA` (one A among
  19 N read as 100 % A).
- `compare_routes.py` counted `REFERENCE_BIAS` over the isoforms present in both routes only,
  and its `ROUTES DIFFER` line ignored a changed reason or motif; both are over every row now.
- The replayed rulebook lacked the hold for novel junctions that lie on pangenome paths no
  single path carries (`path_inconsistent`); it is in, as the binary decides it
  (checked against the binary on a constructed case, not by a CTest).
- A missing allele (`.`) at a splice motif, or a genotype shorter than the sample's ploidy, was
  read as the reference base, so an incomplete genotype could complete a canonical motif and
  rescue the junction. The base is unknown now (N): that haplotype's motif is not evaluable,
  another haplotype's certain canonical motif still rescues, and the provenance log counts
  the cases (`haplotype_vcf_missing_alleles_at_motifs`).
- Alleles were joined into one haplotype by their position in the genotype alone, so two
  created junctions whose variants sat in different phase sets (FORMAT `PS`), or were
  unphased, were called reference bias when both were written first, and held when one was
  written second. The phase set is read now: two or more created junctions that rest on
  heterozygous alleles need one phase set, else the call is held with reason
  `haplotype_phase_unknown` (JSONL `haplotype_phase_unknown`), the same call for either
  writing of the alleles. One created junction is unaffected.
- The ploidy was taken from the first 10,000 records; a diploid file whose genotypes grew later
  lost its second allele, and a haploid genotype in a diploid file gained a reference
  haplotype that does not exist. The ploidy is the largest genotype in the whole file, and an
  absent allele is unknown, not reference.
- `--no-sqanti3` stopped reading splice motifs at the first unreadable one, so an isoform
  whose first donor sat on N and whose second intron was plainly non-canonical was classified
  `NA` and lifted to `NOVEL_PROBABLE`; every intron is read, one non-canonical motif decides,
  and `NA` is returned only when no intron is non-canonical and one is unreadable.
- `--no-sqanti3` counted N among the 20 bases downstream of the 3' end, so an unknown window
  read as 0 % A; only A/C/G/T bases count, and a window without them is `NA`.
- `benchmark/vcf_haplotypes/compare_routes.py` compared only the isoforms and junctions present
  in both routes, so a row missing from the VCF run passed; missing and extra rows are counted
  and count against agreement, and the script says `ROUTES DIFFER` when any is found.
- The CTest `integration_validation_bams_duplicate` used a directory another test created and
  failed when run alone; it makes its own.
- `--haplotype-vcf` on a file with several samples and no `--vcf-sample` read freed memory while
  composing its error message (AddressSanitizer: heap-use-after-free); the count is copied first.
- The sample's ploidy was read from the first record alone, so a haploid record at the top of the
  file (a male X, a mitochondrial contig) hid the second haplotype everywhere; it is now the
  largest genotype in the file (fixture `two_jx_edges.vcf.gz`, which also
  covers an MNP over a motif, `*` and `<DEL>` alleles, a carried second ALT, a missing genotype
  and two records at one position).
- Two `--validation-bam` files with the same file name in different directories shared one key
  in `chain_full_reads_by_library`; such libraries are keyed by the path given.
- The same file given twice to `--haplotype-vcf` is refused, as it is for `--validation-bam`.
- `--write-kept` pointed at the input isoform file truncated it and reported success; the
  path is now refused (same inode).
- A write that did not reach the disk (full disk, closed pipe) left a truncated output file
  behind exit code 0; every output file is now flushed and checked, in `adjudicate`,
  `combine` and `decoys`.
- A splice dinucleotide containing an N was judged non-canonical, so an N on the reference
  with a canonical haplotype became `REFERENCE_BIAS`; it is not evaluable now, as is a
  junction of unknown strand.
- "Non-canonical on every haplotype" (the `;haplotype_disrupted` sign) was concluded when one
  haplotype's contig could not be read; it now needs every haplotype readable, and `created`
  needs one readable canonical haplotype.
- Reads the aligner placed on the opposite strand (`XS:A`, minimap2 `ts:A`) counted as
  spanning reads and as whole-chain support for an isoform on the other strand; they are
  skipped now (untagged reads still count for either strand).
- An htslib read error in the BAM (for example a truncated file) was returned as an evaluated
  junction with no reads; it is an error now, and so is an index query that fails.
- Pangenome path ids: when some junctions listed path ids and another did not, a contradiction
  between the listed sets ({A} and {B}) was ignored and the isoform rescued; the rows that
  list ids must now share a path.
- An independent haplotype rescue was blocked when a circular-risk pangenome file explained
  the same isoform (the pangenome branch returned first); independent evidence on either
  axis now promotes, and the firewall holds only when neither axis is independent.
- A config value of the wrong type was silently replaced by the default and an out-of-range
  value (negative, or large enough to wrap to 0) was accepted; `--config` now rejects both
  with the key name and its range.
- An `SJ.tab` with no junctions marked every novel junction unsupported; the short-read axis
  is now not evaluable for such a run, with a warning.
- A transcript whose exons sat on two chromosomes or strands was read as one chain, and a
  BED12 block outside `chromStart..chromEnd` (or overlapping its neighbour) was accepted;
  both are errors now.
- `decoys` wrote file paths into its JSON unescaped.
- Any output of `adjudicate`, `combine` or `decoys` that is an
  input file (the reference GTF or classification given to `--write-kept`, a default output
  path symlinked to an input, two outputs on one file) is refused before anything is read;
  `--config` also rejects a section that is not a table and a key PanIsoGuard does not read
  (a misspelling no longer leaves the default silently in force); the BED12 geometry check
  no longer overflows on huge coordinates and rejects a negative `chromStart` and
  `blockCount` 0; `attribution.jsonl` gains `pangenome_path_complete` (every supporting
  junction listed path ids) next to `pangenome_path_consistent` (the listed ones agree); the
  BAM reader frees its iterator and record through RAII on every exit path; the decoys CTest
  runs on a fixture that yields a decoy.
- An output that is a symlink to a file not written yet
  (`ln -s result.adjudicated.tsv kept.gtf`, then `--out-prefix result --write-kept kept.gtf`)
  passed the output check and the verdict table was overwritten by the GTF. A final symlink
  is now followed to its target before outputs are compared.
- An isoform whose junctions are all novel had no known
  junction to gauge coverage with, so an `SJ.tab` that splices nowhere near it (for example
  one holding only other chromosomes) still made its 0 of N `UNSUPPORTED`, and with a sign
  `ARTIFACT`. The support now stays `UNKNOWN` (`no_coverage`) unless a short-read junction
  splices within the isoform's span on its strand or unstranded. A classification whose
  chromosome or strand differs from the isoform file's for the same id was joined without a
  word, so evidence at one place was reported for another; it is refused as not from the
  same run. `--validation-bam` naming the same file as `--bam` was recorded as an independent
  library; it is refused.
- Benchmark write-ups: the merge comparison said the consensus precision was the same under
  every matcher; it is similar at ≥ 3 callers (0.975-0.980) and differs at ≥ 2 (0.836-0.933).
  The bam_axis and GM12878 write-ups described the removed soft-clip gate as a current
  setting. Old class names in the synthetic_axes table and in benchmark script docstrings
  replaced. `docs/validation.md` rows corrected: bam_axis (false mean 0.129 after the
  spanning-read gate; 0.350 before it) and refbias_3way (verdict-level 12 of 32 and 21 of 39
  next to the rule-level counts). The bam_axis envelope note and manifest row carry the run's
  own numbers (genuine max 0.1905, false mean 0.1289) with the pre-gate 0.350 marked as such;
  the GM12878 soft-clip figure is 98 % of junctions, not of reads; `score_merge.py` writes
  n/a when no chain reaches a consensus level instead of failing on an empty range.
- Benchmark tooling: the cohort aggregator (`benchmark/refbias_cohort/analyze.py`) counted
  candidate junctions as rescued and dropped the negatives at other coordinates from the
  false-rescue count (recounting the original results gives the same 40 + 46 rescued, 0
  false); `ml_truth_cv.py` reused a cached model for a different split; the pangenome gate
  check accepted missing verdict rows; the merge-comparison agreement split missed a genuine
  chain merged under a different representative; `collect.py` recorded a hard-coded ruleset
  and validated only the required keys of an envelope (it now checks every key's type and
  rejects unknown keys, and reads the ruleset from the binary); the population-VCF script
  treated complex alleles as deletions and unphased calls as phased; the GM12878 protocol
  read file names the upstream protocol does not write; the release workflow computed a
  checksum even when every download attempt had failed. Second pass: the merge-comparison
  agreement split, recounted by membership on the original inputs, is 4 of 769 genuine
  chains for TAMA and 1 for wobble ≥ 5 bp, not 0 as the envelope, the README and the
  scorer's own note said (the precision-recall curves are unchanged); the cohort aggregator
  now counts rescued rows only when rescued, takes the expected rows from the truth, and
  reports `firewall_held_all` only when no row is missing; the cross-validation cache key
  includes the contents of the classification, GTF and truth files, the TP/TN labels and
  the filter program.

### Removed
- **Everything that was not the adjudicator.** The Python PDF report tool (`python/`,
  `panisoguard-report`, `examples/report`), the Snakemake pipeline (`workflow/`), the deprecated
  `benchmark` subcommand and `ablate` (with the per-axis `use_*` switches), the `--hash-inputs`
  MD5 option, the unused interval index (and the vendored cgranges header), the experimental
  `-DWITH_PANGENOME_LIB` build option, and the native-id fallback for caller-support matrices
  written before 0.0.6 (the `fingerprint` column is now required). The outputs lose the fields
  that carried no decision: the soft-clip fraction (`bam_frac_softclip` in the JSONL and
  junctions table, `max_softclip_frac` / `softclip_min_bp` in the config; the gate never fired
  at its default) and the `graph_trace` and `bio_flags` objects of the JSONL. Every verdict,
  class, reason and junction count is unchanged (byte-identical `adjudicated.tsv` on the worked
  locus and on SQANTI-SIM chr22 with short reads, BAM and reference); the only change inside
  `rule_trace` is that the mapping-artifact line no longer prints the soft-clip fraction.
- Reader fields nothing read (SQANTI3 `subcategory`, `associated_*`, `n_indels_junc`,
  `filter_result`; the BED12 score and FLAIR id prefix; the catalog's splice-site set) and
  test-only accessors. Code: one `junction_key` and one `split` helper replace four copies
  each; the projection step returns one struct; a malformed `fingerprint` column or decoys
  option fails with a message instead of a bare exception.

### Benchmarks
- **New: [benchmark/tusco_negatives](benchmark/tusco_negatives).** The first real-data negatives:
  novel isoforms IsoQuant reports in the 46 TUSCO universal single-isoform genes (presumed false
  by TUSCO's own scoring) on LRGASP WTC11 and the two HPRC Kinnex samples. 13 in total;
  PanIsoGuard confirms 3 (HG02717, whole-chain reads at 3-5), SQANTI3's rules filter keeps 8;
  with short reads 0 / 4 confirmed and 3 `ARTIFACT`.
- [benchmark/lrgasp_wtc11](benchmark/lrgasp_wtc11): SQANTI3's default rules filter run on the
  same classifications (`run.sh sqanti_filter`, envelope
  `sqanti3_rules_filter_on_validated_called`): it discards 2 / 17 (PacBio) and 4 / 16 (ONT) of
  the experimentally validated novel isoforms, all for the `RTS_stage` flag; PanIsoGuard
  discards none.
- [benchmark/chain_support](benchmark/chain_support): `sweep_min_full_reads.py`, the whole-chain
  read threshold from 2 to 10 (no genuine lift lost in simulation, false lifts 6 to 3; the share of
  real-data recombinant decoys accepted 46 % to 17 %). [benchmark/caller_filters](benchmark/caller_filters):
  SQANTI3's ML filter trained on the simulated truth (2-fold CV; only TALON has the ≥ 250 false
  isoforms it requires) P 0.740 / R 0.518 / AUPRC 0.737 against PanIsoGuard 0.716 / 0.709 /
  0.629, the supervised ceiling of SQANTI3's features on a permissive caller.
- **New: [benchmark/caller_filters](benchmark/caller_filters).** Three post-caller filters on the
  same output (none / SQANTI3 rules / PanIsoGuard + BAM), five callers, no short reads: SQANTI3's
  rules filter adds no precision to four of the five callers and costs 10-13 % of their genuine
  isoforms; PanIsoGuard raises precision on every caller (FLAIR 0.839 to 0.993 at recall 0.75,
  TALON 0.396 to 0.716 at 0.71, strict callers +0.01 to 0.02). Each caller's own knob against it:
  Bambu's NDR buys precision faster at a steep recall price (0.82 at 0.58 vs PanIsoGuard 0.76 at
  0.95 on NDR 0.5); on TALON's unfiltered output PanIsoGuard (0.353) is below TALON's own filter
  (0.396) and stacks on it (0.716). A measured runtime table replaces the README estimates
  (0.5 s to 5.9 min per genome-wide run, ≤ 0.6 GB).
- Tracked envelopes re-run with the current binary after the coverage rule above (2026-11-01):
  sqanti3_filter_h2h, sqanti_sim_heldout, end2end, chain_support (the decoy tables and the
  SIRV section regenerated too), caller_filters, lrgasp_wtc11 (with the cross-library runs),
  lrgasp_targets, tusco_negatives and rts_sensitivity. The rule moves isoforms whose span has
  no spliced short read from `UNSUPPORTED` to `no_coverage`: on chr22 at 1 M pairs with the
  BAM 5 more genuine isoforms are kept (recall 0.745 to 0.752, precision 0.993 unchanged, AUPRC
  0.974 to 0.975), on chr20 and chr19 recall rises by 0.004 and 0.016, end2end holds 3 more false
  novels instead of rejecting them (239 of 249 rejected, 10 held), and on LRGASP WTC11 51 PacBio
  and 30 ONT isoforms of 78,256 and 39,542 change class with short reads. The oracle short-read
  settings, the SIRV runs and the decoy tables are unchanged. The envelopes of the protocols that
  take no short-read junctions were re-run afterwards (below).
- The remaining tracked runs re-done with the current binary (2026-11-01), so that every
  envelope reflects the strand-aware read counting: bam_axis (false junctions with ≥ 3 spanning
  reads 124 to 120, mean indel-near 0.129 to 0.133, still 14 caught and 0 genuine flagged),
  gm12878_realdata (190 BAM-evaluable junctions instead of 191; 154 chains with ≥ 3 exact
  full-chain reads instead of 155; `--platform ont` 147 `NOVEL_PROBABLE`), the HG03516 and
  HG02717 haplotype scans, refbias_cohort and refbias_phasing (identical), hg002, the HG002 whole
  genome and the GIAB cohort (identical: 1, 33 and 137 rescued, 0 false), refbias_3way arm C
  (rescue counts identical; the strand check moves 16 HG03516 and 8 HG02717 isoforms of 68,011
  and 69,228 to `UNRESOLVED`, so `NOVEL_PROBABLE` is 7,067 and 8,363), verdict_distribution,
  tusco_negatives (identical) and rts_sensitivity; the lrgasp_targets envelope now also records how
  many of the target chains PanIsoGuard calls `ARTIFACT` SQANTI3's rules filter discards too. The
  GM12878 write-up had cited BAM
  fire rates (175 of 191 indel-near, 187 of 191 soft-clip, 11 and 4 of 191) and means (0.925 vs
  0.732) that its envelope has not held since 0.0.6; it now carries the envelope's numbers
  (128 of 190, 134 of 191 in the last run that measured soft-clip, 9 and 3 of 190, 0.63 vs 0.67)
  and the analyzer writes its notes from the metrics instead of a fixed text. Not re-run: the
  multi-caller, merge-comparison and pangenome envelopes, which do not depend on `adjudicate`
  output or take no BAM, and the oracle SQANTI-SIM sweep, whose verdicts were shown unchanged.

## [0.0.7] - 2026-10-18

### Changed
- **Ruleset `builtin-0.0.5`: artifact signs without short reads.** `UNKNOWN × mapping` is
  `UNCONFIRMED` (`mapping_without_short_reads`), no longer `ARTIFACT`: on SQANTI-SIM 11 of
  the 31 isoforms that cell rejected were genuine, and on real ONT data the HiFi-calibrated
  indel gate fires on most junctions. `ARTIFACT` now requires short reads checked at a
  covered locus (`UNSUPPORTED × sign`). The RT-switch sign no longer demotes
  caller-consensus or whole-chain support to `UNCONFIRMED`; the lift stands with the sign in
  the reason (`chain_support;rt_switch_sign`, `caller_consensus;rt_switch_sign`): every
  isoform it held on SQANTI-SIM was genuine (26 / 0 with short reads, 57 / 0 without), and
  SQANTI3's `RTS_stage` is TRUE on 12-18 % of LRGASP's experimentally validated isoforms.
  What this moves in every tracked run, and the limits of the evidence, is tabulated in
  [benchmark/rts_sensitivity](benchmark/rts_sensitivity). `noncanonical` (5 genuine / 13 false)
  and the intra-priming sign still hold the lift
  (`chain_support_with_<mechanism>`): the simulator does not model intra-priming, and on
  real Iso-Seq the sign marks 2,000-3,000 chain-supported isoforms per sample that SQANTI3's
  filter also rejects, so there is no evidence to lift them. Effect at 1 M pairs + BAM:
  recall 0.710 to 0.745 at precision 0.993 (AUPRC 0.974); without short reads 489 / 4 to
  546 genuine / 4 false (AUPRC 0.953 vs SQANTI3 rules 0.909, bootstrap CI [+0.029, +0.061]);
  end2end 19 of 20 genuine novels `NOVEL_PROBABLE`, 0 false. `panisoguard-report`'s rulebook
  and `notes/check_notes.py` follow.

- Code: `RuleEngine::evaluate()` is five named steps (pass-through, reference bias, support
  axis, mechanism axis, projection) with the same traces and verdicts (byte-identical outputs
  on the toy locus and SQANTI-SIM); `contiguous_subchain` is shared by the chain axis and the
  decoy generator; the thresholds line and the provenance block are assembled in the engine
  and `run_common`, not in the CLI; the build is `-Wall -Wextra -Wshadow` clean with the
  vendored headers as system includes. README opens with the three inputs, the seven verdicts
  and the next step; the classes and reasons follow as explanation.

### Deprecated
- `panisoguard benchmark` (the 2×2 / Jaccard / McNemar comparison with the SQANTI3 filter)
  prints a deprecation warning and will be removed in a later release; the comparison lives
  in [benchmark/sqanti3_filter_h2h](benchmark/sqanti3_filter_h2h).

### Added
- **`adjudicate --write-kept PATH [--keep-verdicts LIST]`**: copies the input isoform GTF /
  BED12 keeping only the isoforms whose verdict is in the list (default `known,
  known_fragment,confirmed,reference_bias`), a verdict-filtered annotation for
  quantification; `provenance.log` records `kept_isoforms` / `kept_verdicts`.
- **`panisoguard decoys`**: a per-dataset false-lift check for the whole-chain read support.
  It joins the 5' introns of one annotated transcript to the 3' introns of another of the
  same gene at a shared intron (novel-in-catalog chains that are neither annotated nor a
  piece of an annotated chain), counts the reads carrying each end to end with the same code
  the chain axis uses, and reports the fraction ≥ `--min-full-reads` (default 3) next to the
  same fraction for the annotated parents (`<prefix>.decoys.tsv` / `.decoys.json`). On
  SQANTI-SIM the truth separates decoys that are deleted genuine transcripts from the rest
  (`benchmark/chain_support/score_decoys.py`): wrong combinations reach 3 reads 0-0.1 % of the
  time, the genuine ones 100 % (31 / 31). On real PacBio / Kinnex data 33-46 % of the
  recombinants of two expressed isoforms are carried by ≥ 3 reads, with as many reads as
  their parents and recur in an independent library (PacBio to ONT, one Kinnex individual to
  the other) at 75-93 % when both parents are expressed in both, like the annotated
  transcripts (unannotated combinatorial isoforms rather than chimeras), so the rate is an
  upper bound on the false lift and a measure of annotation incompleteness
  ([benchmark/chain_support](benchmark/chain_support)).
- **`KNOWN_FRAGMENT` class / `known_fragment` verdict (ruleset `builtin-0.0.5`).** An ISM
  whose whole intron chain ≥ `chain_min_full_reads` long reads carry, with no intra-priming
  sign at the 3' end, is a known structure the reads saw end to end (`ism_chain_support`,
  `;rts_sign` when SQANTI3 flags RT switching) instead of `UNCONFIRMED`. On SQANTI-SIM chr22
  with the BAM: 153 genuine / 11 false (0.93; the simulator does not model intra-priming, so
  the 3' sign cannot separate them there). Not a novel call: the h2h and LRGASP scorers rank
  it with `KNOWN`.
- **Whole-chain long-read support (ruleset `builtin-0.0.4`).** With `--bam`, the adjudicator
  counts the primary reads whose alignment carries the isoform's entire intron chain
  (`evidence.chain_n_full_reads`, `chain_n_partial_reads`). When short-read support is
  `UNKNOWN` (no SJ.tab, or a NIC isoform whose junctions are all known) and no artifact
  sign is present, ≥ `chain_min_full_reads` (3) lifts the call to `NOVEL_PROBABLE`
  (`chain_support`; `chain_support_with_<mechanism>` gives `UNCONFIRMED`). The reads are the
  caller's own, so it never reaches `NOVEL_CONFIRMED` and never overrides a short-read
  verdict. On SQANTI-SIM chr22 with 1 M short-read pairs it lifts FLAIR's recall from
  0.545 to 0.745 at precision 0.993 (146 genuine / 0 false isoforms), IsoQuant 111 / 0,
  ESPRESSO 132 / 1; Bambu (83 / 15) and TALON (148 / 54) pay precision because their false
  chains are read-supported too ([benchmark/chain_support](benchmark/chain_support)).
  `ablate --axes chain`; TOML `[axis_chain] min_full_reads`.
- **`--validation-bam PATH`**: a second, independent library from which the whole-chain
  reads are counted instead of the caller's own BAM (`evidence.chain_independent`, reason
  `chain_support;independent_library`; `provenance.log` records it). The class stays
  `NOVEL_PROBABLE`. Tested on LRGASP WTC11 with the other platform's library as the
  independent one (`benchmark/lrgasp_wtc11/cross_library.py`): 13 / 17 (PacBio to ONT) and
  14 / 16 (ONT to PacBio) validated novel isoforms have ≥ 3 independent reads (misses 0-2
  reads); genome-wide the novel lifts reproduce at 60-75 % of the expressed-FSM rate at
  matched depth from PacBio to ONT (like FSM within genes the ONT library covers) and at
  about the FSM rate from ONT to PacBio. Chains carrying SQANTI3's RT-switch sign reproduce
  at half the rate from PacBio to ONT, known transcripts included: the flag marks
  repeat-flanked junctions where ONT reads reach exact coordinates less often, an alignment
  effect, not an artifact signal. A second library attests expression, not correct splicing,
  so the lift is recorded, not promoted.
- **`genomic_compatibility`** column (last in `adjudicated.tsv`, also in the JSON): the DNA
  side on its own, independent of the verdict: `haplotype` / `pangenome` (every novel
  junction explained, on one haplotype or path), `partial`, `none`, `NA`. A firewall-held
  isoform reads `UNRESOLVED` + `haplotype`: genomically compatible, RNA unconfirmed.
- **`<prefix>.junctions.tsv`**: one row per junction of the adjudicated isoforms with the
  per-junction evidence the verdict aggregates (isoforms using it, known/novel, short-read
  count, reference and per-haplotype splice motifs with `created` / `disrupted`, pangenome
  support and paths, BAM fractions, `reference_bias`). On HG03516 the rescue criterion
  holds at 35 junctions but only 13 sit in rescued isoforms (the rest share an isoform with
  an unexplained junction); the table keeps them visible.
- `benchmark/pangenome/derive_junctions.py` writes the haplotype/path ids (6th column) from
  the VCF genotypes, so the path-consistency rule runs on the HPRC chr22 set (3,034 of 3,040
  rows carry ids; results unchanged: 0 rescues on the real FLAIR set, gate1 6/6).

### Benchmarks
- **New: [benchmark/lrgasp_wtc11](benchmark/lrgasp_wtc11).** First check against experimentally
  validated isoforms on real data: LRGASP's 89 WTC11 RT-PCR/amplicon targets, our own
  IsoQuant/SQANTI3/PanIsoGuard run on the public PacBio cDNA, ONT cDNA and Illumina reads.
  Of the supported NIC/NNC targets the caller reconstructed and that are novel in v49
  (17 PacBio / 16 ONT): 0 `ARTIFACT` either way; 16 / 14 confident with short reads, and
  all 17 / 16 `NOVEL_PROBABLE` through whole-chain reads without them (ruleset 0.0.5; 15 / 12
  under 0.0.4, which held the RT-switch-flagged ones). Recall-side
  only: the GENCODE-rejected negatives were not reconstructed by the caller (the one
  unsupported novel chain it produced was held `UNRESOLVED`). SQANTI3's `RTS_stage` is TRUE
  on 12-18 % of the experimentally supported isoforms, a measured false-sign rate.
- [benchmark/end2end](benchmark/end2end) re-run (its envelope was from 0.0.2): on the seeded
  chr22 pipeline, precision 1.000 / specificity 1.000, 19 of 20 genuine novels
  `NOVEL_PROBABLE` through whole-chain reads; `score.py --emit-metrics` writes the envelope.
- [benchmark/chain_support](benchmark/chain_support) adds the SIRV-Set4 truth set: the
  read-level separation replicates (FLAIR genuine 8/12 vs false 13/178 with ≥ 3 full-chain
  reads; IsoQuant 5/6 vs 0/4); the engine-level comparison is not evaluable there because
  SQANTI3 classifies most SIRV models `antisense` (not adjudicated).
- [benchmark/gm12878_realdata](benchmark/gm12878_realdata) (real ONT direct-RNA) re-run: the
  chain axis works with exact coordinates on ONT (94.5 % of splice sites exact among
  near-matching reads; 155/285 chains with ≥ 3 exact full-chain reads; ± 5 bp would add 20,
  so no tolerance is shipped); `--platform ont` turns 129 HiFi-gate holds
  (`mapping_without_short_reads`; `ARTIFACT` before ruleset 0.0.5) into 148 `NOVEL_PROBABLE`.
  No truth on that sample.
- The head-to-head ([benchmark/sqanti3_filter_h2h](benchmark/sqanti3_filter_h2h)) re-run
  with the chain axis: at 1 M pairs PanIsoGuard + BAM goes from precision 0.990 / recall
  0.545 to 0.993 / 0.745 (AUPRC 0.974, still tied with the one-line rule); with no
  short reads from 0 calls to 546 genuine / 4 false (recall 0.75, AUPRC 0.953 vs SQANTI3
  rules 0.909, bootstrap CI [+0.029, +0.061]). Per-class at 1 M + BAM: NOVEL_PROBABLE
  193 / 1, KNOWN_FRAGMENT 153 / 11, UNRESOLVED 0 / 6 (the genuine held NIC moved up),
  UNCONFIRMED 25 / 36. The envelope now carries a risk-coverage point per method
  (PanIsoGuard + BAM decides 73 % of isoforms with 1.9 % wrong; the one-line rule decides
  all with 6.6 % wrong).
- [benchmark/refbias_3way](benchmark/refbias_3way) arm C re-run with the chain axis: junction-level
  numbers and the 18 / 28 rescues unchanged; 5,784 / 7,011 isoforms that SQANTI3's filter
  keeps and PanIsoGuard used to hold `UNRESOLVED` are now `NOVEL_PROBABLE` (whole-chain
  reads, no short reads in these samples); `adjudicate` takes 3-6 min per genome-wide run
  instead of 2. Under ruleset 0.0.5: `NOVEL_PROBABLE` 7,081 / 8,368, of which 1,297 / 1,357 are
  SQANTI3 `Artifact`s lifted over the RT-switch sign; `KNOWN_FRAGMENT` 3,925 / 1,854; the
  741 / 605 BAM-only `ARTIFACT`s are now `UNCONFIRMED` (`mapping_without_short_reads`);
  chain-supported isoforms with the intra-priming sign (2,891 / 1,979) stay held.
- [benchmark/refbias_3way](benchmark/refbias_3way) replicated on HG02717: rule level 37/39
  SNV-class junctions (precision 0.88), verdict level 21/39 (precision 0.95), the same
  miss pattern as HG03516; the envelope now holds both individuals. B2's SQANTI3 step had
  failed silently in both runs (frame-less liftoff CDS lines); fixed in `run.sh`, no metric
  depended on it, the cost row did.

### Fixed
- `panisoguard-report` page 1 counted the pre-0.0.6 class names in its ribbon, so on
  current output the trustworthy / needs-a-look / reference-bias boxes were always 0; it now
  counts the current names and maps old files to them once.
- `panisoguard example` no longer uses `std::filesystem`, which bioconda's osx-64 build
  (macOS 10.9 deployment target, libc++ filesystem needs 10.15) cannot compile; the 0.0.6
  autobump PR failed on osx-64 for this reason. POSIX calls do the same job.

### Changed
- **Variant-disrupted motifs are consumed.** A novel junction canonical on the reference
  but non-canonical on every haplotype of the sample counts as the `noncanonical` sign
  (reason suffix `;haplotype_disrupted`), under the same provenance firewall as the rescue
  and off with `ablate --axes variant`. Before, `HaplotypeProvider` computed it and the
  adjudicator dropped it. `evidence` gains `n_novel_jx_variant_disrupted`. No verdict on the
  tracked sets changes (support is unknown without short reads there).

## [0.0.6] - 2026-10-14

### Changed (breaking: output names and columns)
- **Confidence classes renamed.** Names now say the verdict; the evidence is in the new
  columns. `HIGH_CONF_KNOWN` to `KNOWN`, `HIGH_CONF_NOVEL` to `NOVEL_CONFIRMED`,
  `MEDIUM_CONF_NOVEL` to `NOVEL_PROBABLE`, `LOW_CONF_PARTIAL` to `UNCONFIRMED`,
  `AMBIGUOUS` to `UNRESOLVED`, `PAN_REF_RESCUED_FALSE_NOVEL` to `REFERENCE_BIAS` (the
  rescued junction is real; what was false was the artifact flag, not the novelty: 77 of
  the 86 rescued HG03516/HG02717 junctions are novel on the personal genome too).
  `ARTIFACT` is unchanged. Class membership is unchanged except where the rules below say.
- **Two new columns** in `adjudicated.tsv` / `attribution.jsonl`: `verdict` (known /
  confirmed / reference_bias / unconfirmed / artifact / not_adjudicated) and
  `verdict_reason` (the one rule that decided it, e.g. `partial_support`, `no_coverage`,
  `firewall_held`, `ism_intrapriming`). They split the situations the classes mix:
  `UNCONFIRMED` is ISM (0.92 precision on SQANTI-SIM) plus weak novels (0.36-0.56), and
  `UNRESOLVED` is "nothing to test" (0.96) plus firewall holds plus unadjudicated
  categories. `provenance.log` adds verdict counts.
- **Rules (ruleset `0.0.3`).**
  - The BAM mapping gate needs ≥ `min_spanning` (3) reads at a novel junction; with 1-2
    reads a single indel made the fraction 1.0 and decided the verdict alone (45 % of
    HG03516's mapping-artifact calls rested on < 3 reads).
  - `UNSUPPORTED` needs coverage: if none of the isoform's known junctions has short-read
    support either, support is `UNKNOWN` (`no_coverage`), not evidence against.
  - Intra-priming (`degradation`) needs perc_A ≥ 60 and no polyA motif upstream
    (SQANTI3 `polyA_motif_found`, when it ran with `--polyA_motif_list`); 20-30 % of
    perc_A-flagged 3' ends carry a motif and are no longer flagged. The column moved from
    `bio_flags` to `evidence`.
  - A reference-bias rescue carries a BAM mapping sign in its reason
    (`haplotype_variant;mapping_sign`) instead of hiding it; `evidence` gains
    `n_novel_jx_variant_created`, `n_known_junctions`, `n_known_jx_sr_supported`,
    `bam_n_junctions_gated`.
  - `--platform ont` preset: turns the HiFi-calibrated indel-near gate off (it fires on
    ~90 % of ONT junctions).
  - **A reference-bias rescue needs one haplotype (or one pangenome path) carrying every
    novel junction**, not a different one per junction: the per-junction haplotype sets
    are intersected (`evidence.haplotype_consistent`); every-junction-created but no
    common haplotype is held `UNRESOLVED` (`haplotype_inconsistent`). The pangenome
    junction file takes an optional 6th column of path ids; with it, the same rule
    applies (`pangenome_path_consistent`, `path_inconsistent`), without it the counts
    decide as before.
  - **Caller consensus promotes only a chain that was examined**: with the caller chain
    absent or no `--ref-gtf`, `n_callers` is reported but the call stays `UNRESOLVED`.
  - **`--caller-support` is joined by intron-chain fingerprint** (new `fingerprint`
    column in the `combine` matrix), not by native id: two callers reusing one name
    (`transcript_1`) for different chains no longer hand one chain's support to the
    other. Older matrices still join by native id; a name reused across chains is
    warned about.
  - SQANTI3 `RTS_stage` / `all_canonical` / `polyA_motif_found` = `NA` are
    not_evaluable (JSON `null`), no longer `false`.
- `combine` orders monoexonic isoforms by (caller, native id), so their `PIG.NNNNNN`
  ids no longer depend on input order.
- `ablate --axes` rejects an unknown axis name with an error instead of silently ablating
  nothing.
- `provenance.log` records every input (also the reference, haplotype FASTAs and the
  pangenome file) with its size and mtime, and an MD5 per file with `--hash-inputs`.

### Benchmarks (all tracked envelopes re-run with this binary)
- **New: [benchmark/refbias_3way](benchmark/refbias_3way).** The reference-bias rescue
  against an independent standard: HG03516's reads through GRCh38, an SNV-personalized
  diploid, the HPRC phased assembly, and PanIsoGuard post hoc; truth per junction = where
  the same reads splice on the personal genome. Rule level 31/32 SNV-class junctions
  (precision 31/35), verdict level 12/32 (precision 12/13); indel/SV-shifted junctions are
  out of scope by construction; 5 min / 0.4 GB vs 11-12 h / 38-78 GB.
- The `min_spanning` gate changes two earlier numbers: the BAM indel-near trigger now
  catches 14/124 false novel junctions on SQANTI-SIM (was 41/124; still 0 genuine flagged),
  and PanIsoGuard+BAM's AUPRC gain over the one-line short-read rule is within the
  bootstrap interval at every depth (was significant at 250k pairs). Operating points are
  unchanged (precision 0.990, recall 0.545). Per-class precision at 1 M pairs with the
  BAM: NOVEL_CONFIRMED 0.992, NOVEL_PROBABLE 0.979, UNRESOLVED 0.962, UNCONFIRMED 0.789,
  ARTIFACT 0.097.
- The haplotype-consistency rule changed no verdict on the real reference-bias sets
  (HG03516/HG02717 cohort 86/86, GIAB whole-genome cohort 137/137, HG002 chr22, arm C of
  the 3-way benchmark: all unchanged).
- `benchmark/sqanti3_filter_h2h/emit_metrics.py` and `score.py --emit-metrics` of the 3-way
  benchmark now write their envelopes (the head-to-head bootstrap was a scratch script).
- README no longer calls the classes an ordered scale (HIGH > MEDIUM > low); on
  SQANTI-SIM at every short-read depth `UNRESOLVED` is more precise than `UNCONFIRMED`
  (`benchmark/sqanti3_filter_h2h/per_class.py`).

### Added
- **Bundled examples.** `cmake --install` now ships `examples/tiny`, `examples/multi_caller`
  and the study notes' toy data under `<prefix>/share/panisoguard`, so the bioconda package
  and the Docker image carry them. `panisoguard example` lists them and
  `panisoguard example tiny` copies one into the current folder, ready to run
  (`tiny/run.sh`). The bioconda recipe test and the CI container job run an example this way.

## [0.0.5] - 2026-10-04

### Added
- **Study notes** ([notes/](notes/README.md), in Korean): nine notes that follow one toy
  gene from the input files to the verdict (coordinates and novel junctions, short-read
  support, artifact mechanisms, the projection, reference-bias rescue, caller consensus,
  evaluation, and an end-to-end recomputation). The toy inputs are built with real
  SQANTI3 6.0.1 and STAR runs (`notes/data/build_toy.sh`). `notes/check_notes.py`
  recomputes all 81 toy verdicts with the Python standard library and compares them with
  the binary; it runs as the CTest `integration_study_notes`.
- **Copy-paste Quick start.** One block clones, creates a conda env, builds and runs both
  bundled examples; a Docker alternative follows. Both blocks were run verbatim from the README
  in a stock Debian 13 Miniconda container with no system compiler or `ar`. CI now runs the
  Docker route (`container` job) and both examples (CTest `example_tiny`,
  `example_multi_caller`).
- **Non-circular check of the reference-bias rescue**
  ([benchmark/refbias_phasing](benchmark/refbias_phasing)). For heterozygous reference-bias
  junctions in HG03516 and HG02717, the long reads that use the junction are phased with the
  trio-phased HiFi assembly SNVs. 27 of 28 testable junctions pass: 572 of 575 phased junction
  reads come from the haplotype on which the junction is canonical, while both haplotypes are
  expressed at those loci. The one failure (HG03516 chr3:184709997) has junction reads from the
  non-canonical haplotype, all with a 2-bp insertion next to the donor; the rescue is checked
  before the mapping mechanism, so it is rescued anyway. The 34 homozygous junctions cannot be
  phased.
- `adjudicate` warns when SQANTI3 isoform ids do not join: how many are missing from the
  caller isoform file (they fall to `caller_chain_absent`) and how many novel ones are
  missing from the `--caller-support` matrix (no consensus). Both used to be silent.
- `provenance.log` gains a `thresholds` line with every effective rule threshold, so a run
  can be reproduced even if its config file later changes.
- `CITATION.cff` (author, ORCID, license, version): GitHub shows a "Cite this repository"
  button, and Zenodo archives each release with a DOI.

### Changed
- `ruleset_version` is now `builtin-0.0.2` / `default-0.0.2`. The 0.0.4 `PARTIAL` change
  had kept `0.0.1`, so 0.0.3 and 0.0.4 reported the same name for different projections.
  The name is to be bumped with any change to a default threshold or to the projection.
  Verdicts are identical to 0.0.4: no threshold or projection changed in this release.

### Fixed
- **Build failed without system binutils.** conda-forge compilers >= 2.0 install an
  unprefixed `c++` but only a prefixed `ar`, so where no system `/usr/bin/ar` exists (a clean
  container, and this project's own Docker image) CMake found no archiver and linking
  `libpanisoguard_core.a` failed; the Docker build on `main` was broken by it. CI never saw it
  because its runners have system binutils. The core is now an OBJECT library, which needs no
  archiver.
- README / Dockerfile container commands: the command must start with `panisoguard` (a bare
  `adjudicate` is "not found"), and `-u "$(id -u):$(id -g)"` is needed to write outputs into
  the mounted folder.
- `examples/tiny/expected/sample.provenance.log` still said `tool_version 0.0.3`, so the
  README quick example failed its own diff; nothing ran it. The diff now ignores the
  version line, and the example runs as the CTest `example_tiny`.
- `config/rules.default.toml` header still quoted "AUPRC 0.970 vs 0.831 baseline" and an
  unmet GATE-1.
- `docs/decision_engine.md`: the indel-near fraction does drive the mapping mechanism
  (since 0.0.4); `rule_trace` records only the first-matching mechanism, not every flag;
  `ablate --axes consensus` (not `--without`); the `UNKNOWN` reason is
  `short_read/catalog_axis_absent`. Matching stale comment in `src/core/adjudicator.cpp`.
- `docs/validation.md`: the proposed independent check of the reference-bias rescue
  ("do junction reads carry the alt allele?") cannot work, because the motif-creating base
  is intronic and never in those reads; replaced with phasing / carrier comparison.
- README: the bioconda package is on the channel (it said the recipe was still in review).

### CI / tooling
- Bioconda recipe passes `${CMAKE_ARGS}` to CMake (bioconda review suggestion).

## [0.0.4] - 2026-09-27

The flagship change is the **multi-caller consensus axis**, plus a PDF report tool, a
container, a large round of validation, a head-to-head against the SQANTI3 filter, and the
`PARTIAL` projection fix it exposed. PanIsoGuard is now positioned as a traceable-verdict
tool, not a more accurate filter (see README, "How it compares").

### Added
- **BAM mapping axis: indel-near now feeds the verdict.** The read-level
  `bam_frac_indel_near` and `bam_frac_softclip` fractions were measured at every junction
  but never acted on (only low-MAPQ / supplementary did). **`indel_near`** is now a
  `mapping_or_repeat` trigger (`max_indel_near_frac`, default 0.5). Validated on chr22
  SQANTI-SIM: it separates genuine novel junctions (max 0.190) from false (mean 0.350)
  and, gated at 0.5, catches **41/124 false at 100 % precision** with **0 genuine loss**.
  (Its earlier specificity lift 0.946 to 0.966 came from 3 partially-supported false novels
  that the PARTIAL fix below now handles without the BAM; on this set it now only sharpens
  attribution, 24 `LOW_CONF_PARTIAL` to `ARTIFACT`.)
  **`softclip`** is wired but **disabled by default** (`max_softclip_frac = 1.01`): the
  feature is a *terminal* soft-clip (not junction-proximal), so a default-on gate would
  risk demoting genuine novels on noisy reads; opt-in only. New
  [benchmark/bam_axis](benchmark/bam_axis) + unit test.
- **Multi-caller consensus axis.** `adjudicate --caller-support <combine matrix>` feeds
  cross-caller agreement into the verdict: when short-read support is `UNKNOWN`, a novel
  chain recovered by ≥ `consensus_min_callers` (default 2) callers is promoted
  `AMBIGUOUS` to `MEDIUM_CONF_NOVEL` (never `HIGH`; a mapping artifact still preempts).
  Ablate with `ablate --axes consensus`; emitted as `consensus_evaluable` / `n_callers`
  in `attribution.jsonl`.
- **`panisoguard-report`**: an optional Python companion that renders a publication-grade,
  SQANTI3-style multi-page **PDF report** from adjudication output (`python/`). Console
  entry point + `pyproject.toml`; matplotlib is its only dependency.
- **Container**: a multi-stage `Dockerfile` that builds the C++ binary from source and
  bundles `panisoguard-report` (works without waiting on the conda release).
- **Quickstarts**: `examples/multi_caller/` (self-contained, offline, shows the consensus
  gradient) and `examples/report/` (an 8-page showcase PDF + generator).
- **Validation benchmarks** (all git-tracked, schema-checked):
  `pangenome` (GATE-1 on the real HPRC v1.1 chr22 graph),
  `pangenome_public` (GM12878 + K562 whole-genome specificity),
  `multicaller` (5 callers, truth-scored; PR curve over the consensus threshold) +
  `sirv_multicaller` (the consensus generalized to a 2nd reference, SIRV-Set4),
  `wholegenome_multicaller` (real GM12878 + the union-vs-consensus decision impact),
  `merge_comparison` (head-to-head vs gffcompare / TAMA), `hg002_wholegenome`
  (variant-rescue yield), `giab_cohort_rescue` (rescue across a 4-individual GIAB
  cohort: 137/137, 0 false), `bam_axis` (wiring the indel-near / soft-clip read
  signals: 41/124 false caught, 0 genuine loss), and
  `gm12878_realdata` (the BAM axis on a real ONT dataset: soft-clip default-off
  borne out (98 % fire rate on ONT) and the mapping thresholds shown to
  be chemistry-dependent; reference-bias rescue 0/1364 on the reference-grade sample), and
  `refbias_cohort` + `hg03516_refbias` (the **positive real-data application, replicated**:
  the reference-bias rescue fires on real PacBio Iso-Seq from **two** divergent West African
  individuals, HG03516 (ESN) + HG02717 (GWD), HPRC R2: **86 reference-bias novel junctions
  (77 novel vs GENCODE), 86/86 rescued, 0 false, firewall holds all 86**, with no false rescue in the scan
  across both genomes, vs 0 on reference-grade GM12878; caveats stated: the
  reference-bias rescue firing on real divergent-genome RNA).

### Fixed
- **`PARTIAL` short-read support no longer promotes to `MEDIUM_CONF_NOVEL`.** An isoform
  with some but not all novel junctions corroborated was called a confident novel. The
  head-to-head against the SQANTI3 filter showed these were exactly PanIsoGuard's extra
  false positives. `PARTIAL` now always projects to `LOW_CONF_PARTIAL`. SQANTI-SIM:
  precision 0.982 to 0.989, specificity 0.946 to 0.966, AUPRC 0.970 to 0.971, recall
  unchanged.
- **`config/rules.default.toml` silently disabled the consensus axis**: `consensus_min_callers`
  was left as a `999` "reserved" sentinel after the axis was wired, so passing
  `--config config/rules.default.toml` turned consensus off. Set to the built-in default (2)
  and guarded by a new `integration_config_equivalence` regression test.
- **Report page-2 projection grid** mis-coloured rescue-mechanism cells
  (`variant_created` / `population_known` bypass the grid); restricted to the artifact
  mechanisms.
- Hardened junction aggregation and provenance.

### Changed
- **Repositioned as a traceable-verdict tool, not a better filter.** New
  [benchmark/sqanti3_filter_h2h](benchmark/sqanti3_filter_h2h) compares PanIsoGuard with
  the SQANTI3 rules / ML filter and a one-line short-read rule on SQANTI-SIM truth,
  using oracle and simulated Illumina junctions. PanIsoGuard ties the one-line rule on
  AUPRC; only the BAM axis adds a small gain. Recall is much lower because of
  abstention. With no short reads it is worse than the SQANTI3 rules filter. The README
  now says this up front. The "AUPRC 0.970 vs 0.831 baseline" claim is dropped: 0.831 was
  the positive rate, not a method. `docs/validation.md` now states that the
  reference-bias benchmarks use the rescue rule's own criterion as truth.
- **Positioning** (after head-to-head benchmarking): `combine` is a
  re-implementation of `gffcompare -i` (not a novel merge), the ≥ 3-caller consensus precision is
  similar under every matcher, and the reference-bias rescue is a **high-specificity, high-sensitivity
  check with a low base rate** (~1 in 18k introns genome-wide), a correctness
  check, not a high-yield discovery engine. New
  [docs/relationship_to_merge_tools.md](docs/relationship_to_merge_tools.md).
- **SQANTI3 attribution**: independence disclaimer + citation (Pardo-Palacios *et al.*,
  *Nat Methods* 2024) + the "rescue" name-clash disambiguation.
- README: a Table of Contents + a "When to use PanIsoGuard" section.

### CI / tooling
- `scripts/check_version_sync.py` + CI lint: the version must be identical across
  `CMakeLists.txt`, `python/pyproject.toml`, and `recipes/bioconda/meta.yaml`.
- `integration_config_equivalence` CTest (shipped config == built-in defaults; consensus fires).
- `report-tool` CI job: `pip install ./python` + render the showcase fixture to a valid PDF.
- Actions bumped to Node 24 runtimes (checkout v5, setup-micromamba v3).

## [0.0.3] / [0.0.2] / [0.0.1]

Initial pre-release line: the C++ adjudicator (2-axis projection, reference-bias rescue +
circularity firewall), the `adjudicate` / `combine` / `benchmark` / `ablate` subcommands,
and the first tracked benchmark suite. See the git history for details.
