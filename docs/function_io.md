# Function / module I/O

The main modules and their input and output contracts. Types are defined under
[`include/panisoguard/`](../include/panisoguard/).

## Input readers

| Module | Input | Output | Purpose |
|--------|-------|--------|---------|
| SQANTI reader (`sqanti_reader.cpp`) | SQANTI3 `*_classification.txt` | `SqantiTable` (`SqantiRecord[]`) | Load structural category + QC priors (name-indexed columns). |
| GTF/BED reader (`gtf_reader.cpp` / `bed12_reader.cpp`) | caller isoform GTF or BED12 | `isoform_id` to `IntronChain` map | Convert transcript structures into normalized 0-based half-open intron chains. |
| Catalog builder (`gtf_reader.cpp`) | reference GTF | `Catalog` | Build the known-intron / known-transcript catalog (strand-aware `has_intron`). |
| SJ.tab reader (`sj_tab_reader.cpp`) | STAR `SJ.out.tab` | `SjTable` | Short-read junction set with exact-coordinate lookup. |
| Pangenome reader (`pangenome_reader.cpp`) | graph-junction TSV | `PangenomeJunctions` | Junctions present on a pangenome graph haplotype path. |
| FASTA fetcher (`variant_motif.cpp`) | genome + haplotype FASTA (`faidx`) | `FastaFetcher` / `HaplotypeProvider` | Compare splice motifs between reference and personalized haplotypes. |
| VCF haplotypes (`vcf_haplotypes.cpp`) | indexed VCF/BCF (`synced_bcf_reader`) | `VcfHaplotypes` / `HaplotypeProvider` | Apply sample SNVs, indels and phase sets at splice boundaries and read-fit windows. |
| BAM reader (`bam_features.cpp`) | indexed BAM/CRAM (htslib) | `BamReader` | Per-junction mapping features, whole-chain read support, and junction reads for phasing/fit. |

## Core

| Module | Input | Output | Purpose |
|--------|-------|--------|---------|
| Built-in classifier (`classify.cpp`) | caller isoforms, `Catalog`, optional `FastaFetcher` | `SqantiTable` | Compute structural categories, splice motifs and downstream 3' A content for `--no-sqanti3`. |
| Fingerprint (`fingerprint.cpp`) | `IntronChain` | 64-bit hash | FNV-1a over chrom+strand+sorted introns; caller-agnostic identity. |
| Consensus / combine (`consensus.cpp`) | multiple callers' chains | `PIG.NNNNNN` ids + caller-support matrix | Integrate isoforms across callers by fingerprint. |
| Adjudicator (`adjudicator.cpp`) | `SqantiTable`, `id` to `IntronChain` map, optional `Catalog`/`SjTable`/`BamReader`/`HaplotypeProvider`/`PangenomeJunctions` | `AdjudicationResult[]` | Per isoform: detect novel junctions, assemble `EvidenceVector`, apply `RuleEngine`. |
| RuleEngine (`rules.cpp`) | `EvidenceVector` | `Verdict` | Deterministic projection to confidence class + primary mechanism + circularity flag + `rule_trace`. |

## Analysis (reviewer-facing)

| Module | Input | Output | Purpose |
|--------|-------|--------|---------|
| Realignment to other people's genomes (`realign.cpp`, `realign`) | caller isoforms, reference GTF and FASTA, the long-read BAM, a panel of assemblies with their PAF, minimap2 | `RealignResult` (`HaplotypeReads` per junction and haplotype) written to `<prefix>.realign.tsv` / `.realign_haplotypes.tsv`, and `<prefix>.pangenome_junctions.tsv` | Reference-bias candidates without the sample's DNA; its junction list is the pangenome input of `adjudicate`. |
| Decoy chains (`decoys.cpp`, `decoys`) | reference GTF transcripts (grouped by gene) + the long-read BAM | `Decoy[]` (novel-in-catalog recombinants of two annotated transcripts at a shared intron, never an annotated chain or a piece of one) written to `<prefix>.decoys.tsv` / `.decoys.json` with each decoy's whole-chain read count | A per-dataset upper bound on the chain axis's false-lift rate (`BamReader::chain_support` on chains the annotation does not know). |

## Output writer

| Module | Input | Output | Purpose |
|--------|-------|--------|---------|
| Result writer (`result_writer.cpp`) | `AdjudicationResult[]` + `JunctionRow[]` + `RunProvenance` | `<prefix>.adjudicated.tsv`, `.junctions.tsv`, `.attribution.jsonl`, `.provenance.log` | TSV verdicts; per-isoform evidence and `rule_trace` in the JSONL; per-junction evidence; and run provenance. |
| Kept-isoform export (`write_kept_isoforms`, `adjudicate --write-kept`) | the input isoform GTF / BED12 + the ids whose `verdict` is in `--keep-verdicts` (`reference_bias` without the isoforms whose novel intron is no splice in the sample; `reference_bias_deletion` names those) | a copy of the input holding only those records | A verdict-filtered annotation for downstream quantification; the provenance log names the file and the verdict list. |

## Key data types

| Type | Fields (abridged) |
|------|-------------------|
| `IntronChain` | `chrom`, `strand`, `introns: Junction[]` (0-based half-open) |
| `EvidenceVector` | novel-junction counts, short-read support count, BAM worst-case fractions, SQANTI prior flags, variant/pangenome rescue flags + circularity-risk state |
| `Verdict` | `confidence: ConfidenceClass`, `verdict: string`, `verdict_reason: string`, `primary_mechanism: Mechanism`, `circularity_flag: bool`, `rule_trace: string[]` |
| `AdjudicationResult` | `isoform_id`, `chrom`, `strand`, `structural_category`, `evidence`, `verdict` |
