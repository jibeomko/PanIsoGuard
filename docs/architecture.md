# Architecture

PanIsoGuard is an adjudication layer: it consumes the output of long-read
isoform callers (with SQANTI3 classification, or built-in `--no-sqanti3`
classification) plus optional evidence inputs, and re-classifies each
*novel* isoform into a confidence class with a mechanistic attribution and a
provenance/circularity flag. It does not call isoforms; when given a SQANTI3
classification table, it consumes SQANTI3's QC features as priors without
recomputing them.

The codebase (C++17, htslib-only) is organized into five layers, from the user
boundary inward:

## Map

```mermaid
%%{init: {"theme": "base", "themeCSS": "svg { background: #ffffff; }", "themeVariables": {"background": "#ffffff", "mainBkg": "#ffffff", "fontSize": "17px", "fontFamily": "Arial, sans-serif", "primaryTextColor": "#111827", "lineColor": "#334155", "arrowheadColor": "#334155"}, "flowchart": {"htmlLabels": true, "curve": "linear", "nodeSpacing": 24, "rankSpacing": 32}}}%%
flowchart LR
  CLI["<b>CLI</b><br/>adjudicate | combine<br/>decoys | example"]
  Iso["<b>Isoform inputs</b><br/>GTF/BED12<br/>SQANTI3 classification"]
  Context["<b>Evidence context</b><br/>reference GTF | SJ.tab<br/>BAM/CRAM | FASTA | graph TSV"]
  Rules["<b>Rule gates</b><br/>rules.default.toml"]

  Normalize["<b>1. Normalize</b><br/>src/io readers<br/>typed transcript + junction models"]
  Consensus["<b>2. Merge callers</b><br/>intron-chain fingerprints<br/>caller support matrix"]
  Evidence["<b>3. Build evidence</b><br/>SQANTI3 QC<br/>short-read SJ<br/>Long Read BAM mapping<br/>Variant/Haplotype<br/>Pangenome"]
  Decide["<b>4. Decide</b><br/>EvidenceVector to RuleEngine<br/>class + mechanism + trace"]
  Outputs["<b>Outputs</b><br/>*.adjudicated.tsv | *.junctions.tsv<br/>*.attribution.jsonl | *.provenance.log<br/>caller_support_matrix.tsv"]

  CLI --> Normalize
  Iso --> Normalize
  Normalize --> Consensus
  Consensus --> Evidence
  Evidence --> Decide
  Decide --> Outputs
  Context --> Evidence
  Rules --> Decide
  Consensus -.-> Outputs

  classDef command fill:#fff7e6,stroke:#b7791f,stroke-width:1.8px,color:#3a2500,font-size:17px;
  classDef input fill:#edf6ff,stroke:#2f6fa8,stroke-width:1.8px,color:#0f2438,font-size:17px;
  classDef process fill:#eefaf1,stroke:#2f855a,stroke-width:1.8px,color:#102a16,font-size:17px;
  classDef evidence fill:#f5f0ff,stroke:#6b46c1,stroke-width:2px,color:#241447,font-size:17px;
  classDef decision fill:#fff1f1,stroke:#c53030,stroke-width:2.2px,color:#3b0d0d,font-size:17px;
  classDef output fill:#edfafa,stroke:#2c7a7b,stroke-width:1.8px,color:#0f2f2f,font-size:17px;

  class CLI command;
  class Iso,Context,Rules input;
  class Normalize,Consensus process;
  class Evidence evidence;
  class Decide decision;
  class Outputs output;
  linkStyle default stroke:#334155,stroke-width:3.5px;
```

## 1. CLI layer

User-facing subcommands, dispatched samtools-style from
[`src/cli/main.cpp`](../src/cli/main.cpp):

| Command | Source | Purpose |
|---------|--------|---------|
| `adjudicate` | [`cmd_adjudicate.cpp`](../src/cli/cmd_adjudicate.cpp) | classify novel isoforms into 4 output files |
| `combine`    | [`cmd_combine.cpp`](../src/cli/cmd_combine.cpp) | integrate multiple callers by intron-chain fingerprint |
| `decoys`     | [`cmd_decoys.cpp`](../src/cli/cmd_decoys.cpp) | per-dataset false-lift bound of the whole-chain read support |
| `example`    | [`cmd_example.cpp`](../src/cli/cmd_example.cpp) | copy a bundled example into a working folder |

Argument parsing and the shared load-and-run path live in
[`run_common.cpp`](../src/cli/run_common.cpp).

## 2. Input reader layer

In-house parsers (no external parsing deps) under [`src/io/`](../src/io/):

- **SQANTI3 classification** (`sqanti_reader.cpp`): name-indexed columns, tolerant
  to SQANTI3's appended filter columns.
- **Caller isoforms**: BED12 (`bed12_reader.cpp`) or GTF (`gtf_reader.cpp`).
- **Reference GTF**: known-intron/known-transcript catalog (`gtf_reader.cpp`).
- **STAR `SJ.tab`** (`sj_tab_reader.cpp`): short-read splice junctions.
- **Pangenome junctions** (`pangenome_reader.cpp`): graph-haplotype-supported junctions.
- **BAM/CRAM** (`src/evidence/bam_features.cpp`, htslib), **haplotype FASTA**
  (`src/evidence/variant_motif.cpp`, htslib `faidx`), and **haplotype VCF/BCF**
  (`src/evidence/vcf_haplotypes.cpp`, htslib `synced_bcf_reader`) are opened by the
  evidence layer.

## 3. Core data model

Every transcript structure is normalized into a **0-based half-open intron chain**
([`include/panisoguard/types.hpp`](../include/panisoguard/types.hpp): `Junction`,
`IntronChain`, `Strand`). This single convention lets `SJ.tab`, GTF, BED12, and
pangenome coordinates be compared by exact equality. One derived structure:

- **Intron-chain fingerprint** (`src/core/fingerprint.cpp`): an FNV-1a hash over
  `chrom + strand + sorted introns`; used by `combine` to merge isoforms across
  callers that use different running-ID schemes.

## 4. Evidence layer

Given a novel junction, each axis produces an orthogonal, independently-skippable
signal (an absent input means the axis is *not_evaluable*, never silently treated as
for/against):

| Axis | Module | Signal |
|------|--------|--------|
| Short-read SJ | `SjTable::find_exact` | the junction is corroborated by STAR `SJ.tab` |
| Long-read BAM | `BamReader::features_at_junction`, `chain_support` | junction spanning / MAPQ / supplementary / indel features and whole-chain read counts |
| SQANTI priors | classification table or `classify_isoforms` | `RTS_stage`, `all_canonical`, `perc_A_downstream_TTS` (`polyA_motif_found` when present) |
| Variant motif | `HaplotypeProvider::motifs`, `read_fit` | a splice motif created or destroyed on a haplotype of the sample, a deletion equal to the junction, or reads fitting the haplotype without a gap |
| Read haplotype | `BamReader::junction_reads`, `read_phase` | whether the reads that use a junction explained on some haplotypes come from those haplotypes |
| Pangenome | `PangenomeJunctions::find_exact` | the junction is realizable on a pangenome graph path |
| Caller consensus | `CallerSupport` | number of independent callers recovering the intron chain |

All signals are assembled into one `EvidenceVector`
([`verdict.hpp`](../include/panisoguard/verdict.hpp)) per isoform by the adjudicator
([`src/core/adjudicator.cpp`](../src/core/adjudicator.cpp)).

## 5. Decision layer

The `RuleEngine` ([`src/core/rules.cpp`](../src/core/rules.cpp)) is a deterministic
projection of the `EvidenceVector` onto a `Verdict` (confidence class + primary
mechanism + circularity flag + `rule_trace`). Thresholds live in a runtime
[`config/rules.default.toml`](../config/rules.default.toml); the projection logic and
the reference-bias circularity firewall are documented in
[decision_engine.md](decision_engine.md).

## Data flow

```text
inputs -> [readers] -> SqantiTable + {id -> IntronChain} + Catalog + (SjTable/BAM/Haplotype/Pangenome)
                              |
                              v
                    [adjudicator] per isoform: novel-junction detection + evidence collection
                              |
                              v
                    EvidenceVector -> [RuleEngine.evaluate] -> Verdict
                              |
                              v
              .adjudicated.tsv / .junctions.tsv / .attribution.jsonl (rule_trace) / .provenance.log
```

## Design properties

- **Deterministic + auditable**: every verdict carries a `rule_trace` listing the
  rules that fired; no randomness in the decision path.
- **Orthogonal axes**: each evidence axis is optional, so a run with only SQANTI priors
  still produces verdicts that say which axes were checked.
- **Circularity firewall**: a rescue that would rest on the sample's own RNA-derived
  data is held `UNRESOLVED`, not promoted (variant and pangenome axes both gated).
- htslib-only: the sole non-vendored dependency (`realign` also runs `minimap2` as a program); toml++ and Catch2 are vendored
  single-header components.

## Repository layout

```text
PanIsoGuard/
|-- README.md                       # overview, quick start, usage
|-- CMakeLists.txt                  # C++17/CMake build, install target, test wiring
|-- cmake/FindHTSlib.cmake          # finds htslib for source and conda builds
|-- config/rules.default.toml        # default thresholds and rule switches
|-- panel/                           # what `realign` uses: deletion list, assembly table, download script
|-- include/panisoguard/             # C++ headers, one interface per module
|   |-- types.hpp, version.hpp       # Junction, IntronChain, Transcript, Evidence primitives
|   |-- adjudicator.hpp, classify.hpp# per-isoform evidence collection, built-in --no-sqanti3 classifier
|   |-- rules.hpp, verdict.hpp       # rule configuration, classes, mechanisms, rule traces
|   |-- consensus.hpp, fingerprint.hpp, decoys.hpp
|   |-- gtf.hpp, bed12.hpp, sqanti.hpp, sj_tab.hpp, pangenome.hpp, tsv.hpp
|   `-- bam_features.hpp, variant_motif.hpp, realign.hpp, result_writer.hpp
|-- src/
|   |-- cli/                         # commands: adjudicate, combine, realign, decoys, example
|   |-- io/                          # SQANTI/GTF/BED12/SJ/pangenome readers + result writer
|   |-- evidence/                    # BAM, FASTA and VCF evidence (via htslib), realignment
|   `-- core/                        # caller matching, reference catalog, rules, verdicts
|-- tests/
|   |-- unit/                        # Catch2 tests, module by module
|   |-- vcf_phase_matrix.py, vcf_random_invariance.py   # property checks of the VCF haplotype route
|   `-- data/tiny/                   # minimal BAM/GTF/BED/SQANTI/SJ/FASTA test files
|-- docs/                            # architecture, algorithm, input formats, validation plan
|-- docs/figures/                    # README figures (SVG sources + rendered PNGs)
|-- benchmark/                       # benchmarks on simulated and real data, with results
|-- examples/                        # tiny, multi_caller (with expected outputs), worked_locus
|-- recipes/bioconda/                # Bioconda meta.yaml and build.sh
|-- thirdparty/                      # bundled header-only libraries and their licenses
|-- LICENSE
`-- THIRDPARTY.txt
```
