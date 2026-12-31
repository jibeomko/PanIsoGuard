cmake_minimum_required(VERSION 3.20)
project(panisoguard VERSION 0.1.2 LANGUAGES CXX C)

# --- Standards ---------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_C_STANDARD 11)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# --- Options -----------------------------------------------------------------
option(PANISOGUARD_BUILD_TESTS "Build the unit-test suite" ON)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# Prefer the active conda prefix when locating htslib.
if(DEFINED ENV{CONDA_PREFIX})
  list(APPEND CMAKE_PREFIX_PATH "$ENV{CONDA_PREFIX}")
endif()

# --- htslib (required, never vendored, dynamically linked) -------------------
find_package(HTSlib 1.17 REQUIRED)

# Hard-fail early if the linked htslib predates the 64-bit faidx, index-loading and
# synced-BCF symbols PanIsoGuard calls (the newest, faidx_seq_len64, came with htslib 1.17).
include(CheckCXXSourceCompiles)
set(CMAKE_REQUIRED_INCLUDES "${HTSLIB_INCLUDE_DIRS}")
set(CMAKE_REQUIRED_LIBRARIES "${HTSLIB_LIBRARIES}")
check_cxx_source_compiles("
#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/tbx.h>
#include <htslib/vcf.h>
int main() {
  (void)&faidx_fetch_seq64;
  (void)&faidx_seq_len64;
  (void)&hts_idx_load3;
  (void)&tbx_index_load3;
  (void)&sam_itr_queryi;
  (void)&bcf_sr_seek;
  (void)&bcf_hdr_set_samples;
  return 0;
}
" HTSLIB_HAS_PANISOGUARD_SYMBOLS)
unset(CMAKE_REQUIRED_INCLUDES)
unset(CMAKE_REQUIRED_LIBRARIES)
if(NOT HTSLIB_HAS_PANISOGUARD_SYMBOLS)
  message(FATAL_ERROR
    "Linked htslib is missing a symbol PanIsoGuard calls (faidx_seq_len64 needs htslib 1.17). "
    "Install htslib >= 1.17, e.g.  conda install -c conda-forge -c bioconda 'htslib>=1.17'")
endif()
message(STATUS "PanIsoGuard: using htslib ${HTSLIB_VERSION} (${HTSLIB_LIBRARY})")

# --- Core library ----------------------------------------------------------
# OBJECT, not STATIC: the core is internal (only the executable is installed), and an object
# library needs no archiver. conda-forge compilers >= 2.0 ship an unprefixed c++ but only a
# prefixed ar, so without system binutils CMake finds no `ar` and a STATIC build fails.
add_library(panisoguard_core OBJECT
  src/core/fingerprint.cpp
  src/core/consensus.cpp
  src/core/verdict.cpp
  src/core/rules.cpp
  src/core/adjudicator.cpp
  src/core/decoys.cpp
  src/core/classify.cpp
  src/evidence/bam_features.cpp
  src/evidence/variant_motif.cpp
  src/evidence/vcf_haplotypes.cpp
  src/evidence/realign.cpp
  src/io/sj_tab_reader.cpp
  src/io/pangenome_reader.cpp
  src/io/gtf_reader.cpp
  src/io/bed12_reader.cpp
  src/io/sqanti_reader.cpp
  src/io/result_writer.cpp
)
target_include_directories(panisoguard_core PUBLIC "${CMAKE_SOURCE_DIR}/include")
target_include_directories(panisoguard_core SYSTEM PUBLIC "${CMAKE_SOURCE_DIR}/thirdparty")  # vendored: toml++
target_link_libraries(panisoguard_core PUBLIC HTSlib::hts)
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set(PANISOGUARD_WARNINGS -Wall -Wextra -Wshadow)
endif()
target_compile_options(panisoguard_core PRIVATE ${PANISOGUARD_WARNINGS})

# --- CLI ---------------------------------------------------------------------
add_executable(panisoguard
  src/cli/main.cpp
  src/cli/run_common.cpp
  src/cli/cmd_combine.cpp
  src/cli/cmd_adjudicate.cpp
  src/cli/cmd_example.cpp
  src/cli/cmd_decoys.cpp
  src/cli/cmd_realign.cpp
)
target_link_libraries(panisoguard PRIVATE panisoguard_core)
target_compile_options(panisoguard PRIVATE ${PANISOGUARD_WARNINGS})
target_compile_definitions(panisoguard PRIVATE PANISOGUARD_VERSION="${PROJECT_VERSION}")
# `panisoguard example` looks for the bundled examples next to the installed binary
# (<prefix>/share/panisoguard) and falls back to the source checkout for a build-tree binary.
target_compile_definitions(panisoguard PRIVATE PANISOGUARD_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

install(TARGETS panisoguard RUNTIME DESTINATION bin)
# The bundled examples ship with the binary (so the bioconda package and the Docker image
# carry them); `panisoguard example <name>` copies one into a working folder.
install(DIRECTORY examples/tiny examples/multi_caller examples/worked_locus DESTINATION share/panisoguard/examples
        USE_SOURCE_PERMISSIONS PATTERN "output" EXCLUDE)
# What `panisoguard realign` needs beside minimap2: the deletion list it reads by default, and the
# script and the table that download the assemblies.
install(DIRECTORY panel DESTINATION share/panisoguard USE_SOURCE_PERMISSIONS)

# --- Tests -------------------------------------------------------------------
if(PANISOGUARD_BUILD_TESTS)
  enable_testing()
  # Smoke test: the binary links and reports its version with exit code 0.
  add_test(NAME version_smoke COMMAND panisoguard --version)

  add_executable(panisoguard_tests
    tests/unit/test_main.cpp
    tests/unit/fingerprint_test.cpp
    tests/unit/sj_tab_test.cpp
    tests/unit/pangenome_test.cpp
    tests/unit/gtf_test.cpp
    tests/unit/bed12_test.cpp
    tests/unit/io_robustness_test.cpp
    tests/unit/sqanti_test.cpp
    tests/unit/consensus_test.cpp
    tests/unit/rules_test.cpp
    tests/unit/adjudicator_test.cpp
    tests/unit/bam_features_test.cpp
    tests/unit/variant_motif_test.cpp
    tests/unit/vcf_haplotypes_test.cpp
    tests/unit/classify_test.cpp
    tests/unit/decoys_test.cpp
    tests/unit/realign_test.cpp
  )
  target_link_libraries(panisoguard_tests PRIVATE panisoguard_core)
  target_compile_options(panisoguard_tests PRIVATE ${PANISOGUARD_WARNINGS})
  target_include_directories(panisoguard_tests SYSTEM PRIVATE
    "${CMAKE_SOURCE_DIR}/thirdparty")  # vendored: catch2/catch.hpp
  target_compile_definitions(panisoguard_tests PRIVATE
    PANISOGUARD_TEST_DATA_DIR="${CMAKE_SOURCE_DIR}/tests/data/tiny")
  add_test(NAME unit COMMAND panisoguard_tests)
  # The README Quick start examples must keep matching their checked-in expected outputs.
  foreach(ex tiny multi_caller)
    add_test(NAME example_${ex}
      COMMAND bash "${CMAKE_SOURCE_DIR}/examples/${ex}/run.sh" "${CMAKE_BINARY_DIR}/example_${ex}_out")
    set_tests_properties(example_${ex} PROPERTIES ENVIRONMENT "PANISOGUARD=$<TARGET_FILE:panisoguard>")
  endforeach()
  # `panisoguard example` must find a bundled example, copy it, and the copy must still run.
  add_test(NAME example_copy
    COMMAND bash -c "rm -rf '${CMAKE_BINARY_DIR}/example_copy' && '$<TARGET_FILE:panisoguard>' example tiny '${CMAKE_BINARY_DIR}/example_copy' && bash '${CMAKE_BINARY_DIR}/example_copy/run.sh'")
  set_tests_properties(example_copy PROPERTIES ENVIRONMENT "PANISOGUARD=$<TARGET_FILE:panisoguard>")
  # --write-kept: the input GTF filtered to the kept verdicts (tiny: iso_known known,
  # iso_novel_supported confirmed, iso_novel_artifact artifact; the kept file must hold the
  # first two and not the third).
  add_test(NAME integration_write_kept
    COMMAND bash -c "mkdir -p '${CMAKE_BINARY_DIR}/write_kept' && cd '${CMAKE_SOURCE_DIR}/examples/tiny' && '$<TARGET_FILE:panisoguard>' adjudicate --classification data/classification.tsv --isoforms-gtf data/caller.gtf --ref-gtf data/reference.gtf --sj-tab data/short_read.SJ.tab --out-prefix '${CMAKE_BINARY_DIR}/write_kept/sample' --write-kept '${CMAKE_BINARY_DIR}/write_kept/kept.gtf' >/dev/null 2>&1 && grep -q 'transcript_id \"iso_novel_supported\"' '${CMAKE_BINARY_DIR}/write_kept/kept.gtf' && grep -q 'transcript_id \"iso_known\"' '${CMAKE_BINARY_DIR}/write_kept/kept.gtf' && ! grep -q 'iso_novel_artifact' '${CMAKE_BINARY_DIR}/write_kept/kept.gtf' && grep -q '^kept_verdicts' '${CMAKE_BINARY_DIR}/write_kept/sample.provenance.log'")

  # argument checks: each wrong combination exits non-zero with a message naming the option;
  # --write-kept on BED12 input filters the BED
  add_test(NAME integration_cli_argument_checks
    COMMAND bash -c "cd '${CMAKE_SOURCE_DIR}/examples/tiny' && P='$<TARGET_FILE:panisoguard>' && T='${CMAKE_SOURCE_DIR}/tests/data/tiny' && O='${CMAKE_BINARY_DIR}/cli_checks' && rm -rf \"$O\" && mkdir -p \"$O\" && B='--classification data/classification.tsv --isoforms-gtf data/caller.gtf --ref-gtf data/reference.gtf' && ( ! $P adjudicate $B --platform pacbio --out-prefix $O/a 2>&1 | grep -q 'platform' ) && exit 1; ( ! $P adjudicate $B --isoforms-bed $T/mini.bed --out-prefix $O/b 2>&1 | grep -q 'mutually exclusive' ) && exit 1; ( ! $P adjudicate $B --reference $T/two_jx_ref.fa --reference-haplotype $T/two_jx_hapA.fa --haplotype-vcf $T/two_jx_split.vcf.gz --out-prefix $O/c 2>&1 | grep -q 'same haplotypes two ways' ) && exit 1; ( ! $P adjudicate $B --vcf-sample S1 --out-prefix $O/d 2>&1 | grep -q 'needs --haplotype-vcf' ) && exit 1; ( ! $P adjudicate $B --reference-haplotype $T/two_jx_hapA.fa --out-prefix $O/e 2>&1 | grep -q 'reference' ) && exit 1; ( ! $P adjudicate $B --reference $T/two_jx_ref.fa --haplotype-vcf $T/two_jx_split.vcf.gz --haplotype-vcf $T/two_jx_split.vcf.gz --out-prefix $O/f 2>&1 | grep -q 'same file' ) && exit 1; $P adjudicate --no-sqanti3 --isoforms-bed $T/mini.bed --ref-gtf $T/mini.gtf --write-kept $O/kept.bed --out-prefix $O/g >/dev/null 2>&1 && [ \"$(wc -l < $O/kept.bed)\" -ge 1 ] && grep -q '^kept_verdicts' $O/g.provenance.log")

  add_test(NAME integration_validation_bam_same_file
    COMMAND bash -c "rm -rf '${CMAKE_BINARY_DIR}/vbam' && mkdir -p '${CMAKE_BINARY_DIR}/vbam' && cd '${CMAKE_SOURCE_DIR}/examples/tiny' && ! '$<TARGET_FILE:panisoguard>' adjudicate --classification data/classification.tsv --isoforms-gtf data/caller.gtf --ref-gtf data/reference.gtf --bam '${CMAKE_SOURCE_DIR}/tests/data/tiny/mini.bam' --validation-bam '${CMAKE_SOURCE_DIR}/tests/data/tiny/mini.bam' --out-prefix '${CMAKE_BINARY_DIR}/vbam/sample' 2>'${CMAKE_BINARY_DIR}/vbam/err.txt' && grep -q 'same file as --bam' '${CMAKE_BINARY_DIR}/vbam/err.txt' && ! test -e '${CMAKE_BINARY_DIR}/vbam/sample.adjudicated.tsv'")

  add_test(NAME integration_validation_bams_duplicate
    COMMAND bash -c "mkdir -p '${CMAKE_BINARY_DIR}/vbam_dup' && cd '${CMAKE_SOURCE_DIR}/examples/tiny' && ! '$<TARGET_FILE:panisoguard>' adjudicate --classification data/classification.tsv --isoforms-gtf data/caller.gtf --ref-gtf data/reference.gtf --validation-bam '${CMAKE_SOURCE_DIR}/tests/data/tiny/mini.bam' --validation-bam '${CMAKE_SOURCE_DIR}/tests/data/tiny/mini.bam' --out-prefix '${CMAKE_BINARY_DIR}/vbam_dup/dup' 2>'${CMAKE_BINARY_DIR}/vbam_dup/dup.err' && grep -q 'are the same file' '${CMAKE_BINARY_DIR}/vbam_dup/dup.err'")

  # --- Truth-based integration tests (drive the built binary) ----------------
  # Self-contained Python drivers: synthesize a labelled truth set, adjudicate it,
  # and assert the verdicts are correct. controlled_truth is pure text; the
  # synthetic_axes BAM sub-check self-skips when samtools is absent (CI has only
  # htslib), so both stay green in a minimal environment.
  find_package(Python3 COMPONENTS Interpreter QUIET)
  if(Python3_Interpreter_FOUND)
    add_test(NAME integration_controlled_truth
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_SOURCE_DIR}/benchmark/controlled_truth/ci_check.py"
              $<TARGET_FILE:panisoguard>)
    add_test(NAME integration_synthetic_axes
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_SOURCE_DIR}/benchmark/synthetic_axes/ci_check.py"
              $<TARGET_FILE:panisoguard>)
    # GATE-1 pangenome rescue on a committed sample of real HPRC v1.1 chr22 junctions
    # (rescue fires under population provenance; circularity firewall holds otherwise).
    add_test(NAME integration_pangenome_gate1
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_SOURCE_DIR}/benchmark/pangenome/gate1_check.py"
              $<TARGET_FILE:panisoguard>
              "${CMAKE_SOURCE_DIR}/benchmark/pangenome/testdata/sample_junctions.tsv")
    # The shipped config/rules.default.toml must equal the built-in defaults (and the
    # consensus axis must fire) -- guards the silent-disable bug class.
    add_test(NAME integration_config_equivalence
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_SOURCE_DIR}/benchmark/config_equivalence/ci_check.py"
              $<TARGET_FILE:panisoguard>)
    # The worked locus (examples/worked_locus): every verdict recomputed with the Python stdlib
    # and compared with the binary, and the rule replay (rules_replay.py) against
    # attribution.jsonl, so a rule change cannot silently outdate the example or the replay.
    add_test(NAME integration_worked_locus
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_SOURCE_DIR}/examples/worked_locus/check_worked_locus.py"
              $<TARGET_FILE:panisoguard>)
    add_test(NAME integration_rules_replay
      COMMAND ${Python3_EXECUTABLE}
              "${CMAKE_SOURCE_DIR}/examples/worked_locus/rules_replay.py"
              $<TARGET_FILE:panisoguard>)
    # --write-kept leaves out the reference-bias isoforms whose novel intron is no splice in the sample
    add_test(NAME integration_write_kept_reference_bias
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_SOURCE_DIR}/tests/write_kept_reference_bias.py" "$<TARGET_FILE:panisoguard>"
              "${CMAKE_BINARY_DIR}/write_kept_reference_bias")
    # `panisoguard realign` on a toy genome with a stand-in for minimap2 (skips itself without samtools)
    add_test(NAME integration_realign
      COMMAND ${Python3_EXECUTABLE} "${CMAKE_SOURCE_DIR}/tests/realign_toy.py" "$<TARGET_FILE:panisoguard>" "${CMAKE_BINARY_DIR}/realign_toy")
    # the panel table lists the people of the last command only (nothing is downloaded)
    add_test(NAME integration_fetch_panel
      COMMAND bash "${CMAKE_SOURCE_DIR}/tests/fetch_panel.sh" "${CMAKE_BINARY_DIR}/fetch_panel")
    # `panisoguard decoys` end to end: two transcripts of one gene that share an intron give
    # one decoy; both output files are written and the JSON counts it.
    # --no-sqanti3 on the tiny example: the computed structural categories equal SQANTI3's for every
    # isoform the example classifies, and the run writes its outputs.
    add_test(NAME integration_no_sqanti3
      COMMAND bash -c "mkdir -p '${CMAKE_BINARY_DIR}/nosq' && cd '${CMAKE_SOURCE_DIR}/examples/tiny' && '$<TARGET_FILE:panisoguard>' adjudicate --no-sqanti3 --isoforms-gtf data/caller.gtf --ref-gtf data/reference.gtf --sj-tab data/short_read.SJ.tab --out-prefix '${CMAKE_BINARY_DIR}/nosq/sample' >/dev/null 2>&1 && '${Python3_EXECUTABLE}' -c \"import csv,sys; sq={r['isoform']: r['structural_category'] for r in csv.DictReader(open('data/classification.tsv'), delimiter='\\t')}; got={r['isoform_id']: r['structural_category'] for r in csv.DictReader(open('${CMAKE_BINARY_DIR}/nosq/sample.adjudicated.tsv'), delimiter='\\t')}; bad=[(k, sq[k], got.get(k)) for k in sq if got.get(k) != sq[k]]; print(bad); sys.exit(1 if bad or not got else 0)\"")
    # the VCF haplotype route on one junction whose canonical motif needs two variants: every pair of
    # diploid genotypes in one phase set, in two sets and unphased (243 inputs + the swapped writings);
    # REFERENCE_BIAS exactly when a canonical haplotype is guaranteed, and the same call for either
    # writing of the alleles. Needs bgzip and tabix (htslib).
    find_program(PANISOGUARD_BGZIP bgzip)
    find_program(PANISOGUARD_TABIX tabix)
    if(PANISOGUARD_BGZIP AND PANISOGUARD_TABIX)
      add_test(NAME integration_vcf_phase_matrix
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_SOURCE_DIR}/tests/vcf_phase_matrix.py" "$<TARGET_FILE:panisoguard>"
                --bgzip "${PANISOGUARD_BGZIP}" --tabix "${PANISOGUARD_TABIX}" --work "${CMAKE_BINARY_DIR}/phase_matrix")
      # Random VCFs (substitutions, indels, symbolic alleles, every way of writing a genotype) on a
      # locus of one or two junctions: the call must not depend on how the same haplotypes are
      # written, the motifs must equal those read off the haplotype sequences, and REFERENCE_BIAS
      # must be given only when every reading of the file has a haplotype that explains the junctions.
      add_test(NAME integration_vcf_random_invariance
        COMMAND ${Python3_EXECUTABLE} "${CMAKE_SOURCE_DIR}/tests/vcf_random_invariance.py" "$<TARGET_FILE:panisoguard>"
                --bgzip "${PANISOGUARD_BGZIP}" --tabix "${PANISOGUARD_TABIX}" --work "${CMAKE_BINARY_DIR}/random_invariance" --n 400)
    else()
      message(STATUS "PanIsoGuard: bgzip/tabix not found; the VCF phase-matrix and random-invariance tests are not added")
    endif()
    add_test(NAME integration_decoys
      COMMAND bash -c "mkdir -p '${CMAKE_BINARY_DIR}/decoys' && '$<TARGET_FILE:panisoguard>' decoys --ref-gtf '${CMAKE_SOURCE_DIR}/tests/data/tiny/decoys.gtf' --bam '${CMAKE_SOURCE_DIR}/tests/data/tiny/mini.bam' --out '${CMAKE_BINARY_DIR}/decoys/toy' >/dev/null 2>&1 && test \"$(wc -l < '${CMAKE_BINARY_DIR}/decoys/toy.decoys.tsv')\" -ge 2 && '${Python3_EXECUTABLE}' -c \"import json,sys; d=json.load(open('${CMAKE_BINARY_DIR}/decoys/toy.decoys.json')); sys.exit(0 if d['decoys']['n'] >= 1 and d['parents']['n'] == 2 else 1)\" && { cat '${CMAKE_SOURCE_DIR}/tests/data/tiny/decoys.gtf'; sed -e 's/^chr1/chrAbsent/' -e 's/G1/G2/' -e 's/transcript_id \\\"/transcript_id \\\"z/' '${CMAKE_SOURCE_DIR}/tests/data/tiny/decoys.gtf'; } > '${CMAKE_BINARY_DIR}/decoys/two_contigs.gtf' && '$<TARGET_FILE:panisoguard>' decoys --ref-gtf '${CMAKE_BINARY_DIR}/decoys/two_contigs.gtf' --bam '${CMAKE_SOURCE_DIR}/tests/data/tiny/mini.bam' --out '${CMAKE_BINARY_DIR}/decoys/two' >/dev/null 2>&1 && '${Python3_EXECUTABLE}' -c \"import json,sys; a=json.load(open('${CMAKE_BINARY_DIR}/decoys/toy.decoys.json')); b=json.load(open('${CMAKE_BINARY_DIR}/decoys/two.decoys.json')); sys.exit(0 if b['decoys'] == a['decoys'] and b['parents'] == a['parents'] and b['decoys_not_evaluable'] == a['decoys_built'] and a['decoys_not_evaluable'] == 0 and b['decoys_built'] == 2 * a['decoys_built'] and open('${CMAKE_BINARY_DIR}/decoys/toy.decoys.tsv').read() == open('${CMAKE_BINARY_DIR}/decoys/two.decoys.tsv').read() else 1)\"")
  else()
    message(STATUS "PanIsoGuard: Python3 not found -- skipping truth-based integration tests")
  endif()
endif()
