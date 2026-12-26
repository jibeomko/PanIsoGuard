#!/usr/bin/env python3
"""--write-kept and the reference-bias isoforms: one whose splice motif a variant makes is kept; one with a
novel intron that is no splice in the sample (a deletion equal to it, or reads that fit the haplotype without
a gap) is left out unless --keep-verdicts names reference_bias_deletion. Fixtures of tests/data/tiny.

Usage: write_kept_reference_bias.py <panisoguard> <work dir>
"""
import csv, os, subprocess, sys

PIG, WORK = sys.argv[1:3]
T = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "tiny")
os.makedirs(WORK, exist_ok=True)


def run(name, chrom, introns, extra, keep=None):
    """{isoform: verdict_reason}, the kept isoforms, the number left out in the provenance log."""
    p = f"{WORK}/{name}"
    exon = lambda i, a, b: f'{chrom}\tx\texon\t{a}\t{b}\t.\t+\t.\tgene_id "G1"; transcript_id "{i}";\n'
    with open(p + ".gtf", "w") as g, open(p + ".sq.tsv", "w") as q:
        q.write("isoform\tchrom\tstrand\tstructural_category\tall_canonical\tRTS_stage\tperc_A_downstream_TTS\n")
        for i, (start, end) in introns.items():      # 0-based half-open introns
            g.write(exon(i, start - 9, start) + exon(i, end + 1, end + 10))
            q.write(f"{i}\t{chrom}\t+\tnovel_not_in_catalog\tnon_canonical\tFALSE\t0\n")
    with open(p + ".ref.gtf", "w") as f:             # an annotated intron elsewhere on the locus
        f.write(exon("T1", 1, 5) + exon("T1", 95, 100))
    subprocess.run([PIG, "adjudicate", "--classification", p + ".sq.tsv", "--isoforms-gtf", p + ".gtf", "--ref-gtf", p + ".ref.gtf",
                    "--out-prefix", p, "--write-kept", p + ".kept.gtf", *extra, *(["--keep-verdicts", keep] if keep else [])],
                   check=True, capture_output=True)
    rows = {r["isoform_id"]: r for r in csv.DictReader(open(p + ".adjudicated.tsv"), delimiter="\t")}
    assert all(r["verdict"] == "reference_bias" for r in rows.values()), rows
    kept = {l.split('transcript_id "')[1].split('"')[0] for l in open(p + ".kept.gtf")}
    left = [l.split("\t")[1].strip() for l in open(p + ".provenance.log") if l.startswith("kept_reference_bias_deletion_left_out\t")]
    return {i: r["verdict_reason"] for i, r in rows.items()}, kept, int(left[0])


motif = ["--reference", f"{T}/two_jx_ref.fa", "--haplotype-vcf", f"{T}/two_jx_split.vcf.gz", "--haplotype-provenance", "wgs"]
assert run("motif", "chrT2", {"created": (20, 40)}, motif) == ({"created": "haplotype_variant"}, {"created"}, 0)

both = {"deleted": (108, 168), "unspliced": (100, 160)}
reasons = {"deleted": "haplotype_deletion", "unspliced": "haplotype_unspliced"}
vcf = ["--reference", f"{T}/fit_ref.fa", "--haplotype-vcf", f"{T}/fit.vcf.gz", "--bam", f"{T}/fit.bam", "--haplotype-provenance"]
assert run("deletion", "chrU", both, vcf + ["wgs"]) == (reasons, set(), 2)
assert run("asked", "chrU", both, vcf + ["wgs"], "reference_bias,reference_bias_deletion") == (reasons, set(both), 0)
assert run("only", "chrU", both, vcf + ["wgs"], "known,reference_bias_deletion") == (reasons, set(both), 0)

# the pangenome explains the same junctions and gives the reason; the sample's own deletion still decides, unless its
# source is circular-risk (an RNA-derived deletion may be the splice itself)
with open(f"{WORK}/pan.tsv", "w") as f:
    f.writelines(f"chrU\t{s + 1}\t{e}\t+\t5\tP1#1\n" for s, e in both.values())     # 1-based inclusive
pan = ["--pangenome-junctions", f"{WORK}/pan.tsv", "--pangenome-provenance", "population"]
path = dict.fromkeys(both, "pangenome_path")
assert run("pan_own", "chrU", both, vcf + ["wgs"] + pan) == (path, set(), 2)
assert run("pan_rna", "chrU", both, vcf + ["rna_derived"] + pan) == (path, set(both), 0)
assert run("pan_only", "chrU", both, pan) == (path, set(both), 0)
print("ok: 7 runs")
