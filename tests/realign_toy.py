#!/usr/bin/env python3
"""`panisoguard realign` end to end on a toy genome, with a stand-in for minimap2 that prints prepared alignments.

One chromosome of 60 kb and two haplotypes of it: `fwd` lacks 300 bases and has a GT where the reference has GA,
`rev` is the same contig turned round. Novel junctions, 0-based half-open on the reference:
  created    5000-5600    the reads splice at GA-AG here and at GT-AG on both haplotypes
  absent    15000-15300   the haplotypes lack these bases: no splice there
  real      25000-25800   GT-AG everywhere; 25 reads, of which 20 are taken
  oddmotif  35000-35500   non-canonical everywhere
  shifted   45012-45712   on the haplotypes the reads splice at the annotated intron 45000-45700
  minus     52000-52400   GT-AG on the minus strand everywhere
  worse     55000-55300   no splice on the haplotypes, but the reads align worse there than here
  clipped   40000-40300   no splice on the haplotypes, but the alignment there begins 10 bases before the junction
  listed    57000-57250   as `real`, and a deletion of the same length and place is in the table
Then `adjudicate` on the junction list. Needs samtools; without it the test is skipped.

Usage: realign_toy.py <panisoguard> <work dir>
"""
import csv, os, random, shutil, subprocess, sys

PIG, W = sys.argv[1], os.path.abspath(sys.argv[2])
if not shutil.which("samtools"):
    print("skipped: no samtools")
    sys.exit(0)
shutil.rmtree(W, ignore_errors=True)
os.makedirs(W)
random.seed(1)
COMP = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(COMP)[::-1]
N, DEL = 60000, (15000, 15300)

ref = [random.choice("ACGT") for _ in range(N)]
def put(at, s): ref[at:at + len(s)] = s
#             name       start  end    strand motif on the reference, left and right end (genomic)
LOCI = {"created": (5000, 5600, "+", "GA", "AG"), "absent": (15000, 15300, "+", "GT", "AG"), "real": (25000, 25800, "+", "GT", "AG"),
        "oddmotif": (35000, 35500, "+", "CC", "TT"), "shifted": (45012, 45712, "+", "CC", "TT"), "minus": (52000, 52400, "-", "CT", "AC"),
        "clipped": (40000, 40300, "+", "GT", "AG"), "worse": (55000, 55300, "+", "GT", "AG"), "listed": (57000, 57250, "+", "GT", "AG")}
for s, e, _, left, right in LOCI.values():
    put(s, left); put(e - 2, right)
put(45000, "GT"); put(45698, "AG")
ref = "".join(ref)
fwd = ref[:5000] + "GT" + ref[5002:DEL[0]] + ref[DEL[1]:]
on_fwd = lambda p: p if p <= DEL[0] else p - 300

# reads: (name, reverse, sequence, on the reference (start, cigar, AS), on fwd (start, cigar, AS))
reads = []
for name, (s, e, strand, *_) in LOCI.items():
    for i in range(25 if name == "real" else 5):
        a, b = 200 + i, 350                                  # bases before and after the intron
        h, n = on_fwd(s), e - s
        here, there, score = f"{a}M{n}N{b}M", f"{a}M{n}N{b}M", (300, 300)
        start, exons = h - a, [(h - a, h), (h + n, h + n + b)]
        if name == "created": score = (300, 310)
        if name in ("absent", "worse", "clipped"): there, exons = f"{a + b}M", [(h - a, h + b)]
        if name == "absent": score = (260, 400)
        if name == "worse": score = (300, 299)
        if name == "clipped": there, start = f"{a - 10}S{b + 10}M", h - 10
        if name == "shifted": there, score, exons = f"{a - 12}M700N{b + 12}M", (260, 300), [(h - a, h - 12), (h + 688, h + 700 + b)]
        reads.append((f"{name}_{i}", strand == "-", "".join(fwd[x:y] for x, y in exons), (s - a, here, score[0]), (start, there, score[1])))

def write(name, text):
    with open(f"{W}/{name}", "w") as f:
        f.write(text)
    return f"{W}/{name}"

def sam(name, contig, length, which, turn=False, tags=True):
    rows = [f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{contig}\tLN:{length}\n"]
    for r in reads:
        (start, cigar, score), reverse, seq = r[which], r[1], r[2]
        if turn:                                             # the same alignment on the contig turned round
            ops = []
            for c in cigar:
                if c.isdigit() and ops and not ops[-1][-1].isalpha(): ops[-1] += c
                elif c.isdigit(): ops.append(c)
                else: ops[-1] += c
            start = length - start - sum(int(o[:-1]) for o in ops if o[-1] != "S")
            cigar, reverse, seq = "".join(ops[::-1]), not reverse, rc(seq)
        rows.append(f"{r[0]}\t{16 if reverse else 0}\t{contig}\t{start + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t*" + (f"\tAS:i:{score}\n" if tags else "\n"))
    if which == 3:                                           # a secondary alignment is no second read
        rows.append(rows[1].replace("created_0\t0\t", "created_0\t256\t"))
    return write(name, "".join(rows))

def bam(name, tags=True, command="minimap2 -ax splice:hq -uf ref.fa reads.fq"):
    p = sam(name + ".sam", "chr1", N, 3, tags=tags)
    text = open(p).read().split("\n", 2)                      # @HD, @SQ, the rest
    write(name + ".sam", "\n".join(text[:2] + [f"@PG\tID:m\tPN:minimap2\tCL:{command}"] * bool(command) + text[2:]))
    subprocess.run(["samtools", "sort", "-o", f"{W}/{name}.bam", p], check=True, capture_output=True)
    subprocess.run(["samtools", "index", f"{W}/{name}.bam"], check=True)
    return f"{W}/{name}.bam"

exon = lambda t, strand, a, b: f'chr1\tx\texon\t{a}\t{b}\t.\t{strand}\t.\tgene_id "{t}"; transcript_id "{t}";\n'
iso = write("isoforms.gtf", "".join(exon(t, l[2], l[0] - 99, l[0]) + exon(t, l[2], l[1] + 1, l[1] + 100) for t, l in LOCI.items()))
ann = write("ref.gtf", exon("T1", "+", 44901, 45000) + exon("T1", "+", 45701, 45800))
write("ref.fa", f">chr1\n{ref}\n"); write("fwd.fa", f">hf\n{fwd}\n"); write("rev.fa", f">hr\n{rc(fwd)}\n")
L = len(fwd)
paf = lambda q, strand, cg: f"{q}\t{L}\t0\t{L}\t{strand}\tchr1\t{N}\t0\t{N}\t{L}\t{N}\t60\ttp:A:P\tcg:Z:{cg}\n"
write("fwd.paf", paf("hf", "+", "15000M300D44700M")); write("rev.paf", paf("hr", "-", "15000M300D44700M"))
sam("fwd.fa.sam", "hf", L, 4); sam("rev.fa.sam", "hr", L, 4, turn=True)
write("panel.tsv", "name\tpopulation\tfasta\tpaf\nA_fwd\tEUR\tfwd.fa\tfwd.paf\nB_rev\tAFR\trev.fa\trev.paf\n")
write("del.tsv", "chrom\tpos\tlength\tpeople\thaplotypes\nchr1\t57010\t251\t7\t9\n")
fake = write("minimap2", f"""#!{sys.executable}
import sys
if sys.argv[1:] == ["--version"]: print("toy"); sys.exit()
assert sys.argv[1:4] == ["-ax", "splice:hq", "-uf"], sys.argv
asked = {{l[1:].strip() for l in open(sys.argv[-1]) if l[0] == ">"}}
for l in open(sys.argv[-2] + ".sam"):
    if l[0] == "@" or l.split("\\t")[0] in asked: sys.stdout.write(l)
""")
os.chmod(fake, 0o755)


def realign(out, reads_bam, *more):
    return subprocess.run([PIG, "realign", "--isoforms-gtf", iso, "--ref-gtf", ann, "--bam", reads_bam, "--reference", f"{W}/ref.fa",
                           "--panel", f"{W}/panel.tsv", "--minimap2", fake, "--out", f"{W}/{out}", *more], capture_output=True, text=True)

def rows(path):
    return list(csv.DictReader(open(f"{W}/{path}"), delimiter="\t"))

good = bam("reads")
p = realign("t", good, "--deletions", f"{W}/del.tsv")
assert p.returncode == 0, p.stderr
name_of = {str(l[0] + 1): t for t, l in LOCI.items()}
got = {name_of[r["start"]]: r for r in rows("t.realign.tsv")}
both = "A_fwd,B_rev"
expect = {"created": ("true", "created", both), "absent": ("true", "unspliced", both), "real": ("false", "-", "-"), "oddmotif": ("false", "-", "-"),
          "shifted": ("true", "shifted", both), "minus": ("false", "-", "-"), "worse": ("false", "-", "-"),
          "clipped": ("NA", "-", "-"), "listed": ("true", "deletion", "-")}
assert {t: (r["reference_bias"], r["kind"], r["haplotypes"]) for t, r in got.items()} == expect, got
assert got["created"]["n_reads"] == "5"
assert (got["real"]["n_reads"], got["real"]["n_reads_realigned"], got["listed"]["deletion_people"]) == ("25", "20", "7")
assert not os.path.exists(f"{W}/t.reads.fa")
count = {(name_of[r["start"]], r["haplotype"]): r for r in rows("t.realign_haplotypes.tsv")}
for h in ("A_fwd", "B_rev"):                                  # the turned contig gives the same counts
    for t, col in (("created", "n_same_canonical"), ("absent", "n_unspliced"), ("oddmotif", "n_same_noncanonical"), ("shifted", "n_annotated_intron"),
                   ("minus", "n_same_canonical"), ("clipped", "n_not_assessable"), ("worse", "n_unspliced")):
        assert count[t, h][col] == "5", (t, h, count[t, h])

# the scores of another command are not comparable: said, not refused
assert "warning" not in p.stderr.replace("no deletion table", ""), p.stderr
assert "were aligned with: minimap2 -ax splice ref.fa" in realign("w", bam("other", command="minimap2 -ax splice ref.fa")).stderr
assert "names no minimap2 command" in realign("w", bam("nocommand", command="")).stderr

# without the table the listed junction is a splice like any other
assert realign("u", good).returncode == 0
assert {name_of[r["start"]]: r["reference_bias"] for r in rows("u.realign.tsv")}["listed"] == "false"

# the list goes into adjudicate; only the isoform whose junction is a splice on the haplotypes is kept
write("sq.tsv", "isoform\tchrom\tstrand\tstructural_category\tall_canonical\tRTS_stage\tperc_A_downstream_TTS\n" +
      "".join(f"{t}\tchr1\t{l[2]}\tnovel_not_in_catalog\tcanonical\tFALSE\t0\n" for t, l in LOCI.items()))
subprocess.run([PIG, "adjudicate", "--classification", f"{W}/sq.tsv", "--isoforms-gtf", iso, "--ref-gtf", ann, "--out-prefix", f"{W}/a", "--write-kept",
                f"{W}/kept.gtf", "--pangenome-junctions", f"{W}/t.pangenome_junctions.tsv", "--pangenome-provenance", "population"], check=True, capture_output=True)
biased = {r["isoform_id"] for r in rows("a.adjudicated.tsv") if r["verdict"] == "reference_bias"}
assert biased == {t for t, x in expect.items() if x[0] == "true"}, biased
assert {l.split('transcript_id "')[1].split('"')[0] for l in open(f"{W}/kept.gtf")} == {"created"}

# wrong inputs stop with a message
for out, b, more, message in (("e1", bam("untagged", tags=False), [], "no AS tag"), ("e2", good, ["--minimap2", f"{W}/none"], "cannot run"),
                              ("e3", good, ["--panel", f"{W}/del.tsv"], "no column 'name'"), ("e4", good, ["--minimap2", "false"], "failed; see")):
    p = realign(out, b, *more)
    assert p.returncode == 1 and message in p.stderr, (out, p.returncode, p.stderr)
    assert not os.path.exists(f"{W}/{out}.realign.tsv")
print("ok")
