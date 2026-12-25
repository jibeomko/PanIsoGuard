#!/usr/bin/env python3
"""Annotated introns that are deletion alleles: which ones, and what each person's long reads do there.

An intron [s, e) and a deletion spell the same RNA when the haplotype sequence equals GRCh38 with [s, e) cut
out, whatever the coordinates. Up to 2 mismatches are kept and written down.

  deletions  net deletions >= 15 bp of a graph VCF with phased genotypes, one row per allele
  match      introns >= 21 bp of one annotation that spell the same RNA as one of them; the same introns moved
             by 1-20 kb, five times, give the number expected by chance (stdout)
  merge      the tables of several annotations as one list (annotation_introns.tsv). Introns that remove the same
             sequence (neighbouring copies of a repeat) are one event and share the column `event`
  count      one person: how many haplotypes of the assembly have the deletion, and the long reads that cross the
             place with that gap, without a gap, or with another one
  selftest

A haplotype has the deletion when its VCF has one of the same length (+-2 bp) within 60 bp, or one that gives the same
sequence; the reads' gaps are judged with the same tolerance. A haplotype without a single call within 100 kb is
not covered by the assembly: NA. Coordinates are 0-based half-open.
"""
import argparse, collections, csv, gzip, random, re, sys

MIN_INTRON, MAX_ALT, NEAR_BP, NEAR_LEN, COVERED = 21, 3000, 60, 2, 100_000
COMP = str.maketrans("ACGT", "TGCA")


def spliced(fetch, c, s, e, lo, hi, alt=""):
    """GRCh38 [lo, hi) with [s, e) replaced by alt."""
    ref = fetch(c, lo, hi).upper()
    return ref[:s - lo] + alt.upper() + ref[e - lo:]


def differ(fetch, c, a, b):
    """Mismatches between two edits (start, end, alt) of the same net length."""
    lo, hi = max(0, min(a[0], b[0]) - 5), max(a[1], b[1]) + 5
    return sum(x != y for x, y in zip(spliced(fetch, c, a[0], a[1], lo, hi, a[2]), spliced(fetch, c, b[0], b[1], lo, hi, b[2])))


def trim(pos, ref, alt):
    """Start, reference allele and alternative allele without the bases they share at either end (right end first)."""
    k = 0
    while k < min(len(alt), len(ref)) and alt[-1 - k] == ref[-1 - k]: k += 1
    if k: alt, ref = alt[:-k], ref[:-k]
    k = 0
    while k < min(len(alt), len(ref)) and alt[k] == ref[k]: k += 1
    return pos + k, ref[k:], alt[k:]


def deletions(a):
    n = kept = long_alt = 0
    with open(a.vcf, buffering=1 << 24) as f, gzip.open(a.out, "wt", compresslevel=3) as o:
        for l in f:
            if l[0] == "#":
                if l.startswith("#CHROM"): names = l.rstrip("\n").split("\t")[9:]
                continue
            n += 1
            c, pos, _, ref, alts, rest = l.split("\t", 5)
            if len(ref) < 16: continue
            alts = alts.split(",")
            if len(ref) - min(map(len, alts)) < 15: continue
            _, _, info, _, gts = rest.rstrip("\n").split("\t", 4)
            d = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            ac = d.get("AC", "").split(","); gts = [x.split("|") for x in gts.split("\t")]
            for i, alt in enumerate(alts):
                if len(ref) - len(alt) < 15: continue
                p, r, x = trim(int(pos) - 1, ref, alt)
                if len(x) > MAX_ALT: long_alt += 1; continue
                hap = [f"{s}.{h + 1}" for s, g in zip(names, gts) for h, y in enumerate(g) if y == str(i + 1)]
                print(c.split("#")[-1], p, len(r), len(r) - len(x), ac[i] if i < len(ac) else ".", d.get("AN", "."), x or ".", ",".join(hap) or ".", sep="\t", file=o)
                kept += 1
    print("records", n, "alleles", kept, f"skipped, alternative allele over {MAX_ALT} bp", long_alt)


def match(a):
    import pysam
    fa = pysam.FastaFile(a.genome); size = dict(zip(fa.references, fa.lengths))
    get = lambda k, x: (re.search(k + ' "?([^";]+)', x) or [0, "NA"])[1]
    ex, gene = collections.defaultdict(list), {}
    with (gzip.open(a.gtf, "rt") if a.gtf.endswith(".gz") else open(a.gtf)) as f:
        for l in f:
            p = l.split("\t", 8)
            if l[0] == "#" or p[2] != "exon" or p[0] not in size: continue
            t = get("transcript_id", p[8]); ex[t].append((p[0], int(p[3]) - 1, int(p[4]), p[6]))
            gene.setdefault(t, get("gene_name", p[8]))
    introns = collections.defaultdict(set)
    for t, e in ex.items():
        e.sort()
        for x, y in zip(e, e[1:]):
            if y[1] - x[2] >= MIN_INTRON: introns[(x[0], x[2], y[1], x[3])].add(t)
    random.seed(1)
    index = collections.defaultdict(list)          # (chrom, length) -> [(start, set)]: set 0 = the annotation, 1-5 = moved
    for c, s, e in sorted({k[:3] for k in introns}):
        index[c, e - s].append((s, 0))
        for r in range(1, 6): index[c, e - s].append((s + random.choice((-1, 1)) * random.randint(1000, 20000), r))
    best = {}
    with gzip.open(a.deletions, "rt") as f:
        for l in f:
            c, p, n, net, _, _, alt, hap = l.rstrip("\n").split("\t")
            p, n, L, alt = int(p), int(n), int(net), "" if alt == "." else alt
            for s, r in index.get((c, L), ()):
                if s < 5 or s > p + n + 200 or s + L < p - 200 or max(p + n, s + L) + 5 > size[c]: continue
                d = differ(fa.fetch, c, (p, p + n, alt), (s, s + L, ""))
                if d > 2: continue
                haps = set() if hap == "." else set(hap.split(","))
                b = best.setdefault((c, s, s + L, r), [d, set()])
                if d < b[0]: best[c, s, s + L, r] = [d, haps]
                elif d == b[0]: b[1] |= haps
    with open(a.out, "w") as o:
        print("chrom", "start0", "end", "strand", "length", "mismatches", "motif", "n_hap", "gene", sep="\t", file=o)
        for (c, s, e, st), ts in sorted(introns.items()):
            if (c, s, e, 0) not in best: continue
            d, h = best[c, s, e, 0]; m = fa.fetch(c, s, s + 2).upper() + "-" + fa.fetch(c, e - 2, e).upper()
            print(c, s, e, st, e - s, d, m.translate(COMP)[::-1] if st == "-" else m, sum(not x.startswith("CHM13") for x in h), gene[min(ts)], sep="\t", file=o)
    same, moved = [x for x in best if x[3] == 0], [x for x in best if x[3]]
    print(f"{a.gtf}: {len({k[:3] for k in introns})} introns, {len(same)} spell a deletion ({sum(best[x][0] == 0 for x in same)} without a mismatch); "
          f"moved introns: {len(moved) / 5} on average")


def merge(a):
    import pysam
    fa = pysam.FastaFile(a.genome); rows = {}
    for x in a.tables:
        name, path = x.split("=", 1)
        for r in csv.DictReader(open(path), delimiter="\t"):
            k = (r["chrom"], int(r["start0"]), int(r["end"]))
            v = rows.setdefault(k, {**r, "catalogs": []})
            if name not in v["catalogs"]: v["catalogs"].append(name)
            if v["gene"] == "NA": v["gene"] = r["gene"]
    first = {}
    for k in sorted(rows):                    # neighbours of one length that leave the same sequence
        c, s, e = k
        twin = next((j for j in sorted(first) if j[0] == c and j[2] - j[1] == e - s and abs(j[1] - s) <= 200 and
                     differ(fa.fetch, c, (j[1], j[2], ""), (s, e, "")) <= 2), None)
        first[k] = first[twin] if twin else k
    print("chrom", "start0", "end", "strand", "length", "mismatches", "motif", "n_hap", "gene", "catalogs", "event", sep="\t")
    for k in sorted(rows):
        r = rows[k]; print(*k, *(r[x] for x in ("strand", "length", "mismatches", "motif", "n_hap", "gene")), ",".join(r["catalogs"]), "{}:{}-{}".format(*first[k]), sep="\t")


def has_deletion(vcf, fetch, c, s, e):
    """1, 0, or None when the haplotype has no call around the place."""
    if c not in vcf.contigs or next(vcf.fetch(c, max(0, s - COVERED), e + COVERED), None) is None: return None
    L = e - s
    for l in vcf.fetch(c, max(0, s - 300), e + 300):
        p, _, ref, alt = l.split("\t", 5)[1:5]
        p, net = int(p) - 1, len(ref) - len(alt)
        if net > 0 and abs(net - L) <= NEAR_LEN and abs(p + len(alt) - s) <= NEAR_BP: return 1
        if net == L and differ(fetch, c, (p, p + len(ref), alt), (s, e, "")) <= 2: return 1
    return 0


def crossing(cigar, q, s, e):
    """What a read that starts at q does at [s, e): the same gap, straight through, or another gap."""
    L = e - s; other = False
    for op, n in cigar:
        if op in (2, 3):
            if abs(n - L) <= NEAR_LEN and abs(q - s) <= NEAR_BP: return "gap"
            other |= n >= min(20, L // 2) and q < e and q + n > s
        if op in (0, 2, 3, 7, 8): q += n
    return "other" if other else "through"


def count(a):
    import pysam
    fa, bam = pysam.FastaFile(a.genome), pysam.AlignmentFile(a.bam)
    vcf = {h: pysam.TabixFile(getattr(a, h)) for h in ("mat", "pat")}
    print("chrom", "start0", "end", "mat", "pat", "gap", "through", "other", sep="\t")
    for r in csv.DictReader(open(a.introns), delimiter="\t"):
        c, s, e = r["chrom"], int(r["start0"]), int(r["end"])
        n = collections.Counter(crossing(x.cigartuples, x.reference_start, s, e) for x in bam.fetch(c, max(0, s - 1), e + 1)
                                if not x.flag & 0x904 and x.reference_start <= s - 10 and x.reference_end >= e + 10)
        h = [has_deletion(vcf[x], fa.fetch, c, s, e) for x in ("mat", "pat")]
        print(c, s, e, *("NA" if x is None else x for x in h), n["gap"], n["through"], n["other"], sep="\t")


def selftest(_):
    g = "TTTTTTTTTT" "ACGTACGGCA" "ACGTACGGCA" "ACGTACGGCA" "GGGGGGGGGG"          # three copies of a 10-base unit
    fetch = lambda c, a, b: g[max(0, a):b]
    assert trim(100, "ACGTT", "AT") == (101, "CGT", "") and trim(100, "CATATG", "CATG") == (101, "AT", "")
    assert differ(fetch, "c", (10, 20, ""), (20, 30, "")) == 0 and differ(fetch, "c", (10, 20, ""), (14, 24, "")) == 0
    assert differ(fetch, "c", (10, 20, ""), (35, 45, "")) > 2 and differ(fetch, "c", (9, 20, "T"), (10, 20, "")) == 0
    assert crossing([(0, 50), (2, 30), (0, 50)], 1000, 1050, 1080) == "gap" == crossing([(0, 90), (3, 31), (0, 50)], 1000, 1050, 1080)
    assert crossing([(0, 200)], 1000, 1050, 1080) == "through" == crossing([(0, 60), (2, 3), (0, 90)], 1000, 1050, 1080)
    assert crossing([(0, 40), (3, 500), (0, 50)], 1000, 1050, 1080) == "other"

    class Vcf:
        contigs = ["c", "d"]
        def __init__(self, *rows): self.rows = rows
        def fetch(self, c, s, e): return iter([f"c\t{p + 1}\t.\t{r}\t{x}\t." for p, r, x in self.rows if c == "c" and p < e and p + len(r) > s])
    big = lambda c, a, b: "A" * (b - a)
    assert has_deletion(Vcf((499, "A" * 31, "A")), big, "c", 540, 570) == 1 == has_deletion(Vcf((499, "A" * 29, "A")), big, "c", 500, 530)
    assert has_deletion(Vcf((2000, "A", "G")), big, "c", 500, 530) == 0 and has_deletion(Vcf(), big, "c", 500, 530) is None
    assert has_deletion(Vcf((499, "A" * 31, "A")), big, "d", 500, 530) is None is has_deletion(Vcf(), big, "x", 500, 530)
    print("selftest: OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(required=True)
    for f, args in ((deletions, ("vcf", "out")), (match, ("deletions", "gtf", "genome", "out")), (merge, ("genome",)), (count, ("introns", "bam", "mat", "pat", "genome")), (selftest, ())):
        p = sp.add_parser(f.__name__); p.set_defaults(f=f)
        for x in args: p.add_argument("--" + x, required=True)
        if f is merge: p.add_argument("tables", nargs="+", help="name=table of `match`")
    a = ap.parse_args(); a.f(a)


if __name__ == "__main__":
    main()
