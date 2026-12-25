#!/usr/bin/env python3
"""Reference bias without the person's DNA: do the reads of a novel junction still splice there on other people's haplotypes?

The long reads of a novel GRCh38 junction are aligned again to phased assemblies of other people
(other_haplotypes.sh). A junction is *explained* on a haplotype when both hold:

  - at least --min-reads assessable reads, and more than half of them are `unspliced`, `shifted-known`, or
    `same-canonical` where the GRCh38 motif was non-canonical (the classes of ../refbias_3way/classify_junctions.py);
  - more than half of the picked reads that splice at the junction align there at least as well (AS) as on GRCh38.

It is called reference bias when at least one haplotype explains it. The rule was fixed on HG00146.

  keep      every primary read of one person that splices at a novel junction (run it before clean_final)
  pick      names of at most --cap of them per junction, those with the smallest CRC32 of the name
  call      one person on one haplotype: the classes, with the columns n_picked, n_fit and explained
  score     every person against the standards: per person, by number of haplotypes, and pooled with each junction counted once
  selftest  the rule, the pick and the pooling on toy data

Coordinates are 0-based half-open.
"""
import argparse, collections, csv, glob, itertools, multiprocessing, os, subprocess, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "refbias_3way"))
from classify_junctions import smallest

ASSESSABLE = ("same-canonical", "same-noncanonical", "shifted-known", "shifted-novel", "unspliced")
NOT_PRIMARY = 0x904


def read_tsv(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def key(r):
    return r["chrom"], int(r["start0"]), int(r["end"])


def gaps(aln):
    """(start0, end) of every N operation."""
    p = aln.reference_start
    for op, n in aln.cigartuples:
        if op == 3:
            yield p, p + n
        if op in (0, 2, 3, 7, 8):
            p += n


# ---- keep, pick ---------------------------------------------------------------------------
def spanning(job):
    import pysam
    bam, chrom, junctions = job
    got = []
    with pysam.AlignmentFile(bam) as b:
        for s, e in junctions:
            got.append((chrom, s, e, [x.query_name for x in b.fetch(chrom, s, s + 1)
                                      if not x.flag & NOT_PRIMARY and x.reference_end > e and (s, e) in gaps(x)]))
    return got


def keep(a):
    novel = collections.defaultdict(set)
    for r in read_tsv(a.junctions):                       # SQANTI3 *_junctions.txt, 1-based inclusive
        if r["junction_category"] == "novel":
            novel[r["chrom"]].add((int(r["genomic_start_coord"]) - 1, int(r["genomic_end_coord"])))
    jobs = [(a.bam, c, sorted(v)[i::a.jobs]) for c, v in sorted(novel.items()) for i in range(a.jobs)]
    with multiprocessing.Pool(a.jobs) as pool:
        rows = sorted(x for part in pool.imap_unordered(spanning, jobs) for x in part)
    names = sorted({n for r in rows for n in r[3]})
    with open(a.out + ".names", "w") as f:
        f.writelines(n + "\n" for n in names)
    subprocess.run([a.samtools, "view", f"-@{a.jobs}", "-b", "-F", str(NOT_PRIMARY), "-N", a.out + ".names", "-o", a.out + ".part", a.bam], check=True)
    n = int(subprocess.run([a.samtools, "view", "-c", a.out + ".part"], check=True, capture_output=True, text=True).stdout)
    if not rows or n != len(names):
        sys.exit(f"{n} alignments for {len(names)} reads at {len(rows)} junctions")
    with open(a.out + ".junctions.tsv", "w") as f:
        f.write("chrom\tstart0\tend\treads\n")
        f.writelines(f"{c}\t{s}\t{e}\t{len(h)}\n" for c, s, e, h in rows)
    os.remove(a.out + ".names")
    os.rename(a.out + ".part", a.out + ".bam")
    print(f"{len(rows)} junctions, {n} reads")


def reads_at(bam, junctions):
    """junction -> names of the primary reads that splice exactly there."""
    import pysam
    got = {k: [] for k in junctions}
    with pysam.AlignmentFile(bam) as b:
        for x in b.fetch(until_eof=True):
            for s, e in gaps(x):
                if (x.reference_name, s, e) in got:
                    got[x.reference_name, s, e].append(x.query_name)
    return got


def pick(a):
    got = reads_at(a.bam, [key(r) for r in read_tsv(a.junctions)])
    print("\n".join(sorted({n for v in got.values() for n in smallest(v, a.cap)})))


# ---- call ---------------------------------------------------------------------------------
def alignment_scores(bam):
    import pysam
    with pysam.AlignmentFile(bam, check_sq=False) as b:
        return {x.query_name: x.get_tag("AS") for x in b.fetch(until_eof=True) if not x.flag & NOT_PRIMARY}


def assessable(r):
    return sum(int(r["n_" + c]) for c in ASSESSABLE)


def class_condition(r, min_reads):
    n = assessable(r)
    good = int(r["n_unspliced"]) + int(r["n_shifted-known"]) + (int(r["n_same-canonical"]) if r["canonical_A"] != "True" else 0)
    return n >= min_reads and 2 * good > n


def call(a):
    rows = read_tsv(a.classes)
    here, there, at = alignment_scores(a.bam_grch38), alignment_scores(a.bam_haplotype), reads_at(a.bam_grch38, map(key, rows))
    with open(a.out + ".part", "w") as f:
        w = csv.DictWriter(f, list(rows[0]) + ["n_picked", "n_fit", "explained"], delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            names = smallest(at[key(r)], a.cap)       # the picked reads hold others that were picked for a neighbouring junction
            fit = sum(n in there and there[n] >= here[n] for n in names)
            w.writerow({**r, "n_picked": len(names), "n_fit": fit, "explained": int(class_condition(r, a.min_reads) and 2 * fit > len(names))})
    os.rename(a.out + ".part", a.out)


# ---- score -------------------------------------------------------------------------------
def pooled(people):
    """people: [(called, truth, not assessable)]. Every junction has weight 1, shared equally by the people who have it.
    {recall, precision: (value, low, high)}, 95 % interval by the jackknife over people. (Drawing people again with
    replacement is off here: a draw holds fewer different people, so fewer junctions are shared.)"""
    import numpy as np
    m = len(people)
    times = np.vstack([np.ones(m), np.ones((m, m)) - np.eye(m)])                 # everybody, then without each person
    got = {}
    for part, sets in (("recall", [(t, c) for c, t, _ in people]), ("precision", [(c - na, t) for c, t, na in people])):
        col = {k: i for i, k in enumerate(set().union(*(base for base, _ in sets)))}
        n, hit = np.zeros((2, len(people), len(col)))
        for i, (base, good) in enumerate(sets):
            n[i, [col[k] for k in base]] = 1
            hit[i, [col[k] for k in base & good]] = 1
        n, hit = times @ n, times @ hit                                          # runs x junctions
        v = np.divide(hit, n, out=np.zeros_like(n), where=n > 0).sum(1) / np.maximum(1, (n > 0).sum(1))
        half = 1.96 * float(np.sqrt((m - 1) / m * ((v[1:] - v[1:].mean()) ** 2).sum())) if m > 1 else float("nan")
        got[part] = float(v[0]), float(v[0]) - half, float(v[0]) + half
    return got


def union(sets):
    return set().union(*sets)


def score(a):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from analyze_cohort import load_b2_truth, summarize_junctions
    table, sets, curve = [], collections.defaultdict(list), []
    for d in sorted(glob.glob(os.path.join(a.dir, "*", ""))):
        sid = os.path.basename(d[:-1])
        explained, tested = {}, {}
        for p in glob.glob(d + "*.tsv"):                  # <haplotype>.tsv, haplotype = <person>.<mat|pat>
            rows = read_tsv(p); h = os.path.basename(p)[:-4]
            explained[h] = {key(r) for r in rows if r["explained"] == "1"}
            tested[h] = {key(r) for r in rows if assessable(r) >= a.min_reads}
            every = {key(r) for r in rows}
        own = [h for h in explained if h.split(".")[0] == sid]
        others = [h for h in explained if h not in own]
        if not others:
            continue
        groups = [[h for h in others if h.split(".")[0] in trio] for trio in itertools.combinations(sorted({h.split(".")[0] for h in others}), 3)]
        calls = {"others": union(explained[h] for h in others),
                 "others_2_haplotypes": {k for k in every if sum(k in explained[h] for h in others) >= 2}}
        if len(groups) > 1:
            calls.update({"others_without_" + ({h.split(".")[0] for h in others} - {h.split(".")[0] for h in g}).pop(): union(explained[h] for h in g) for g in groups})
        w = os.path.join(a.bench, "pig_" + sid.lower(), "refbias_3way")
        for name, p in (("1000_genomes", "armC_1kgp/phased.junctions.tsv"), ("own_assembly_vcf", "armC_vcf/wgs.junctions.tsv")):
            calls[name] = {k[:3] for k in summarize_junctions(os.path.join(w, p))["explained_map"]}
        calls["others_and_1000_genomes"] = calls["others"] | calls["1000_genomes"]
        standards, b2 = {}, os.path.join(w, "armB2", "junction_classes.tsv")
        if len(own) == 2:
            standards["own_haplotypes"] = union(explained[h] for h in own), every - union(tested[h] for h in own)
        if os.path.exists(b2):
            standards["b2"] = load_b2_truth(b2)[2], {key(r) for r in read_tsv(b2) if r["label"] in ("unassessable", "no-reads")}
            if len(own) == 2:
                calls["own_haplotypes"] = standards["own_haplotypes"][0]
        for std, (truth, na) in standards.items():
            for m, c in calls.items():
                if m == std:
                    continue
                right, wrong = len(c & truth), len(c - truth - na)
                table.append(dict(sample_id=sid, standard=std, method=m, truth=len(truth), found=right, wrong=wrong, not_truth=len(every - truth - na),
                                  not_assessable=len(c & na - truth), recall=round(right / len(truth), 4), precision=round(right / max(1, right + wrong), 4)))
                sets[std, m].append((c, truth, na - truth))
            for n in range(1, len(others) + 1):           # mean over every choice of n haplotypes
                u = [union(explained[h] for h in hs) for hs in itertools.combinations(others, n)]
                curve.append((sid, std, n, len(truth), sum(len(c & truth) for c in u) / len(u), sum(len(c - truth - na) for c in u) / len(u)))
    with open(a.out + ".per_person.tsv", "w") as f:
        w = csv.DictWriter(f, list(table[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(table)
    with open(a.out + ".haplotypes.tsv", "w") as f:
        f.write("sample_id\tstandard\thaplotypes\ttruth\tfound\twrong\n")
        f.writelines(f"{s}\t{std}\t{n}\t{t}\t{x:.2f}\t{y:.2f}\n" for s, std, n, t, x, y in curve)
    with open(a.out + ".pooled.tsv", "w") as f:
        f.write("standard\tmethod\tpeople\trecall\trecall_low\trecall_high\tprecision\tprecision_low\tprecision_high\n")
        for (std, m), people in sorted(sets.items()):
            v = pooled(people)
            f.write("\t".join([std, m, str(len(people))] + [f"{x:.4f}" for part in ("recall", "precision") for x in v[part]]) + "\n")


def selftest(_):
    r = dict.fromkeys(["n_" + c for c in ASSESSABLE], 0)
    r.update(canonical_A="True", n_unspliced=2)
    assert class_condition(r, 2) and not class_condition(r, 3)
    r["n_same-canonical"] = 2
    assert not class_condition(r, 2)                       # half is not more than half
    r["canonical_A"] = "False"
    assert class_condition(r, 2)                           # a splice site the haplotype repairs
    names = [f"r{i}" for i in range(50)]
    assert smallest(names, 20) == smallest(names[::-1], 20) and len(set(smallest(names, 20))) == 20
    # j1 in two people, found in one: half a junction; j2 found; x called and wrong; y called, not assessable
    v = pooled([({"j1", "j2", "y"}, {"j1", "j2"}, {"y"}), ({"x"}, {"j1"}, set())])
    assert v["recall"][0] == 0.75 and abs(v["precision"][0] - 2 / 3) < 1e-9, v

    class Aln:
        reference_start, cigartuples = 100, [(4, 5), (0, 10), (1, 3), (2, 2), (3, 50), (0, 10), (3, 7), (0, 1)]
    assert list(gaps(Aln)) == [(112, 162), (172, 179)]
    print("ok")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("keep"); p.set_defaults(f=keep)
    p.add_argument("--bam", required=True); p.add_argument("--junctions", required=True, help="SQANTI3 *_junctions.txt of the GRCh38 run")
    p.add_argument("--out", required=True, help="prefix of .bam and .junctions.tsv"); p.add_argument("--samtools", default="samtools"); p.add_argument("--jobs", type=int, default=4)
    p = sp.add_parser("pick"); p.set_defaults(f=pick)
    p.add_argument("--bam", required=True, help="keep's .bam"); p.add_argument("--junctions", required=True, help="keep's .junctions.tsv"); p.add_argument("--cap", type=int, default=20)
    p = sp.add_parser("call"); p.set_defaults(f=call)
    p.add_argument("--classes", required=True, help="output of classify_junctions.py"); p.add_argument("--bam-grch38", required=True, help="the picked reads on GRCh38")
    p.add_argument("--bam-haplotype", required=True); p.add_argument("--out", required=True); p.add_argument("--min-reads", type=int, default=2)
    p.add_argument("--cap", type=int, default=20, help="reads per junction, as in pick and in classify_junctions.py --max-reads")
    p = sp.add_parser("score"); p.set_defaults(f=score)
    p.add_argument("--dir", required=True, help="<person>/<haplotype>.tsv files of call"); p.add_argument("--bench", default=os.environ.get("BENCH"), help="folder of the pig_<person> runs")
    p.add_argument("--out", required=True, help="prefix of .per_person.tsv, .pooled.tsv and .haplotypes.tsv"); p.add_argument("--min-reads", type=int, default=2)
    sp.add_parser("selftest").set_defaults(f=selftest)
    a = ap.parse_args(); a.f(a)


if __name__ == "__main__":
    main()
