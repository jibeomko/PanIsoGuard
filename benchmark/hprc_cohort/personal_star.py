#!/usr/bin/env python3
"""Same Illumina reads, GRCh38 or the person's own haplotypes: is a junction's short-read support lost to the reference?

`run_sample.sh realign` aligns one sample's MAGE reads three times with one STAR and one set of options:
to GRCh38, and to each haplotype (GRCh38 with every call of that haplotype's assembly VCF applied by
`bcftools consensus`, GENCODE carried over through the chain file). Only the genome sequence differs.

  lift-gtf  exon lines of a GRCh38 GTF in haplotype coordinates (stdout)
  count     read STAR's BAM from stdin: unique fragments per junction whatever its motif (STAR's own
            SJ.out.tab asks more of a non-canonical junction), and the alignments near the target junctions
  score     support of every junction of the long-read run on the three genomes, by group
  selftest  the coordinate code on toy genomes

What is expected if the reference is the cause: `created` junctions gain support on the haplotype that has
the splice site and not on the other; `deleted` and `unspliced` ones lose the GRCh38 support they had, because
the reads cross the place without a gap. Controls, which should not move: novel junctions no variant explains,
canonical and non-canonical, and annotated ones. The two haplotypes see the same reads, so their counts are
never added. "Own genome" is one haplotype named before looking at the reads, so that GRCh38 and the person's
genome get one chance each: for `created` the haplotype that has the splice site (the first one when both do), for
the controls the first one. For `deleted` and `unspliced` it is the haplotype that lacks the intron (the better
supported when both do, which works against the expected loss): the other one still reads like GRCh38 and shows
the same false gap. The larger of the two haplotypes is reported next to it (`sj_either`, `raw_either`).

Support is judged twice: `sj`, at least --min-reads unique reads in SJ.out.tab at the exact place (what
PanIsoGuard reads), and `raw`, the same number of fragments with no motif filter, adding up the placements that
spell the same spliced sequence. A gain in `raw` is not an effect of STAR's junction filter. For each `created`
junction with enough reads on the own genome, `grch38_step` says where GRCh38 loses it: see grch38_step().

Coordinates are 0-based half-open unless a file format says otherwise.
"""
import argparse, bisect, collections, csv, json, math, os, sys

CANON = {"GT-AG", "GC-AG", "AT-AC"}
COMP = str.maketrans("ACGTN", "TGCAN")
MIN_INTRON = 21                       # STAR --alignIntronMin
NEAR = 100                            # a junction end this close to the target's is "another junction there"
BINS = 12                             # 4 kb bins around the target ends
IDENTITY = ("chr19", 8_000_000)       # its first bases: every GRCh38 alignment there is kept for identity.py
RUNS = ("ref", "mat", "pat")


class Chain:
    """Aligned blocks of a `bcftools consensus -c` chain, GRCh38 -> haplotype. A chromosome that is not in it is unchanged."""

    def __init__(self, path=None):
        self.b = {}
        if path is None:
            return
        cur = None
        for line in open(path):
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                r, h = int(f[5]), int(f[10])
                cur = self.b.setdefault(f[2], ([], [], []))
            else:
                n = int(f[0])
                cur[0].append(r); cur[1].append(h); cur[2].append(n)
                if len(f) == 3:
                    r += n + int(f[1]); h += n + int(f[2])

    def pos(self, chrom, p):
        """Haplotype position of base p, None when the haplotype lacks it."""
        if chrom not in self.b:
            return p
        r, h, n = self.b[chrom]
        i = bisect.bisect_right(r, p) - 1
        return h[i] + p - r[i] if i >= 0 and p < r[i] + n[i] else None

    def span(self, chrom, s, e):
        """[s, e) reduced to the bases the haplotype has; None when it has none of them."""
        if chrom not in self.b:
            return s, e
        r, h, n = self.b[chrom]
        i = max(bisect.bisect_right(r, s) - 1, 0)
        if i < len(r) and r[i] + n[i] <= s:
            i += 1
        j = bisect.bisect_left(r, e) - 1
        if i > j:
            return None
        a, b = max(s, r[i]), min(e, r[j] + n[j])
        return h[i] + a - r[i], h[j] + b - r[j]


def intron_candidates(chain, chrom, s, e):
    """The haplotype introns that are GRCh38's [s, e): each end placed by its intron base or by its exon base,
    which differ only when an insertion or deletion touches the splice site."""
    starts = {chain.pos(chrom, s), None if (p := chain.pos(chrom, s - 1)) is None else p + 1} - {None}
    ends = {None if (p := chain.pos(chrom, e - 1)) is None else p + 1, chain.pos(chrom, e)} - {None}
    return {(a, b) for a in starts for b in ends if b - a >= MIN_INTRON}


def equivalents(fa, chrom, s, e, most=50):
    """Every placement of the gap [s, e) that leaves the same spliced sequence, itself included."""
    out = [(s, e)]
    size = fa.get_reference_length(chrom)
    left, right = fa.fetch(chrom, max(0, s - most), s).upper(), fa.fetch(chrom, max(0, e - most), e).upper()
    k = 0
    while k < min(len(left), len(right)) and left[-1 - k] == right[-1 - k]:
        k += 1; out.append((s - k, e - k))
    left, right = fa.fetch(chrom, s, s + most).upper(), fa.fetch(chrom, e, min(size, e + most)).upper()
    k = 0
    while k < min(len(left), len(right)) and left[k] == right[k]:
        k += 1; out.append((s + k, e + k))
    return out


def motif(fa, chrom, s, e, strand):
    a, b = fa.fetch(chrom, s, s + 2).upper(), fa.fetch(chrom, e - 2, e).upper()
    return f"{b.translate(COMP)[::-1]}-{a.translate(COMP)[::-1]}" if strand == "-" else f"{a}-{b}"


def introns(cigar, pos):
    """[(start, end, aligned bases before, aligned bases after)] of the N operations."""
    out, run, r = [], 0, pos
    for op, n in cigar:
        if op in (0, 7, 8):
            run += n; r += n
        elif op == 2:
            r += n
        elif op == 3:
            if out: out[-1][3] = run
            out.append([r, r + n, run, 0]); r += n; run = 0
    if out: out[-1][3] = run
    return out


def lift_gtf(a):
    chain = Chain(a.chain); out = sys.stdout
    attr = lambda s, k: s.split(k + ' "', 1)[1].split('"', 1)[0]
    cur = None; ex = []

    def flush():
        ex.sort(); merged = []
        for s, e in ex:                       # exons with no base left between them are one exon
            if merged and s <= merged[-1][1]: merged[-1][1] = max(e, merged[-1][1])
            else: merged.append([s, e])
        for s, e in merged:
            out.write(f'{cur[0]}\tlift\texon\t{s + 1}\t{e}\t.\t{cur[1]}\t.\tgene_id "{cur[3]}"; transcript_id "{cur[2]}";\n')

    for line in open(a.gtf):
        f = line.split("\t", 8)
        if len(f) < 9 or f[2] != "exon": continue
        k = (f[0], f[6], attr(f[8], "transcript_id"), attr(f[8], "gene_id"))
        if k != cur:
            if cur: flush()
            cur, ex = k, []
        iv = chain.span(f[0], int(f[3]) - 1, int(f[4]))
        if iv: ex.append(iv)
    if cur: flush()


def read_targets(path):
    """The rows of the long-read run's junction table, with their group."""
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            v = r["variant"]
            if r["known"] == "true": g = "known"
            elif v in ("created", "deleted", "unspliced"): g = "contradicted" if r["read_phase"] == "contradicted" else v
            elif v == "disrupted": g = v
            elif v == "none": g = "novel_canonical" if r["ref_motif"] in CANON else "novel_noncanonical"
            else: continue
            rows.append({"chrom": r["chrom"], "start": int(r["start"]) - 1, "end": int(r["end"]), "strand": r["strand"], "group": g,
                         "ref_motif": r["ref_motif"], "on": r["canonical_on_haplotypes"], "hap_motifs": r["hap_motifs"],
                         "lr": int(r["bam_n_spanning"]) if r["bam_n_spanning"].isdigit() else 0})
    return rows


EXPLAINED = ("created", "deleted", "unspliced")


def count(a):
    import pysam
    chain = Chain(a.chain)
    inp = pysam.AlignmentFile("-", "rb", check_sq=False)
    bins = set()
    for t in read_targets(a.targets):
        if t["group"] not in EXPLAINED: continue
        tid = inp.get_tid(t["chrom"])
        for p in (t["start"], t["end"]):
            iv = chain.span(t["chrom"], max(0, p - 2000), p + 2000)
            if iv and tid >= 0: bins.update((tid, b) for b in range(iv[0] >> BINS, (iv[1] >> BINS) + 1))
    if not a.chain: bins.update((inp.get_tid(IDENTITY[0]), b) for b in range((IDENTITY[1] >> BINS) + 1))
    near = pysam.AlignmentFile(a.near, "wb", template=inp)
    n = collections.Counter(); over = {}; tot = collections.Counter()
    name, seen = None, {}

    def flush():
        for k, o in seen.items():
            n[k] += 1
            if o > over.get(k, 0): over[k] = o

    for r in inp:
        if r.is_unmapped: continue
        tid, s, e = r.reference_id, r.reference_start, r.reference_end
        if (tid, s >> BINS) in bins or (tid, e >> BINS) in bins: near.write(r)
        if r.is_secondary or r.get_tag("NH") != 1:
            if not r.is_secondary: tot["multi"] += 1
            continue
        tot["unique"] += 1
        if r.query_name != name:              # mates are next to each other: a fragment counts once per junction
            flush(); name, seen = r.query_name, {}
        for x, y, left, right in introns(r.cigartuples, s):
            k = (tid, x, y); seen[k] = max(seen.get(k, 0), min(left, right))
    flush(); near.close()
    with open(a.out, "w") as f:
        for (tid, s, e), c in n.items(): f.write(f"{inp.get_reference_name(tid)}\t{s}\t{e}\t{c}\t{over[(tid, s, e)]}\n")
    json.dump({"primary_unique_alignments": tot["unique"], "primary_multi_alignments": tot["multi"], "junctions": len(n)}, open(a.out + ".json", "w"))


def load_sj(path):                        # unique reads, multi-mapped reads, overhang, motif code
    return {(f[0], int(f[1]) - 1, int(f[2])): (int(f[6]), int(f[7]), int(f[8]), int(f[4])) for f in (l.rstrip("\n").split("\t") for l in open(path))}


def load_raw(path):
    return {(f[0], int(f[1]), int(f[2])): int(f[3]) for f in (l.split("\t") for l in open(path))}


def sign_test(up, down):
    """Two-sided exact test of up against down (discordant pairs)."""
    n, k = up + down, min(up, down)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n) if n else 1.0


def fate(near_bam, wanted):
    """What fragments do at a place: {place id: Counter}. wanted: {place id: (chrom, introns, donor, acceptor, names)}."""
    import pysam
    by_name = collections.defaultdict(list)
    for i, w in wanted.items():
        for q in w[4]: by_name[q].append(i)
    best = {}                                 # (place, fragment) -> rank, class; the most informative mate wins
    RANK = {"same_junction": 0, "other_junction": 1, "soft_clipped": 2, "no_gap": 3, "multi_mapped": 4}
    with pysam.AlignmentFile(near_bam, "rb") as bam:
        for r in bam:
            for i in by_name.get(r.query_name, ()):
                chrom, ivs, d, ac, _ = wanted[i]
                if r.reference_name != chrom: continue
                s, e = r.reference_start, r.reference_end
                ends = [p for p in (d, ac) if p is not None]
                if r.get_tag("NH") != 1: c = "multi_mapped"
                else:
                    jx = introns(r.cigartuples, s)
                    if any((x, y) in ivs for x, y, _, _ in jx): c = "same_junction"
                    elif any(abs(q - p) <= NEAR for x, y, _, _ in jx for p in ends for q in (x, y)): c = "other_junction"
                    elif any(op == 4 and n >= 3 and any(abs(q - p) <= NEAR for p in ends)
                             for (op, n), q in ((r.cigartuples[0], s), (r.cigartuples[-1], e))): c = "soft_clipped"
                    elif any(s < p < e for p in ends): c = "no_gap"
                    else: continue
                k = (i, r.query_name)
                if k not in best or RANK[c] < RANK[best[k]]: best[k] = c
    out = {i: collections.Counter() for i in wanted}
    for (i, _), c in best.items(): out[i][c] += 1
    for i, w in wanted.items(): out[i]["not_there"] = len(w[4]) - sum(out[i].values())
    return out


def names_at(near_bam, places):
    """Unique fragments that use one of a place's introns: {place id: set of names}. places: {id: (chrom, introns)}."""
    import pysam
    idx = collections.defaultdict(list)
    for i, (c, ivs) in places.items():
        for x, y in ivs: idx[(c, x, y)].append(i)
    out = {i: set() for i in places}
    with pysam.AlignmentFile(near_bam, "rb") as bam:
        for r in bam:
            if r.is_secondary or r.get_tag("NH") != 1 or "N" not in r.cigarstring: continue
            for x, y, _, _ in introns(r.cigartuples, r.reference_start):
                for i in idx.get((r.reference_name, x, y), ()): out[i].add(r.query_name)
    return out


def designated(t):
    """The haplotype(s) whose reads count as the own genome for a junction, chosen from the variants alone."""
    if t["group"] in ("deleted", "unspliced"):
        return [r for r, m in zip(RUNS[1:], t["hap_motifs"].split(",")) if m in ("DEL", "UNSPLICED")] or list(RUNS[1:])
    return [RUNS[int(t["on"][0])]] if t["group"] == "created" else [RUNS[1]]


def grch38_step(here, elsewhere, raw, need):
    """Where GRCh38 loses a junction the own genome supports: STAR lists it with enough reads at its place, lists it at
    another placement of the same sequence, aligns enough fragments but leaves it out of the list, or does not align them."""
    return "listed" if here >= need else "listed_elsewhere" if elsewhere >= need else "not_listed" if raw >= need else "not_aligned"


def score(a):
    import pysam
    d = a.dir; T = read_targets(a.targets); M = a.min_reads
    fa = {"ref": pysam.FastaFile(a.genome), "mat": pysam.FastaFile(f"{d}/mat/genome.fa"), "pat": pysam.FastaFile(f"{d}/pat/genome.fa")}
    chain = {"ref": Chain(), "mat": Chain(f"{d}/mat/genome.chain"), "pat": Chain(f"{d}/pat/genome.chain")}
    sj = {r: load_sj(f"{d}/{r}/SJ.out.tab") for r in RUNS}; raw = {r: load_raw(f"{d}/{r}/raw.tsv") for r in RUNS}
    b2 = {}
    if a.b2 and os.path.exists(a.b2):
        with open(a.b2) as f: b2 = {(r["chrom"], int(r["start0"]), int(r["end"])): r["label"] for r in csv.DictReader(f, delimiter="\t")}

    places = {r: {} for r in RUNS}            # target index -> every placement of its intron on that genome
    motif_ok = collections.Counter()
    for i, t in enumerate(T):
        c = t["chrom"]
        for r in RUNS:
            cand = {(t["start"], t["end"])} if r == "ref" else intron_candidates(chain[r], c, t["start"], t["end"])
            t["sj_" + r] = max((sj[r].get((c, x, y), (0,))[0] for x, y in cand), default=0)
            if t["group"] == "known":         # 100 k rows that only calibrate: exact placement
                t["raw_" + r] = max((raw[r].get((c, x, y), 0) for x, y in cand), default=0); continue
            eq = {p for x, y in cand for p in equivalents(fa[r], c, x, y)}
            t["raw_" + r] = sum(raw[r].get((c, x, y), 0) for x, y in eq)
            if t["group"] in EXPLAINED: places[r][i] = (c, eq)
            if r == "ref": elsewhere = max((sj[r].get((c, x, y), (0,))[0] for x, y in eq - cand), default=0)
            if t["group"] == "created" and r != "ref" and str(RUNS.index(r)) in t["on"].split(","):
                motif_ok["canonical" if any(motif(fa[r], c, x, y, t["strand"]) in CANON for x, y in cand) else "not_canonical"] += 1
        t["own"] = designated(t)
        for k in ("sj_", "raw_"): t[k + "own"], t[k + "any"] = max(t[k + r] for r in t["own"]), max(t[k + r] for r in RUNS[1:])
        if t["group"] == "created": t["grch38_step"] = grch38_step(t["sj_ref"], elsewhere, t["raw_ref"], M) if t["raw_own"] >= M else "too_few_on_own_genome"
        t["b2"] = b2.get((c, t["start"], t["end"]), "NA")

    def table(rows, k, which="own"):
        ref, own = [t[k + "ref"] >= M for t in rows], [t[k + which] >= M for t in rows]
        up, down = sum(o and not r for r, o in zip(ref, own)), sum(r and not o for r, o in zip(ref, own))
        return {"n": len(rows), "supported_grch38": sum(ref), "supported_own_genome": sum(own), "gained": up, "lost": down, "sign_test_p": sign_test(up, down),
                "reads_grch38": sum(t[k + "ref"] for t in rows), "reads_own_genome": sum(t[k + which] for t in rows)}

    of = lambda g: [t for t in T if t["group"] == g]
    groups = {g: {"sj": table(of(g), "sj_"), "raw": table(of(g), "raw_"),
                  "sj_either": table(of(g), "sj_", "any"), "raw_either": table(of(g), "raw_", "any")} for g in EXPLAINED + ("novel_canonical", "novel_noncanonical", "disrupted", "contradicted", "known")}
    created = of("created")
    out = {"sample": a.sample, "min_reads": M, "groups": groups, "created_motif_on_its_haplotype": dict(motif_ok),
           "alignments": {r: json.load(open(f"{d}/{r}/raw.tsv.json")) for r in RUNS}}
    ok = [t for t in created if t["b2"] == "same-canonical"]
    if b2: out["created_confirmed_by_assembly"] = {"sj": table(ok, "sj_"), "raw": table(ok, "raw_")}

    # heterozygous created junctions: the other haplotype of the same person is the control
    het = [t for t in created if t["on"] in ("1", "2")]
    for k in ("sj_", "raw_"):
        w = [(t[k + RUNS[int(t["on"])]] >= M, t[k + RUNS[3 - int(t["on"])]] >= M) for t in het]
        up, down = sum(x and not y for x, y in w), sum(y and not x for x, y in w)
        out.setdefault("created_heterozygous", {})[k[:-1]] = {"n": len(het), "supported_on_its_haplotype": sum(x for x, _ in w),
                                                               "supported_on_the_other": sum(y for _, y in w), "sign_test_p": sign_test(up, down)}

    # what to expect at this depth: canonical novel junctions with as many long reads, on GRCh38
    band = lambda n: "1-2" if n < 3 else "3-9" if n < 10 else "10-29" if n < 30 else "30+"
    rate = {}
    for b in ("1-2", "3-9", "10-29", "30+"):
        c = [t for t in of("novel_canonical") if band(t["lr"]) == b]
        rate[b] = {"controls": len(c), "supported": sum(t["sj_ref"] >= M for t in c)}
    out["support_by_long_reads_of_controls"] = rate
    for g in EXPLAINED:                       # `created`: how many could be; the others: how many a real intron of that depth would have
        exp = [rate[band(t["lr"])]["supported"] / rate[band(t["lr"])]["controls"] for t in of(g) if rate[band(t["lr"])]["controls"]]
        out.setdefault("expected_at_this_depth", {})[g] = {"expected_supported": round(sum(exp), 1), "n": len(exp)}
    out["created_grch38_step"] = dict(collections.Counter(t["grch38_step"] for t in created))

    # where the fragments go: created, from the own genome to GRCh38; deleted and unspliced, from GRCh38 to the own genome
    def follow(kinds, src_of, dst_of):
        tot = {g: collections.Counter() for g in kinds}; per = {}
        pairs = collections.defaultdict(dict)
        for i, t in enumerate(T):
            if t["group"] in kinds: pairs[(src_of(t), dst_of(t))][i] = t
        for (s, q), ts in pairs.items():
            nm = names_at(f"{d}/{s}/near.bam", {i: places[s][i] for i in ts})
            want = {}
            for i, t in ts.items():
                c = t["chrom"]; edge = lambda p: chain[q].span(c, max(0, p - 1), p + 1)
                x, y = edge(t["start"]), edge(t["end"])
                want[i] = (c, places[q][i][1], x and x[0] + (t["start"] > 0), y and y[0] + 1, nm[i])
            for i, c in fate(f"{d}/{q}/near.bam", want).items(): tot[T[i]["group"]] += c; per[i] = c
        for i, c in per.items(): T[i]["fate"] = ",".join(f"{k}:{v}" for k, v in sorted(c.items()) if v) or "-"
        return {g: {k: v for k, v in sorted(c.items()) if v} for g, c in tot.items()}
    better = lambda t: max(t["own"], key=lambda r: t["raw_" + r])
    out["fragments_of_own_genome_junctions_on_grch38"] = follow(("created",), better, lambda t: "ref")
    out["fragments_of_grch38_junctions_on_own_genome"] = follow(("deleted", "unspliced"), lambda t: "ref", better)

    # what PanIsoGuard says of the reference-bias isoforms when the short reads come from GRCh38 or from the own genome
    if all(p and os.path.exists(p) for p in (a.verdicts_genotypes, a.verdicts_grch38, a.verdicts_own)):
        cls = lambda p: {r["isoform_id"]: (r["confidence_class"], r["verdict_reason"]) for r in csv.DictReader(open(p), delimiter="\t")}
        g, x, y = cls(a.verdicts_genotypes), cls(a.verdicts_grch38), cls(a.verdicts_own)
        moves = collections.defaultdict(collections.Counter)
        for i, (c, why) in g.items():
            if c == "REFERENCE_BIAS" and i in x and i in y: moves[why.split(";mapping_sign")[0]][f"{x[i][0]} -> {y[i][0]}"] += 1
        out["reference_bias_isoforms_short_reads_only"] = {k: dict(v) for k, v in sorted(moves.items())}

    cols = ["chrom", "start", "end", "strand", "group", "ref_motif", "hap_motifs", "on", "lr", "b2"] + [k + r for k in ("sj_", "raw_") for r in RUNS] + ["grch38_step", "fate"]
    with open(f"{d}/junction_support.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore", restval="-"); w.writeheader()
        w.writerows(t for t in T if t["group"] != "known")
    json.dump(out, open(f"{d}/metrics.json.tmp", "w"), indent=1); os.replace(f"{d}/metrics.json.tmp", f"{d}/metrics.json")
    print(json.dumps(out, indent=1))


def own_sj(a):
    """GRCh38's SJ.out.tab with the rows of the long-read run's junctions taken from the own genome: support and motif
    there (the better supported haplotype, as the tool asks whether the person has the junction), in GRCh38
    coordinates. The other rows stay: they tell the tool where there is short-read coverage at all."""
    chain = {r: Chain(f"{a.dir}/{r}/genome.chain") for r in ("mat", "pat")}
    sj = {r: load_sj(f"{a.dir}/{r}/SJ.out.tab") for r in ("mat", "pat")}
    done = set()
    for t in read_targets(a.targets):
        k = (t["chrom"], t["start"], t["end"])
        if k in done: continue
        done.add(k)
        uniq, multi, over, code = max((sj[r].get((k[0], x, y), (0, 0, 0, 0)) for r in chain for x, y in intron_candidates(chain[r], *k)), default=(0, 0, 0, 0))
        if uniq or multi: print(k[0], k[1] + 1, k[2], {"+": 1, "-": 2}.get(t["strand"], 0), code, int(t["group"] == "known"), uniq, multi, over, sep="\t")
    with open(f"{a.dir}/ref/SJ.out.tab") as f:
        for l in f:
            c, x, y = l.split("\t")[:3]
            if (c, int(x) - 1, int(y)) not in done: sys.stdout.write(l)


def selftest(_):
    import contextlib, io, subprocess, tempfile
    import pysam
    with tempfile.TemporaryDirectory() as d:
        #      0         10        20        30        40        50        60        70        80
        seq = "ACGTTGCAAC" "GGATCCTTAG" "CATGCATTAC" "GTTTCAGGCA" "TTGACCATGG" "CCAATTCCGG" "TTAACAGCAT" "GCATCGATCG"
        open(f"{d}/r.fa", "w").write(f">c1\n{seq}\n>c2\n{seq}\n")
        # chr c1: SNV at 5 (1-based), 4-base deletion after 20, 3-base insertion after 40
        open(f"{d}/v.vcf", "w").write("##fileformat=VCFv4.2\n##contig=<ID=c1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n"
                                      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n"
                                      f"c1\t5\t.\tT\tG\t.\t.\t.\tGT\t1\nc1\t20\t.\t{seq[19:24]}\t{seq[19]}\t.\t.\t.\tGT\t1\nc1\t40\t.\t{seq[39]}\t{seq[39]}TTT\t.\t.\t.\tGT\t1\n")
        bt = os.environ.get("BCFTOOLS", "bcftools")
        subprocess.run(f"{bt} view -Oz -o {d}/v.vcf.gz {d}/v.vcf && {bt} index -t {d}/v.vcf.gz && "
                       f"{bt} consensus -f {d}/r.fa -c {d}/c.chain {d}/v.vcf.gz > {d}/h.fa", shell=True, check=True, stderr=subprocess.DEVNULL)
        c = Chain(f"{d}/c.chain"); h = pysam.FastaFile(f"{d}/h.fa"); r = pysam.FastaFile(f"{d}/r.fa"); hs = h.fetch("c1")
        assert len(hs) == 79 and h.fetch("c2") == seq
        assert [p for p in range(80) if c.pos("c1", p) is None] == [20, 21, 22, 23]
        assert all(hs[c.pos("c1", p)] == seq[p] for p in range(80) if p not in (4, 20, 21, 22, 23)) and hs[4] == "G"
        assert all(c.pos("c2", p) == p for p in range(80))
        assert c.span("c1", 20, 24) is None and c.span("c1", 18, 26) == (18, 22) and c.span("c1", 22, 30) == (20, 26) and c.span("c1", 10, 22) == (10, 20)
        assert intron_candidates(c, "c1", 45, 75) == {(44, 74)}                  # both indels upstream: -4 +3
        assert intron_candidates(c, "c1", 10, 35) == {(10, 31)}                  # the deletion is inside
        assert intron_candidates(c, "c1", 40, 70) == {(39, 69), (36, 69)}        # the insertion is at the donor
        assert intron_candidates(c, "c1", 20, 24) == set()                       # the "intron" is the deletion
        open(f"{d}/e.fa", "w").write(">e\nAACGTACCCCCCCCCCCCCGTATTTT\n"); e = pysam.FastaFile(f"{d}/e.fa")
        assert e.fetch("e")[:3] + e.fetch("e")[19:] == e.fetch("e")[:5] + e.fetch("e")[21:]
        assert set(equivalents(e, "e", 3, 19)) >= {(3, 19), (4, 20), (5, 21), (6, 22)}
        for s, t in equivalents(e, "e", 3, 19): assert e.fetch("e")[:s] + e.fetch("e")[t:] == e.fetch("e")[:3] + e.fetch("e")[19:]
        assert introns([(4, 3), (0, 10), (3, 100), (0, 5), (2, 2), (0, 5), (3, 50), (0, 7)], 1000) == [[1010, 1110, 10, 10], [1122, 1172, 10, 7]]
        assert motif(r, "c1", 30, 37, "+") == "GT-AG" and abs(sign_test(5, 0) - 0.0625) < 1e-12 and sign_test(3, 3) == 1.0
        g = lambda group, on, motifs: designated({"group": group, "on": on, "hap_motifs": motifs})
        assert g("created", "2", "GT-AA,GT-AG") == ["pat"] and g("created", "1,2", "GT-AG,GT-AG") == ["mat"] == g("novel_canonical", "1,2", "GT-AG,GT-AG")
        assert g("deleted", "1", "GC-AG,DEL") == ["pat"] and g("deleted", "-", "DEL,DEL") == ["mat", "pat"]
        assert [grch38_step(*x, 3) for x in ((3, 0, 3), (2, 5, 7), (2, 2, 4), (0, 0, 2))] == ["listed", "listed_elsewhere", "not_listed", "not_aligned"]
        # own-sj: c1 10-35 is canonical (code 1) with 4 reads on pat only, c1 45-75 is GRCh38's alone, c2 5-40 is no target
        for r, rows in (("ref", ("c1\t46\t75\t1\t1\t0\t9\t0\t30", "c2\t6\t40\t2\t2\t1\t7\t0\t30")), ("mat", ()), ("pat", ("c1\t11\t31\t1\t1\t0\t4\t1\t25",))):
            os.mkdir(f"{d}/{r}"); open(f"{d}/{r}/SJ.out.tab", "w").write("".join(x + "\n" for x in rows))
            if r != "ref": os.link(f"{d}/c.chain", f"{d}/{r}/genome.chain")
        cols = "chrom start end strand known variant read_phase ref_motif canonical_on_haplotypes hap_motifs bam_n_spanning".split()
        open(f"{d}/t.tsv", "w").write("\n".join("\t".join(x) for x in [cols] + [["c1", str(s), str(e), "+", "false", "created", "consistent", "GT-AA", "2", "GT-AA,GT-AG", "5"] for s, e in ((11, 35), (46, 75))]) + "\n")
        with contextlib.redirect_stdout(io.StringIO()) as got: own_sj(argparse.Namespace(dir=d, targets=f"{d}/t.tsv"))
        assert got.getvalue().splitlines() == ["c1\t11\t35\t1\t1\t0\t4\t1\t25", "c2\t6\t40\t2\t2\t1\t7\t0\t30"], got.getvalue()
    print("selftest: OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(required=True)
    p = sp.add_parser("lift-gtf"); p.add_argument("--chain", required=True); p.add_argument("--gtf", required=True); p.set_defaults(f=lift_gtf)
    p = sp.add_parser("count"); p.add_argument("--targets", required=True); p.add_argument("--chain"); p.add_argument("--out", required=True)
    p.add_argument("--near", required=True); p.set_defaults(f=count)
    p = sp.add_parser("own-sj"); p.add_argument("--dir", required=True); p.add_argument("--targets", required=True); p.set_defaults(f=own_sj)
    p = sp.add_parser("score"); p.add_argument("--dir", required=True); p.add_argument("--targets", required=True); p.add_argument("--genome", required=True)
    p.add_argument("--sample", default=""); p.add_argument("--min-reads", type=int, default=3, help="as sj_min_uniq_reads of the tool")
    p.add_argument("--b2", default=""); p.add_argument("--verdicts-genotypes", default=""); p.add_argument("--verdicts-grch38", default=""); p.add_argument("--verdicts-own", default="")
    p.set_defaults(f=score)
    sp.add_parser("selftest").set_defaults(f=selftest)
    a = ap.parse_args(); a.f(a)


if __name__ == "__main__":
    main()
