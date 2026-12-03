#!/usr/bin/env python3
"""Sequence continuity of the `unspliced` standard, without the reads' alignment to the assembly.

For every novel GRCh38 junction that classify_junctions.py labels `unspliced` on the assembly (B2),
and for a control set of junctions it labels same-canonical with a canonical GRCh38 motif (splices
in the person too): the junction reads' own bases on both sides of the GRCh38 gap, F on each side,
taken from the GRCh38 alignment; the most frequent such 2F-mer among the junction reads is
searched exactly, in both orientations,
  - in GRCh38 from 5 kb before the junction to 5 kb after it, and
  - in each haplotype of the person's assembly, within 50 kb plus the junction's length of the
    position the assembly-to-GRCh38 alignment (minimap2 asm5 PAF, primary records) gives for the
    junction's start.
A match in a haplotype means the person's genome holds the read's sequence without the gap.

Criteria (fixed):
  primary      F = 75 when at least one junction read has 75 bases on both sides of the gap,
               else F = 25; the junction is found when that 2F-mer is in a haplotype
  sensitivity  found when the 150-mer or the 50-mer is in a haplotype
  assessable   at least one junction read has 25 bases on both sides of the gap
  controls     300 junctions drawn with seed 1 from the same-canonical, canonical-on-GRCh38 rows
               of junction_classes.tsv in file order

Writes WORK/armB2/sequence_check.tsv (one row per junction) and, with --emit-metrics, the counts
into the envelope as metrics.sequence_check.samples.<label>, with metrics.sequence_check.pooled
summed over the individuals present.

Usage: sequence_check.py --work W --data D --genome GRCh38.fa --label ID [--emit-metrics m.json]
"""
import argparse, collections, csv, fcntl, json, random, sys
import pysam

FLANKS = (75, 25)
N_CONTROLS = 300
GRCH38_PAD = 5000
ASM_PAD = 50000
RC = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(RC)[::-1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True); ap.add_argument("--data", required=True)
    ap.add_argument("--genome", required=True); ap.add_argument("--label", required=True)
    ap.add_argument("--emit-metrics")
    a = ap.parse_args()
    W, D = a.work, a.data
    ref = pysam.FastaFile(a.genome); asm = pysam.FastaFile(f"{W}/armB2/diploid.fa")
    bam = pysam.AlignmentFile(f"{D}/rna.aln.bam")

    rows = list(csv.DictReader(open(f"{W}/armB2/junction_classes.tsv"), delimiter="\t"))
    uns = [r for r in rows if r["label"] == "unspliced"]
    ctl = [r for r in rows if r["label"] == "same-canonical" and r["canonical_A"] == "True"]
    random.seed(1); ctl = random.sample(ctl, min(N_CONTROLS, len(ctl)))

    paf = collections.defaultdict(list)   # GRCh38 chrom -> (tstart, tend, contig, strand, qstart, qend)
    for h in ("mat", "pat"):
        for line in open(f"{W}/paf/{h}.asm5.paf"):
            if "tp:A:P" not in line: continue
            f = line.split("\t")
            paf[f[5]].append((int(f[7]), int(f[8]), f[0], f[4], int(f[2]), int(f[3])))

    def windows(chrom, pos, pad):
        out = []
        for ts, te, q, st, qs, qe in paf.get(chrom, []):
            if ts <= pos <= te:
                x = qs + (pos - ts) if st == "+" else qe - (pos - ts)
                out.append((q, max(0, x - pad), x + pad))
        return out

    def read_kmer(chrom, s0, e, F):
        """Most frequent 2F-mer of the junction reads across the gap, and how many reads have one."""
        c = collections.Counter()
        for r in bam.fetch(chrom, max(0, s0 - 1), s0 + 1):
            if r.is_secondary or r.is_unmapped or r.query_sequence is None: continue
            pos, qp, seq = r.reference_start, 0, r.query_sequence
            for op, ln in r.cigartuples:
                if op == 3 and pos == s0 and pos + ln == e:
                    if qp >= F and qp + F <= len(seq): c[seq[qp - F:qp + F].upper()] += 1
                    break
                if op in (0, 2, 3, 7, 8): pos += ln
                if op in (0, 1, 4, 7, 8): qp += ln
                if pos > e: break
        return (c.most_common(1)[0][0] if c else None), sum(c.values())

    out_rows = []
    for name, rs in (("unspliced", uns), ("control_splice", ctl)):
        for r in rs:
            ch, s0, e = r["chrom"], int(r["start0"]), int(r["end"])
            row = {"set": name, "chrom": ch, "start0": s0, "end": e, "length": e - s0}
            wins = windows(ch, s0, ASM_PAD + e - s0)
            row["haplotypes_projected"] = len({q.split("#")[1] for q, _, _ in wins})
            g = ref.fetch(ch, max(0, s0 - GRCH38_PAD), e + GRCH38_PAD).upper()
            for F in FLANKS:
                km, n = read_kmer(ch, s0, e, F)
                found = set()
                if km:
                    for q, lo, hi in wins:
                        sq = asm.fetch(q, lo, min(hi, asm.get_reference_length(q))).upper()
                        if km in sq or rc(km) in sq: found.add(q.split("#")[1])
                row[f"reads_{F}"] = n
                row[f"haplotypes_{F}"] = "+".join(sorted(found)) if km else "NA"
                row[f"in_grch38_{F}"] = (km in g or rc(km) in g) if km else "NA"
            out_rows.append(row)
    path = f"{W}/armB2/sequence_check.tsv"
    with open(path, "w") as o:
        w = csv.DictWriter(o, delimiter="\t", fieldnames=list(out_rows[0].keys())); w.writeheader(); [w.writerow(r) for r in out_rows]
    print("wrote", path, file=sys.stderr)

    res = {}
    for name in ("unspliced", "control_splice"):
        rs = [r for r in out_rows if r["set"] == name]
        c = collections.Counter()
        for r in rs:
            if r["reads_25"] == 0: c["unassessable"] += 1; continue
            c["assessable"] += 1
            F = 75 if r["reads_75"] > 0 else 25
            hit = r[f"haplotypes_{F}"] not in ("", "NA")
            c["primary_found"] += hit
            c["primary_found_not_in_grch38"] += hit and r[f"in_grch38_{F}"] is False
            c["primary_found_both_haplotypes"] += hit and r[f"haplotypes_{F}"] == "1+2"
            c["either_found"] += any(r[f"haplotypes_{x}"] not in ("", "NA") for x in FLANKS)
            c["primary_flank_75"] += F == 75
        res[name] = {"n": len(rs), **{k: c[k] for k in ("assessable", "unassessable", "primary_found", "primary_found_not_in_grch38",
                                                         "primary_found_both_haplotypes", "either_found", "primary_flank_75")}}
        print(a.label, name, res[name], file=sys.stderr)

    if a.emit_metrics:
        with open(a.emit_metrics, "r+") as fh:   # the three individuals may finish at once
            fcntl.flock(fh, fcntl.LOCK_EX)
            env = json.load(fh)
            blk = env["metrics"].setdefault("sequence_check", {})
            blk.setdefault("samples", {})[a.label] = res
            pooled = {}
            for name in ("unspliced", "control_splice"):
                pooled[name] = {k: sum(s[name][k] for s in blk["samples"].values()) for k in res[name]}
            blk["pooled"] = pooled
            blk["individuals"] = sorted(blk["samples"])
            blk["criteria"] = (f"2F-mer of the junction reads' own bases across the GRCh38 gap (most frequent among the reads), searched exactly "
                               f"in both orientations in GRCh38 +-{GRCH38_PAD} bp and in each assembly haplotype within {ASM_PAD} bp plus the "
                               f"junction length of its PAF projection; primary F = 75 if any junction read has 75 bases on both sides, else 25; "
                               f"either = a match at F = 75 or F = 25; assessable = a read with 25 bases on both sides; controls = "
                               f"{N_CONTROLS} same-canonical junctions canonical on GRCh38, seed 1")
            fh.seek(0); fh.truncate(); json.dump(env, fh, indent=2, sort_keys=True); fh.write("\n")
        print("updated", a.emit_metrics, file=sys.stderr)


if __name__ == "__main__":
    main()
