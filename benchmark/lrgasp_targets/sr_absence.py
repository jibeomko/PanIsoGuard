#!/usr/bin/env python3
"""What lies behind the amplicon-supported targets that the Illumina junctions make ARTIFACT.

For every target novel against GENCODE v49 (SQANTI3 NIC/NNC) that the run with the Illumina junctions
(adj_<platform>_sr) calls ARTIFACT, on each platform:
  - the sign the verdict rests on (primary_mechanism) and the reason;
  - per novel junction: long reads that carry it in the platform's own library and in the other
    platform's (primary alignments, strand-compatible as the tool counts them: XS, or minimap2's ts
    flipped on reverse reads), unique short reads (the tool's sr_n_uniq), and the short reads the
    long reads lead one to expect, r x long reads, with r = short / long reads summed over the
    target's annotated junctions (NA when those carry fewer than 10 long reads);
  - reads that carry the whole chain (primary alignments whose introns contain the chain
    consecutively) in each library;
  - an annotated exon inside a novel intron whose insertion turns the chain into an annotated
    GENCODE chain, with the unique short reads at the two junctions it creates and the long reads at
    the novel junction, in each library, that hold the exon's bases as an insertion within 20 bp of
    either end of the junction: a micro-exon that the long-read aligners did not place.
Writes targets_run/sr_absence.tsv and, with --emit-metrics, metrics.sr_absence in the envelope.

Usage: sr_absence.py --lrgasp /mnt/Data/PanIsoGuard_bench/pig_lrgasp --annotation gencode.v49.gtf --genome GRCh38.fa
       [--emit-metrics m.json]
"""
import argparse, collections, csv, json, sys
import pysam

NOVEL = ("novel_in_catalog", "novel_not_in_catalog")
MIN_KNOWN_LR = 10
OTHER = {"pb": "ont", "ont": "pb"}
INS_PAD = 20


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lrgasp", required=True); ap.add_argument("--annotation", required=True); ap.add_argument("--genome", required=True)
    ap.add_argument("--emit-metrics")
    a = ap.parse_args()
    L = a.lrgasp; W = f"{L}/targets_run"
    csv.field_size_limit(1 << 30)
    tid = {}
    for setname, g in (("wtc11", "targets.gtf"), ("gencode", "targets_gencode.gtf")):
        for line in open(f"{L}/targets/{g}"):
            f = line.split("\t")
            if len(f) > 8: tid[f[8].split('transcript_id "')[1].split('"')[0]] = (setname, f[8].split('gene_id "')[1].split('"')[0])
    val = {}
    for setname, tsv in (("wtc11", "targets.tsv"), ("gencode", "targets_gencode.tsv")):
        for r in csv.DictReader(open(f"{L}/targets/{tsv}"), delimiter="\t"): val[(setname, r["target"])] = r["category"]
    sq = {r["isoform"]: r["structural_category"] for r in csv.DictReader(open(f"{W}/sq/tg_classification.txt"), delimiter="\t")}
    ex = collections.defaultdict(list)
    for line in open(f"{W}/targets_all.gtf"):
        f = line.split("\t")
        if len(f) > 8 and f[2] == "exon": ex[f[8].split('transcript_id "')[1].split('"')[0]].append((int(f[3]), int(f[4])))

    # GENCODE: chains (1-based first and last intron base) and exons, per (chrom, strand)
    gex = collections.defaultdict(list); gw = {}; gname = {}
    for line in open(a.annotation):
        f = line.split("\t")
        if len(f) < 9 or f[2] != "exon": continue
        t = f[8].split('transcript_id "')[1].split('"')[0]; gex[t].append((int(f[3]), int(f[4]))); gw[t] = (f[0], f[6])
        gname[t] = f[8].split('transcript_name "')[1].split('"')[0] if 'transcript_name "' in f[8] else t
    def chain(e):
        e = sorted(e); return tuple((e[i][1] + 1, e[i + 1][0] - 1) for i in range(len(e) - 1))
    g_chain = collections.defaultdict(list); g_exons = collections.defaultdict(set)
    for t, e in gex.items():
        g_chain[(gw[t], chain(e))].append(gname[t])
        for x in e: g_exons[gw[t]].add(x)

    bams = {p: pysam.AlignmentFile(f"{L}/{p}/{p}.bam") for p in ("pb", "ont")}
    ref = pysam.FastaFile(a.genome)
    def counted(r, strand):   # the reads lr_counts counts
        if r.is_secondary or r.is_unmapped: return False
        st = "."
        if r.has_tag("XS"): st = r.get_tag("XS")
        elif r.has_tag("ts"):
            t = r.get_tag("ts"); st = t if not r.is_reverse else {"+": "-", "-": "+"}.get(t, ".")
        return st in (strand, ".")
    def lr_counts(p, chrom, lo, hi, strand):
        c = collections.Counter()
        for r in bams[p].fetch(chrom, max(0, lo - 1), hi):
            if not counted(r, strand): continue
            pos = r.reference_start
            for op, ln in r.cigartuples:
                if op == 3: c[(pos + 1, pos + ln)] += 1
                if op in (0, 2, 3, 7, 8): pos += ln
        return c
    def inserted(p, chrom, k, strand, bases):
        """Reads at junction k with an insertion of exactly these bases within INS_PAD bp of either end."""
        n = 0
        for r in bams[p].fetch(chrom, k[0] - 1, k[0]):
            if not counted(r, strand) or r.query_sequence is None: continue
            pos, qp, at, hit = r.reference_start, 0, False, False
            for op, ln in r.cigartuples:
                if op == 3 and (pos + 1, pos + ln) == k: at = True
                if op == 1 and r.query_sequence[qp:qp + ln].upper() == bases and (abs(pos - (k[0] - 1)) <= INS_PAD or abs(pos - k[1]) <= INS_PAD): hit = True
                if op in (0, 2, 3, 7, 8): pos += ln
                if op in (0, 1, 4, 7, 8): qp += ln
            n += at and hit
        return n
    def whole_chain(p, chrom, ch):
        n = len(ch); k = 0
        for r in bams[p].fetch(chrom, ch[0][0] - 1, ch[-1][1]):
            if r.is_secondary or r.is_supplementary or r.is_unmapped: continue
            pos = r.reference_start; ri = []
            for op, ln in r.cigartuples:
                if op == 3: ri.append((pos + 1, pos + ln))
                if op in (0, 2, 3, 7, 8): pos += ln
            k += any(tuple(ri[j:j + n]) == ch for j in range(len(ri) - n + 1))
        return k

    rows, res = [], {}
    for p in ("pb", "ont"):
        adj = {r["isoform_id"]: r for r in csv.DictReader(open(f"{W}/adj_{p}_sr.adjudicated.tsv"), delimiter="\t")}
        sr, novel_of, strand_of, chrom_of = {}, collections.defaultdict(list), {}, {}
        known_of = collections.defaultdict(list)
        for r in csv.DictReader(open(f"{W}/adj_{p}_sr.junctions.tsv"), delimiter="\t"):
            k = (int(r["start"]), int(r["end"])); n = int(r["sr_n_uniq"]) if r["sr_n_uniq"] not in ("NA", "") else 0
            for i in r["isoforms"].split(","):
                (known_of if r["known"] == "true" else novel_of)[i].append(k); strand_of[i] = r["strand"]; chrom_of[i] = r["chrom"]
                sr[(r["chrom"], k)] = n
        sj = {}
        for line in open(f"{L}/star/SJ.out.tab"):
            f = line.split("\t"); sj[(f[0], int(f[1]), int(f[2]))] = int(f[6])
        summ = {}
        for v in ("supported", "unsupported"):
            sel = sorted(t for t in adj if tid.get(t) and val.get(tid[t]) == v and sq.get(t) in NOVEL and adj[t]["confidence_class"] == "ARTIFACT")
            out = []
            for t in sel:
                chrom, strand = chrom_of[t], strand_of[t]; ch = chain(ex[t]); lo, hi = ch[0][0], ch[-1][1]
                own, oth = lr_counts(p, chrom, lo, hi, strand), lr_counts(OTHER[p], chrom, lo, hi, strand)
                kl = sum(own[k] for k in known_of[t]); ks = sum(sr.get((chrom, k), 0) for k in known_of[t])
                ratio = ks / kl if kl >= MIN_KNOWN_LR else None
                jxs = []
                for k in novel_of[t]:
                    j = {"junction": f"{chrom}:{k[0]}-{k[1]}", "long_reads_own": own[k], "long_reads_other": oth[k], "short_reads": sr.get((chrom, k), 0),
                         "short_reads_expected": round(ratio * own[k], 2) if ratio is not None else None}
                    cands = []   # every annotated exon whose insertion gives an annotated chain; the best supported by short reads is reported
                    for (es, ee) in sorted(x for x in g_exons[(chrom, strand)] if x[0] > k[0] and x[1] < k[1]):
                        new = tuple(sorted(set(ch) - {k} | {(k[0], es - 1), (ee + 1, k[1])}))
                        if ((chrom, strand), new) in g_chain:
                            bases = ref.fetch(chrom, es - 1, ee).upper()
                            cands.append({"exon": f"{chrom}:{es}-{ee}", "length": ee - es + 1, "chain_becomes": sorted(g_chain[((chrom, strand), new)]),
                                          "short_reads_at_its_junctions": [sj.get((chrom, k[0], es - 1), 0), sj.get((chrom, ee + 1, k[1]), 0)],
                                          "long_reads_with_its_bases_inserted_own": inserted(p, chrom, k, strand, bases),
                                          "long_reads_with_its_bases_inserted_other": inserted(OTHER[p], chrom, k, strand, bases)})
                    if cands:
                        j["annotated_exon_inside"] = max(cands, key=lambda c: min(c["short_reads_at_its_junctions"]))
                        j["annotated_exons_inside_all"] = cands
                    jxs.append(j)
                d = {"target": tid[t][1], "set": tid[t][0], "mechanism": adj[t]["primary_mechanism"], "reason": adj[t]["verdict_reason"],
                     "whole_chain_reads_own": whole_chain(p, chrom, ch), "whole_chain_reads_other": whole_chain(OTHER[p], chrom, ch), "novel_junctions": jxs}
                out.append(d)
                for j in jxs:
                    rows.append({"platform": p, "validation": v, "target": d["target"], "mechanism": d["mechanism"], "whole_chain_own": d["whole_chain_reads_own"],
                                 "whole_chain_other": d["whole_chain_reads_other"], **{k2: j[k2] for k2 in ("junction", "long_reads_own", "long_reads_other", "short_reads", "short_reads_expected")},
                                 "annotated_exon_inside": j.get("annotated_exon_inside", {}).get("exon", ""),
                                 "chain_becomes": ",".join(j.get("annotated_exon_inside", {}).get("chain_becomes", [])),
                                 "short_reads_at_its_junctions": ",".join(map(str, j.get("annotated_exon_inside", {}).get("short_reads_at_its_junctions", []))),
                                 "long_reads_with_its_bases_inserted": ",".join(str(j["annotated_exon_inside"][f"long_reads_with_its_bases_inserted_{x}"]) for x in ("own", "other")) if "annotated_exon_inside" in j else ""})
            placed = [d for d in out if any("annotated_exon_inside" in j for j in d["novel_junctions"])]
            rest = [j for d in out if d not in placed for j in d["novel_junctions"]]
            summ[v] = {"artifact": len(out), "an_annotated_exon_inside_makes_an_annotated_chain": len(placed),
                       "the_others": {"targets": len(out) - len(placed),
                                      "most_long_reads_at_a_novel_junction_either_library": max((max(j["long_reads_own"], j["long_reads_other"]) for j in rest), default=None),
                                      "most_short_reads_expected": max((j["short_reads_expected"] for j in rest if j["short_reads_expected"] is not None), default=None),
                                      "short_reads_at_a_novel_junction": sum(j["short_reads"] for j in rest)},
                       "mechanism": dict(sorted(collections.Counter(d["mechanism"] for d in out).items())), "targets": out}
            print(p, v, {k2: x for k2, x in summ[v].items() if k2 != "targets"}, file=sys.stderr)
        res[p] = summ
    with open(f"{W}/sr_absence.tsv", "w") as o:
        w = csv.DictWriter(o, delimiter="\t", fieldnames=list(rows[0].keys())); w.writeheader(); [w.writerow(r) for r in rows]
    print("wrote", f"{W}/sr_absence.tsv", file=sys.stderr)
    if a.emit_metrics:
        env = json.load(open(a.emit_metrics))
        env["metrics"]["sr_absence"] = res
        json.dump(env, open(a.emit_metrics, "w"), indent=2, sort_keys=True); open(a.emit_metrics, "a").write("\n")
        print("updated", a.emit_metrics, file=sys.stderr)


if __name__ == "__main__":
    main()
