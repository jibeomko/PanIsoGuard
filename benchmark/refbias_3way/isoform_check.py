#!/usr/bin/env python3
"""Reference bias at the level of the isoform: what the whole intron chain is on the person's genome.

Isoforms: the NIC/NNC models of arm A (IsoQuant on GRCh38) in three groups,
  rescued   REFERENCE_BIAS in the run with the assembly's calls (armC_vcf/wgs) or with the phased
            1000 Genomes calls (armC_1kgp/phased)
  withT     the other models with a novel junction that the assembly standard T labels (score.py)
  control   600 of the rest, drawn with seed 1 from the sorted model ids

1. Junction level: rescued models whose every novel junction is in T.
2. On the assembly: each model's whole-chain reads on GRCh38 (primary alignments whose introns
   contain the model's whole chain consecutively; the first 20 found) are found again in their
   alignment to the person's assembly (arm B2, near the position the assembly-to-GRCh38 PAF gives
   for the model) and their intron chain there is compared with GENCODE lifted to the assembly
   (Liftoff): annotation-compatible (a consecutive part of a lifted transcript's chain, every
   intron boundary within 5 bp; transcript ends are not compared), intronless, or
   annotation-incompatible. A model is assessable with >= 3 reads found there; its category is the
   most frequent one among them.
3. On GRCh38 alone: a REFERENCE_BIAS model's chain with the junctions its run explains by a deletion
   or by the reads' fit to a haplotype removed, against GENCODE: an annotated chain exactly,
   contained in one, no intron left, or still novel; and how often that agrees with 2.
4. The catalog view: the rescued and withT models the assembly shows annotation-compatible or
   intronless, by PanIsoGuard class in both runs and by SQANTI3's rules filter.
5. SQANTI3's rules filter on the REFERENCE_BIAS models of each run, by what explains them: kept,
   discarded, and the columns whose rule the discarded ones fail (rules_filtering_reasons.txt;
   its "NA value in <column>" is a note that a rule could not be tested, not a failed one).

The counts come with what they are a share of: the NIC/NNC models of arm A, their novel junctions,
and those of them in T.

Writes WORK/armB2/isoform_check.tsv (one row per model) and, with --emit-metrics, the counts into
the envelope as metrics.isoform_check.samples.<label>, with metrics.isoform_check.pooled summed
over the individuals present.

Usage: isoform_check.py --work W --data D --annotation gencode.v49.gtf --label ID [--emit-metrics m.json]
"""
import argparse, collections, csv, fcntl, json, random, sys
import pysam

TL = {"same-canonical", "shifted-known", "unspliced"}
TOL = 5
MAX_READS = 20
MIN_READS = 3
N_CONTROL = 600
PAF_PAD = 30000
RUNS = (("vcf", "armC_vcf/wgs"), ("kgp", "armC_1kgp/phased"))
HELD = {"UNCONFIRMED", "UNRESOLVED"}


def chain(exons):
    """Introns as (0-based first base, 0-based exclusive end), from 1-based inclusive exons."""
    e = sorted(exons)
    return tuple((e[i][1], e[i + 1][0] - 1) for i in range(len(e) - 1))


def gtf_exons(path, keep=None):
    ex = collections.defaultdict(list); where = {}
    for line in open(path):
        f = line.split("\t")
        if len(f) < 9 or f[2] != "exon": continue
        t = f[8].split('transcript_id "')[1].split('"')[0]
        if keep is not None and t not in keep: continue
        ex[t].append((int(f[3]), int(f[4]))); where[t] = (f[0], f[6])
    return ex, where


def kind(reason):
    return "created" if "haplotype_variant" in reason else "deletion_read_fit"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True); ap.add_argument("--data", required=True)
    ap.add_argument("--annotation", required=True, help="the GRCh38 annotation (GENCODE v49)")
    ap.add_argument("--label", required=True); ap.add_argument("--emit-metrics")
    a = ap.parse_args()
    W, D = a.work, a.data
    csv.field_size_limit(1 << 30)

    cat = {p["isoform"]: p["structural_category"] for p in csv.DictReader(open(f"{W}/armA/sq/iq_classification.txt"), delimiter="\t")}
    nicnnc = {i for i, c in cat.items() if c in ("novel_in_catalog", "novel_not_in_catalog")}
    rules = {p["isoform"]: p["filter_result"] for p in csv.DictReader(open(f"{W}/armA/sq/rules/rules_RulesFilter_classification.txt"), delimiter="\t")}
    why = {p["isoform"]: sorted({x.split(":")[0].strip() for x in p["filter_reason"].split(";") if ":" in x})
           for p in csv.DictReader(open(f"{W}/armA/sq/rules/rules_filtering_reasons.txt"), delimiter="\t")}
    jx_of = collections.defaultdict(list)
    for p in csv.DictReader(open(f"{W}/armA/sq/iq_junctions.txt"), delimiter="\t"):
        if p["junction_category"] == "novel":
            jx_of[p["isoform"]].append((p["chrom"], int(p["genomic_start_coord"]) - 1, int(p["genomic_end_coord"])))
    lab = {(p["chrom"], int(p["start0"]), int(p["end"])): p for p in csv.DictReader(open(f"{W}/armB2/junction_classes.tsv"), delimiter="\t")}
    T = {k for k, p in lab.items() if p["label"] in TL and not (p["label"] == "same-canonical" and p["canonical_A"] == "True")}
    adj, explained = {}, {}
    for run, pre in RUNS:
        adj[run] = {p["isoform_id"]: p for p in csv.DictReader(open(f"{W}/{pre}.adjudicated.tsv"), delimiter="\t")}
        explained[run] = {(p["chrom"], int(p["start"]) - 1, int(p["end"])) for p in csv.DictReader(open(f"{W}/{pre}.junctions.tsv"), delimiter="\t")
                          if p["known"] == "false" and p["variant"] in ("deleted", "unspliced")}
    ex, where = gtf_exons(f"{D}/isoquant_out/iq/iq.transcript_models.gtf", nicnnc)
    rb = {i for run in adj for i, p in adj[run].items() if p["confidence_class"] == "REFERENCE_BIAS"}
    withT = {i for i in nicnnc if any(k in T for k in jx_of.get(i, []))} - rb
    random.seed(1); ctl = set(random.sample(sorted(nicnnc - rb - withT), N_CONTROL))
    sel = [t for t in sorted(rb | withT | ctl) if t in ex and chain(ex[t])]
    print(a.label, "NIC/NNC", len(nicnnc), "rescued", len(rb), "withT", len(withT), "models examined", len(sel), file=sys.stderr)

    # GENCODE on GRCh38 (for 3) and lifted to the assembly (for 2)
    gex, gwhere = gtf_exons(a.annotation)
    g_chains = collections.defaultdict(set); g_by_first = collections.defaultdict(list)
    for t, e in gex.items():
        c = chain(e)
        if not c: continue
        g_chains[gwhere[t]].add(c)
        for i in c: g_by_first[(gwhere[t], i)].append(c)
    lex = collections.defaultdict(list)           # (contig, lifted transcript) -> exons
    for line in open(f"{W}/armB2/diploid.gtf"):
        f = line.split("\t")
        if len(f) > 8 and f[2] == "exon": lex[(f[0], f[8].split('transcript_id "')[1].split('"')[0])].append((int(f[3]), int(f[4])))
    l_index = collections.defaultdict(list)       # (contig, intron start // 1000) -> chains holding that intron
    for (contig, _), e in lex.items():
        c = chain(e)
        for s, _ in c: l_index[(contig, s // 1000)].append(c)

    def near(x, y): return abs(x[0] - y[0]) <= TOL and abs(x[1] - y[1]) <= TOL

    def compatible(contig, rc):
        cands = [c for d in (-1, 0, 1) for c in l_index.get((contig, rc[0][0] // 1000 + d), [])]
        n = len(rc)
        return any(near(kc[j], rc[0]) and all(near(kc[j + i], rc[i]) for i in range(n)) for kc in cands for j in range(len(kc) - n + 1))

    def closed_category(key, c):
        if not c: return "no_intron_left"
        if c in g_chains[key]: return "annotated_chain"
        n = len(c)
        for kc in g_by_first.get((key, c[0]), []):
            for j in range(len(kc) - n + 1):
                if kc[j:j + n] == c: return "contained_in_annotated_chain"
        return "still_novel"

    paf = collections.defaultdict(list)
    for h in ("mat", "pat"):
        for line in open(f"{W}/paf/{h}.asm5.paf"):
            if "tp:A:P" not in line: continue
            f = line.split("\t"); paf[f[5]].append((int(f[7]), int(f[8]), f[0], f[4], int(f[2]), int(f[3])))

    def windows(chrom, lo, hi):
        out = []
        for ts, te, q, st, qs, qe in paf.get(chrom, []):
            if ts <= lo <= te or ts <= hi <= te:
                x = qs + (max(lo, ts) - ts) if st == "+" else qe - (min(hi, te) - ts)
                out.append((q, max(0, x - PAF_PAD), x + (hi - lo) + PAF_PAD))
        return out

    def introns(r):
        pos, out = r.reference_start, []
        for op, ln in r.cigartuples:
            if op == 3: out.append((pos, pos + ln))
            if op in (0, 2, 3, 7, 8): pos += ln
        return out

    bA = pysam.AlignmentFile(f"{D}/rna.aln.bam"); bB = pysam.AlignmentFile(f"{W}/armB2/rna.aln.bam")
    rows = []
    for t in sel:
        chrom, _ = where[t]; ch = list(chain(ex[t])); n = len(ch); lo, hi = ch[0][0], ch[-1][1]
        names = set()
        for r in bA.fetch(chrom, lo, hi):
            if r.is_secondary or r.is_supplementary or r.is_unmapped or r.reference_start > lo or r.reference_end < hi: continue
            ri = introns(r)
            if any(ri[j:j + n] == ch for j in range(len(ri) - n + 1)): names.add(r.query_name)
            if len(names) >= MAX_READS: break
        st = collections.Counter(); seen = set()
        if names:
            for q, wlo, whi in windows(chrom, lo, hi):
                if q not in bB.references: continue
                for r in bB.fetch(q, wlo, min(whi, bB.get_reference_length(q))):
                    if r.query_name not in names or r.query_name in seen or r.is_secondary or r.is_supplementary: continue
                    seen.add(r.query_name); rc = introns(r)
                    st["intronless" if not rc else ("annotation_compatible" if compatible(q, rc) else "annotation_incompatible")] += 1
        nf = sum(st.values())
        status = "unassessable" if nf < MIN_READS else max(("annotation_compatible", "intronless", "annotation_incompatible"), key=lambda k: st[k])
        ks = jx_of.get(t, [])
        row = {"isoform": t, "group": "rescued" if t in rb else ("withT" if t in withT else "control"), "n_novel": len(ks),
               "n_novel_in_T": sum(k in T for k in ks), "chain_reads_grch38": len(names), "reads_on_assembly": nf,
               **{f"n_{k}": st[k] for k in ("annotation_compatible", "intronless", "annotation_incompatible")}, "assembly": status,
               "sqanti3_rules": rules.get(t, "NA"), "sqanti3_reasons": "+".join(why.get(t, [])) or "-"}
        for run, _ in RUNS:
            p = adj[run].get(t, {})
            row[f"{run}_class"] = p.get("confidence_class", "NA"); row[f"{run}_reason"] = p.get("verdict_reason", "NA")
            if row[f"{run}_class"] == "REFERENCE_BIAS":
                closed = tuple(i for i in chain(ex[t]) if (chrom, i[0], i[1]) not in explained[run])
                row[f"{run}_closed"] = closed_category(where[t], closed)
            else:
                row[f"{run}_closed"] = "NA"
        rows.append(row)
    path = f"{W}/armB2/isoform_check.tsv"
    with open(path, "w") as o:
        w = csv.DictWriter(o, delimiter="\t", fieldnames=list(rows[0].keys())); w.writeheader(); [w.writerow(r) for r in rows]
    print("wrote", path, file=sys.stderr)

    STAT = ("annotation_compatible", "intronless", "annotation_incompatible", "unassessable")
    AGREE = {"annotated_chain": "annotation_compatible", "contained_in_annotated_chain": "annotation_compatible",
             "no_intron_left": "intronless", "still_novel": "annotation_incompatible"}
    res = {"criteria": None, "nic_nnc_models": len(nicnnc), "novel_junctions": len(lab), "novel_junctions_in_T": len(T)}   # what the counts below are a share of
    for run, _ in RUNS:
        res_r = [r for r in rows if r[f"{run}_class"] == "REFERENCE_BIAS"]
        blk = {"reference_bias": len(res_r), "every_novel_junction_in_T": sum(r["n_novel"] > 0 and r["n_novel_in_T"] == r["n_novel"] for r in res_r)}
        for k in ("created", "deletion_read_fit"):
            rs = [r for r in res_r if kind(r[f"{run}_reason"]) == k]
            b = {"n": len(rs), **{s: sum(r["assembly"] == s for r in rs) for s in STAT}}
            if k == "deletion_read_fit":
                b["closed_on_grch38"] = {c: sum(r[f"{run}_closed"] == c for r in rs) for c in AGREE}
                ass = [r for r in rs if r["assembly"] != "unassessable"]
                b["closed_agrees_with_assembly"] = {"assessable": len(ass), "agree": sum(AGREE[r[f"{run}_closed"]] == r["assembly"] for r in ass)}
            disc = [r for r in rs if r["sqanti3_rules"] == "Artifact"]
            b["sqanti3_rules"] = {"kept": sum(r["sqanti3_rules"] == "Isoform" for r in rs), "discarded": len(disc),
                                  "discarded_with": dict(sorted(collections.Counter(x for r in disc for x in r["sqanti3_reasons"].split("+")).items())),   # a model can fail several
                                  "discarded_by_reasons": dict(sorted(collections.Counter(r["sqanti3_reasons"] for r in disc).items()))}
            blk[k] = b
        res[run] = blk
    ctl_rows = [r for r in rows if r["group"] == "control"]
    ctl_ass = [r for r in ctl_rows if r["assembly"] != "unassessable"]
    ctl_nov = [r for r in ctl_ass if r["n_novel"] > 0]
    res["control"] = {"n": len(ctl_rows), "assessable": len(ctl_ass), **{s: sum(r["assembly"] == s for r in ctl_ass) for s in STAT[:3]},
                      "assessable_with_a_novel_junction": len(ctl_nov),
                      "with_a_novel_junction": {s: sum(r["assembly"] == s for r in ctl_nov) for s in STAT[:3]}}
    wt = [r for r in rows if r["group"] == "withT"]
    res["withT"] = {"n": len(wt), **{s: sum(r["assembly"] == s for r in wt) for s in STAT}}
    known = [r for r in rows if r["group"] != "control" and r["assembly"] in ("annotation_compatible", "intronless")]
    def classes(run):
        c = collections.Counter(r[f"{run}_class"] for r in known)
        return {"REFERENCE_BIAS": c["REFERENCE_BIAS"], "held": sum(c[x] for x in HELD),
                "NOVEL_PROBABLE": c["NOVEL_PROBABLE"], "NOVEL_CONFIRMED": c["NOVEL_CONFIRMED"], "ARTIFACT": c["ARTIFACT"],
                "by_class": dict(sorted(c.items()))}
    res["catalog"] = {"n": len(known), "vcf": classes("vcf"), "kgp": classes("kgp"),
                      "sqanti3_rules": dict(sorted(collections.Counter(r["sqanti3_rules"] for r in known).items()))}
    res["criteria"] = (f"whole-chain reads = primary GRCh38 alignments whose introns contain the model's whole chain consecutively (first "
                       f"{MAX_READS}); found again in the assembly alignment within {PAF_PAD} bp of the PAF projection; annotation-compatible = "
                       f"a consecutive part of a Liftoff GENCODE chain, intron boundaries within {TOL} bp, ends not compared; assessable = "
                       f">= {MIN_READS} reads found; category = the most frequent; control = {N_CONTROL} NIC/NNC models neither rescued nor "
                       f"holding a T junction, seed 1; held = UNCONFIRMED + UNRESOLVED")
    print(json.dumps(res, indent=1), file=sys.stderr)

    if a.emit_metrics:
        with open(a.emit_metrics, "r+") as fh:   # the three individuals may finish at once
            fcntl.flock(fh, fcntl.LOCK_EX)
            env = json.load(fh)
            blk = env["metrics"].setdefault("isoform_check", {})
            blk.setdefault("samples", {})[a.label] = res
            blk["individuals"] = sorted(blk["samples"])
            blk["pooled"] = pool([s for s in blk["samples"].values()])
            fh.seek(0); fh.truncate(); json.dump(env, fh, indent=2, sort_keys=True); fh.write("\n")
        print("updated", a.emit_metrics, file=sys.stderr)


def pool(samples):
    """Sum every integer leaf over the individuals; strings (the criteria) are taken from the first."""
    def add(xs):
        if isinstance(xs[0], dict):
            return {k: add([x[k] for x in xs if k in x]) for k in sorted(set().union(*xs))}
        if isinstance(xs[0], (int, float)) and not isinstance(xs[0], bool):
            return sum(xs)
        return xs[0]
    return add(samples)


if __name__ == "__main__":
    main()
