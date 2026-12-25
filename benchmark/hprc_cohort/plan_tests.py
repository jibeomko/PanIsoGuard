#!/usr/bin/env python3
"""The tests fixed before the 46 people of the batch were looked at, on the per-person outputs of run_sample.sh.

Three primary endpoints, two-sided, Holm at 0.05; an endpoint succeeds when its adjusted p is below 0.05 and the effect
has the expected direction. Four people (EXPLORATORY) gave the hypotheses and are left out, except for HG00146 in
endpoint 3, whose Arm B2 had not been seen. `--exploratory` runs the same code on those four, to check that it works.

  1  Annotated introns that are deletion alleles (annotation_introns.tsv: GENCODE, RefSeq, CHESS and PODER together). In people
     without the deletion, which share of the long reads has the gap? Testable: at least 2 such people with reads, 72 reads
     in all (with fewer, even no gap at all leaves the interval above 5 %), 3 reads with the gap in carriers. "deletion" when the 95 % Clopper-Pearson interval of the share is below 5 %, "spliced" when it is
     above. Test: more than half of the testable events are "deletion". Introns of one event count once.
  2  Short-read support that GRCh38 loses. Per person: (gained - lost) / n of the `created` junctions on the own genome,
     minus the same of the novel canonical junctions no variant explains (STAR's list, 3 unique reads). Sign test over people.
  3  Precision of the 1000 Genomes calls against the personal assembly (Arm B2), above 0.85. A junction seen in several
     people counts once, confirmed when it is confirmed in all of them.

People leave when their RNA is not theirs (identity.tsv: at least 100 sites, mean share below 0.90; long and short reads
apart) and, for endpoint 2, when STAR maps under 70 % of the short reads uniquely. Nobody replaces them, and the numbers with
them are given too. Secondary results are effect sizes, without a claim of significance.
"""
import argparse, collections, csv, json, os, sys
from scipy.stats import binom, binomtest, f as f_dist
from analyze_cohort import load_b2_truth, summarize_junctions

EXPLORATORY = ("HG03516", "HG02717", "HG00621", "HG00146")
CATALOGS = ("gencode_v49", "refseq", "chess", "poder")
MIN_SITES, MIN_SHARE, MIN_UNIQUE = 100, 0.90, 70.0
MAX_GAP, MIN_PEOPLE, MIN_READS, MIN_CARRIER_GAPS = 0.05, 2, 72, 3
PRECISION = 0.85


def rows(path):
    with open(path) as f: return list(csv.DictReader(f, delimiter="\t"))


def exact(k, n, p):
    """Twice the smaller tail of the binomial distribution, and the 95 % Clopper-Pearson interval."""
    if not n: return 1.0, (0.0, 1.0)
    ci = binomtest(k, n, p).proportion_ci(method="exact")
    return min(1.0, 2 * min(binom.cdf(k, n, p), binom.sf(k - 1, n, p))), (float(ci.low), float(ci.high))


def holm(ps):
    out, top = [0.0] * len(ps), 0.0
    for r, i in enumerate(sorted(range(len(ps)), key=lambda i: ps[i])):
        top = max(top, min(1.0, ps[i] * (len(ps) - r))); out[i] = top
    return out


def classify(people):
    """One annotated intron. people: [(deletion alleles or None, reads with the gap, reads straight through)]."""
    non = [(g, t) for a, g, t in people if a == 0 and g + t]
    g, n = sum(x for x, _ in non), sum(x + y for x, y in non)
    carriers = sum(g for a, g, _ in people if a)
    if len(non) < MIN_PEOPLE or n < MIN_READS or carriers < MIN_CARRIER_GAPS: return "not testable", g, n, carriers
    lo, hi = exact(g, n, MAX_GAP)[1]
    return "deletion" if hi < MAX_GAP else "spliced" if lo > MAX_GAP else "undecided", g, n, carriers


def endpoint1(introns, tables, catalog=None):
    """tables: one {(chrom, start0, end): row of annotation_introns.py count} per person."""
    events = {}
    for r in introns:
        if catalog and catalog not in r["catalogs"].split(","): continue
        k = (r["chrom"], r["start0"], r["end"])
        obs = []
        for t in tables:
            x = t[k]; h = (x["mat"], x["pat"])
            obs.append((None if "NA" in h else int(h[0]) + int(h[1]), int(x["gap"]), int(x["through"])))
        c = classify(obs)
        if r["event"] not in events or events[r["event"]][1][0] == "not testable": events[r["event"]] = (r, c)   # the first testable intron speaks for the event
    n = collections.Counter(c[0] for _, c in events.values())
    tested = sum(n.values()) - n["not testable"]
    p, ci = exact(n["deletion"], tested, 0.5)
    return {"events": len(events), **{k: n[k] for k in ("not testable", "deletion", "undecided", "spliced")}, "share": n["deletion"] / tested if tested else None,
            "ci95": ci, "p": p, "expected_direction": 2 * n["deletion"] > tested,
            "calls": [{"intron": "{chrom}:{start0}-{end}".format(**r), "gene": r["gene"], "call": c[0], "gap_reads_without_deletion": c[1], "reads_without_deletion": c[2],
                       "gap_reads_of_carriers": c[3]} for r, c in events.values() if c[0] != "not testable"]}


def endpoint2(metrics):
    """metrics: {person: metrics.json of the realignment}."""
    net = lambda x: (x["gained"] - x["lost"]) / x["n"] if x["n"] else 0.0
    d = {s: net(m["groups"]["created"]["sj"]) - net(m["groups"]["novel_canonical"]["sj"]) for s, m in metrics.items()}
    up, down = sum(x > 0 for x in d.values()), sum(x < 0 for x in d.values())
    p, ci = exact(up, up + down, 0.5)
    v = sorted(d.values()); m = len(v) // 2
    return {"people": len(d), "above_zero": up, "below_zero": down, "median": (v[m] + v[~m]) / 2 if v else None, "ci95_share_above": ci, "p": p, "expected_direction": up > down, "per_person": d}


def endpoint3(called):
    """called: {person: {junction: confirmed by the assembly}}."""
    j = {}
    for calls in called.values():
        for k, ok in calls.items(): j[k] = j.get(k, True) and ok
    p, ci = exact(sum(j.values()), len(j), PRECISION)
    return {"people": {s: [sum(c.values()), len(c)] for s, c in called.items()}, "junctions": len(j), "confirmed": sum(j.values()), "precision": sum(j.values()) / len(j) if j else None,
            "ci95": ci, "p": p, "expected_direction": bool(j) and sum(j.values()) / len(j) > PRECISION}


def secondary(metrics):
    """Sums over people: where GRCh38 loses `created` junctions, false support of deletions, and what STAR's filter costs."""
    out = {"people": len(metrics)}
    step = collections.Counter()
    for m in metrics.values(): step.update(m["created_grch38_step"])
    out["created_grch38_step"] = dict(step)
    add = lambda f: sum(f(m) for m in metrics.values())
    out["support_on_grch38"] = {g: {"n": add(lambda m: m["groups"][g]["sj"]["n"]), "supported": add(lambda m: m["groups"][g]["sj"]["supported_grch38"]),
                                    "expected_for_real_introns": round(add(lambda m: m["expected_at_this_depth"][g]["expected_supported"]), 1)} for g in ("created", "deleted", "unspliced")}
    out["more_support_without_star_filter"] = {g: add(lambda m: m["groups"][g]["raw"]["supported_grch38"] - m["groups"][g]["sj"]["supported_grch38"])
                                               for g in ("created", "deleted", "unspliced", "novel_canonical", "novel_noncanonical", "disrupted")}
    return out


def group_test(people):
    """Rates at 10 M reads: does the superpopulation add to phasing method, FSM share and unspliced share? F test of the nested
    linear models. people: rows of per_sample_summary.tsv."""
    import numpy as np
    P = [r for r in people if "NA" not in (r["rate_per_10k_10m"], r["fsm_share"], r["mono_exonic_read_share"])]
    if not P: return None
    y = np.array([float(r["rate_per_10k_10m"]) for r in P])
    dummy = lambda k: [[float(r[k] == v) for r in P] for v in sorted({r[k] for r in P})[1:]]
    base = np.array([[1.0] * len(P), [float(r["fsm_share"]) for r in P], [float(r["mono_exonic_read_share"]) for r in P]] + dummy("phasing")).T
    full = np.hstack([base, np.array(dummy("superpop")).reshape(-1, len(P)).T])
    fit = lambda X: (float(((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]) ** 2).sum()), int(np.linalg.matrix_rank(X)))
    (r0, k0), (r1, k1) = fit(base), fit(full)
    if len(P) <= k1 or k1 == k0: return {"people": len(P), "p": None}
    F = ((r0 - r1) / (k1 - k0)) / (r1 / (len(P) - k1))
    return {"people": len(P), "F": F, "df": [k1 - k0, len(P) - k1], "p": float(f_dist.sf(F, k1 - k0, len(P) - k1))}


def load(a):
    """Per-person inputs, and who leaves for what reason."""
    here = os.path.dirname(os.path.abspath(__file__)); D = collections.defaultdict(dict); out = collections.defaultdict(list); missing = []
    for m in rows(a.manifest):
        s = m["sample_id"]; explore = s in EXPLORATORY
        d = f"{a.bench}/pig_{s.lower()}"; c, w = f"{d}/cohort_runs", f"{d}/refbias_3way"
        b2 = explore and s != "HG00146" if a.exploratory else not explore or s == "HG00146"   # whose Arm B2 is in endpoint 3
        if explore != a.exploratory and not b2: continue
        if not os.path.exists(f"{c}/identity.tsv"): missing.append(s); continue
        for r in rows(f"{c}/identity.tsv"):
            if int(r["sites"]) < MIN_SITES: out[s].append(f"{r['source']}: identity not decided, {r['sites']} sites")
            elif float(r["mean_share"]) < MIN_SHARE: out[s].append(f"{r['source']}: not this person ({r['mean_share']})"); D["drop_" + r["source"]][s] = 1
        if explore == a.exploratory:
            D["introns"][s] = {(r["chrom"], r["start0"], r["end"]): r for r in rows(f"{c}/annotation_introns.tsv")}
            if m["in_mage"] == "true":
                if not os.path.exists(f"{c}/realign/metrics.json"): missing.append(s + " (realign)")
                else:
                    D["metrics"][s] = json.load(open(f"{c}/realign/metrics.json"))
                    uniq = next(float(l.split("|")[1].strip(" \t\n%")) for l in open(f"{c}/mage/Log.final.out") if "Uniquely mapped reads %" in l)
                    if uniq < MIN_UNIQUE: out[s].append(f"mage: {uniq} % uniquely mapped"); D["drop_mage"][s] = 1
        if b2 and m["tier"].startswith("tier1"):
            if not os.path.exists(f"{w}/armB2/junction_classes.tsv"): missing.append(s + " (Arm B2)")
            else:
                truth = load_b2_truth(f"{w}/armB2/junction_classes.tsv")[2]
                D["called"][s] = {k[:3]: k[:3] in truth for k in summarize_junctions(f"{w}/armC_1kgp/phased.junctions.tsv")["explained_map"]}
    return D, dict(out), missing, rows(f"{here}/annotation_introns.tsv")


def run(D, introns, drop=True):
    keep = lambda x, *why: {s: v for s, v in D[x].items() if not drop or not any(s in D[w] for w in why)}
    t, m, c = keep("introns", "drop_kinnex"), keep("metrics", "drop_kinnex", "drop_mage"), keep("called", "drop_kinnex")
    e = {"1_annotated_introns": endpoint1(introns, t.values()), "2_short_read_support": endpoint2(m), "3_precision_1000G": endpoint3(c)}
    for x, p in zip(e.values(), holm([x["p"] for x in e.values()])): x["p_holm"] = p; x["success"] = bool(p < 0.05 and x["expected_direction"])
    return {"primary": e, "secondary": {"annotated_introns_" + k: endpoint1(introns, t.values(), k) for k in CATALOGS} | {"short_reads": secondary(m) if m else None}}


def selftest():
    assert holm([0.01, 0.04, 0.03]) == [0.03, 0.06, 0.06] and holm([0.5, 1, 0.001]) == [1.0, 1.0, 0.003]
    p, ci = exact(20, 20, 0.5); assert abs(p - 2 / 2 ** 20) < 1e-12 and ci[1] == 1.0 and exact(0, 0, .5) == (1.0, (0.0, 1.0)) and exact(5, 10, .5)[0] == 1.0
    assert classify([(0, 0, 50), (0, 0, 60), (1, 9, 9)])[0] == "deletion" and classify([(0, 25, 50), (0, 0, 60), (2, 9, 0)])[0] == "spliced"
    assert classify([(0, 0, 50), (None, 0, 60), (1, 9, 9)])[0] == "not testable" == classify([(0, 0, 50), (0, 0, 60), (1, 2, 9)])[0] == classify([(0, 0, 50), (0, 0, 0), (1, 9, 9)])[0]
    assert classify([(0, 0, 41), (0, 0, 30), (1, 9, 9)])[0] == "not testable" and classify([(0, 0, 42), (0, 0, 30), (1, 9, 9)])[0] == "deletion"   # 72 is the least that can pass
    assert classify([(0, 2, 40), (0, 0, 40), (1, 9, 9)])[0] == "undecided"
    row = lambda a, g, t: {"mat": a[0], "pat": a[1], "gap": g, "through": t}
    I = [{"chrom": "c", "start0": str(i), "end": "9", "event": e, "catalogs": x, "gene": "G"} for i, e, x in ((1, "a", "gencode_v49"), (2, "a", "gencode_v49,chess"), (3, "b", "chess"))]
    T = [{("c", str(i), "9"): row(a, g, t) for i in (1, 2, 3)} for a, g, t in (("00", 0, 90), ("00", 0, 90), ("01", 8, 8), (("NA", "0"), 50, 0))]
    e = endpoint1(I, T, "gencode_v49"); assert (e["events"], e["deletion"], e["p"]) == (1, 1, 1.0) and endpoint1(I, T)["deletion"] == 2
    x = lambda g, l: {"groups": {"created": {"sj": {"gained": g, "lost": l, "n": 30}}, "novel_canonical": {"sj": {"gained": 5, "lost": 5, "n": 900}}}}
    e = endpoint2({i: x(3, 0) for i in range(8)} | {9: x(0, 0)}); assert (e["above_zero"], e["below_zero"]) == (8, 0) and abs(e["p"] - 2 / 2 ** 8) < 1e-12
    e = endpoint3({"A": {1: True, 2: True, 3: False}, "B": {1: True, 2: False}}); assert (e["junctions"], e["confirmed"], e["expected_direction"]) == (3, 1, False)
    P = [{"superpop": "ABCDE"[i % 5], "phasing": ("hic", "trio")[i // 5 % 2], "fsm_share": str(.5 + .01 * (i * 7 % 11)), "mono_exonic_read_share": str(.1 + .01 * (i * 3 % 13)),
          "rate_per_10k_10m": str(100 + 30 * (i % 5 == 0) + i * 17 % 7)} for i in range(46)]
    assert group_test(P)["p"] < 1e-6 and group_test(P)["df"][0] == 4 and group_test([{**r, "rate_per_10k_10m": str(100 + i * 17 % 7)} for i, r in enumerate(P)])["p"] > .01 and group_test(P[:4])["p"] is None
    print("selftest: OK")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "cohort_50.tsv")); ap.add_argument("--bench", default=os.environ.get("BENCH", ""))
    ap.add_argument("--summary", default="", help="per_sample_summary.tsv of analyze_cohort.py, for the comparison of groups"); ap.add_argument("--out", required=False)
    ap.add_argument("--exploratory", action="store_true"); ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest: return selftest()
    if not os.path.isdir(a.bench): ap.error("set BENCH or --bench")
    D, left, missing, introns = load(a)
    res = {"people": "exploratory, only to check the code" if a.exploratory else "confirmatory", "n_long_reads": len(D["introns"]), "n_short_reads": len(D["metrics"]), "missing": missing, "remarks": left, **run(D, introns)}
    if D["drop_kinnex"] or D["drop_mage"]: res["with_everybody"] = run(D, introns, drop=False)["primary"]
    if a.summary:
        P = [r for r in rows(a.summary) if (r["sample_id"] in EXPLORATORY) == a.exploratory and r["sample_id"] not in D["drop_kinnex"]]
        few = [r for r in P if r["mono_exonic_read_share"] != "NA" and float(r["mono_exonic_read_share"]) <= 0.30]
        res["secondary"]["groups"] = {"all": group_test(few), "hic_only": group_test([r for r in few if "hic" in r["phasing"].lower().replace("-", "")])}
    if a.out: json.dump(res, open(a.out, "w"), indent=1)
    print(res["people"], f"long reads {res['n_long_reads']}, short reads {res['n_short_reads']}; missing: {', '.join(missing) or 'nobody'}")
    for s, w in left.items(): print(" ", s, "; ".join(w))
    for k, e in res["primary"].items():
        print(k, "success" if e["success"] else "no success", f"p {e['p']:.3g}, Holm {e['p_holm']:.3g}", {x: v for x, v in e.items() if x not in ("calls", "per_person", "p", "p_holm", "success", "expected_direction")}, sep="\t")


if __name__ == "__main__":
    main()
