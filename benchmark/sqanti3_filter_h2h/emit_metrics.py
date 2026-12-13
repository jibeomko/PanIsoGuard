#!/usr/bin/env python3
"""Write the tracked envelope for the head-to-head (../results/sqanti3_filter_h2h/metrics.json):
per short-read setting, non-FSM metrics per method, plus bootstrap 95 % CIs (2000 resamples
of the non-FSM isoforms, seed 1) of the AUPRC difference PIG / PIG+bam minus allSJ3 (and
minus SQ3rules when there are no short reads). The `read_count_baseline` block that
count_baseline.py adds to the envelope is kept as it is.

Usage: emit_metrics.py <sqanti_sim work> <h2h work (run.sh OUT)> --emit-metrics out.json
"""
import datetime, json, os, random, sys

from score_h2h import GROUPS, at_share, band, build_labels, hold_frontier, load, metrics, pig_decisions, point, risk, table

SETTINGS = ["none", "oracle", "sr_250000", "sr_1000000", "sr_4000000"]


def risk_coverage(kind, path, pred, ids, label):
    """PanIsoGuard holds some isoforms; the other methods decide every one."""
    p = point(pig_decisions(path, ids) if kind == "pig" else {t: pred[t][0] for t in ids}, ids, label)
    return {"coverage": p["coverage"], "selective_risk": p["selective_risk"]}


def verdict_counts(path, ids):
    """What PanIsoGuard returns for the isoforms of the comparison: a decision is `confirmed` or `artifact`; the others are
    held (`unconfirmed`), known fragments, or not adjudicated."""
    want = set(ids); c = {}
    for r in table(path):
        if r["isoform_id"] in want: c[r["verdict"]] = c.get(r["verdict"], 0) + 1
    return c


def holding_rules(cls, pig_path, ids, label, resamples):
    """Is PanIsoGuard wrong less often only because it holds? The short-read rule made to hold too: `allSJ3` that
    holds what it would reject, and the best pair of thresholds on the same count chosen on the truth."""
    cov = {r["isoform"]: float(r["min_cov"]) if r["min_cov"] not in ("NA", "") else 0.0 for r in table(cls)}
    pig = pig_decisions(pig_path, ids); hold3 = band(cov, ids, None, 3); front = hold_frontier(cov, ids, label)
    d = sorted(risk(pig, r, label) - risk(hold3, r, label) for r in resamples)
    return {"PIG+bam": point(pig, ids, label), "allSJ3_holding": point(hold3, ids, label),
            "risk_diff_PIG+bam_minus_allSJ3_holding_95ci": [round(d[int(0.025 * len(d))], 3), round(d[int(0.975 * len(d)) - 1], 3)],
            "best_thresholds_on_truth_at_the_share_of_PIG+bam": at_share(front, len(ids), len(pig) / len(ids)),
            "frontier": [[b["coverage"], b["selective_risk"]] for b in front]}


def by_category(specs, preds, cls, ids, label, cat):
    """The same comparison within the ISM isoforms, where PanIsoGuard's call is a known fragment that it does not count
    as a decision, and within the NIC and NNC isoforms, where it tests a novel junction. With short reads (`cls` not
    None) the NIC + NNC group also gets the holding comparison and the AUPRC intervals, resampled within the group."""
    cls_pig = {r["isoform_id"]: r["confidence_class"] for r in table(specs["PIG+bam"][1])}
    out = {}
    for name, cats in GROUPS:
        g = sorted(t for t in ids if cat[t] in cats)
        e = {"n": len(g), "genuine": sum(label[t] == "genuine_novel" for t in g),
             "known_fragment": {l: sum(cls_pig[t] == "KNOWN_FRAGMENT" and label[t] == l for t in g) for l in ("genuine_novel", "false_novel")}}
        for n, pred in preds.items():
            m = metrics(pred, g, label)
            e[n] = {"TP": m["tp"], "FP": m["fp"], **{k: (None if m[k] != m[k] else round(m[k], 3)) for k in ("prec", "rec", "auprc")},
                    **risk_coverage(specs[n][0], specs[n][1], pred, g, label)}
        if cls is not None and name == "NIC+NNC":
            rng = random.Random(1); rs = [[g[rng.randrange(len(g))] for _ in g] for _ in range(2000)]
            e["holding"] = holding_rules(cls, specs["PIG+bam"][1], g, label, rs)
            e["auprc_diff_95ci"] = {}
            for b in ("allSJ3", "SRcount"):
                d = sorted(metrics(preds["PIG+bam"], r, label)["auprc"] - metrics(preds[b], r, label)["auprc"] for r in rs)
                e["auprc_diff_95ci"][f"PIG+bam_minus_{b}"] = [round(d[int(0.025 * len(d))], 3), round(d[int(0.975 * len(d)) - 1], 3)]
        out[name] = e
    return out


def methods_for(h2h, s, cls):
    m = {"SQ3rules": ("rules", f"{h2h}/{s}/rules/rules_RulesFilter_classification.txt"),
         "SQ3ml": ("ml", f"{h2h}/{s}/ml/ml_ML_classification.txt")}
    if s != "none":
        m["SQ3strict"] = ("rules", f"{h2h}/{s}/strict/strict_RulesFilter_classification.txt")
        m["allSJ3"] = ("mincov", cls)
        m["SRcount"] = ("srcount", cls)
    m["PIG"] = ("pig", f"{h2h}/{s}/pig.adjudicated.tsv")
    m["PIG+bam"] = ("pig", f"{h2h}/{s}/pigbam.adjudicated.tsv")
    return m


def main():
    work, h2h = sys.argv[1], sys.argv[2]
    out = sys.argv[sys.argv.index("--emit-metrics") + 1]
    base_cls = f"{work}/sqanti_out/flair_classification.txt"
    label, cat = build_labels(f"{work}/flair.isoforms.gtf", f"{work}/truth.truth.tsv", base_cls)
    ids = sorted(t for t in label if cat[t] != "full-splice_match")
    rng = random.Random(1)
    resamples = [[ids[rng.randrange(len(ids))] for _ in ids] for _ in range(2000)]

    def ci(pred_a, pred_b):
        d = sorted(metrics(pred_a, r, label)["auprc"] - metrics(pred_b, r, label)["auprc"] for r in resamples)
        return [round(d[int(0.025 * len(d))], 3), round(d[int(0.975 * len(d)) - 1], 3)]

    env_metrics = {"bootstrap_auprc_diff_vs_allSJ3_95ci": {}, "bootstrap_auprc_diff_vs_SQ3rules_95ci_no_short_reads": {}, "holding_rules": {},
                   "bootstrap_auprc_diff_vs_SRcount_95ci": {}, "by_category": {}}
    for s in SETTINGS:
        cls = base_cls if s == "none" else f"{h2h}/{s}/sq/flair_classification.txt"
        specs = methods_for(h2h, s, cls)
        preds = {n: load(k, p) for n, (k, p) in specs.items()}
        env_metrics[s] = {}
        for n, pred in preds.items():
            m = metrics(pred, ids, label)
            env_metrics[s][n] = {"TP": m["tp"], "FP": m["fp"],
                                 **{k: (None if m[k] != m[k] else round(m[k], 3)) for k in ("prec", "rec", "spec", "f1", "auprc")},
                                 **risk_coverage(specs[n][0], specs[n][1], pred, ids, label)}
            if specs[n][0] == "pig": env_metrics[s][n]["verdicts"] = verdict_counts(specs[n][1], ids)
        if s.startswith("sr_"): env_metrics["holding_rules"][s] = holding_rules(cls, specs["PIG+bam"][1], ids, label, resamples)
        env_metrics["by_category"][s] = by_category(specs, preds, None if s == "none" else cls, ids, label, cat)
        ref = "SQ3rules" if s == "none" else "allSJ3"
        cis = {n: ci(preds[n], preds[ref]) for n in ("PIG", "PIG+bam")}
        if s == "none":
            env_metrics["bootstrap_auprc_diff_vs_SQ3rules_95ci_no_short_reads"] = cis
        else:
            env_metrics["bootstrap_auprc_diff_vs_allSJ3_95ci"][s] = cis
            env_metrics["bootstrap_auprc_diff_vs_SRcount_95ci"][s] = {n: ci(preds[n], preds["SRcount"]) for n in ("PIG", "PIG+bam")}
        print(s, {n: env_metrics[s][n]["auprc"] for n in preds}, cis, file=sys.stderr)

    if os.path.exists(out):   # written by count_baseline.py
        kept = json.load(open(out)).get("metrics", {}).get("read_count_baseline")
        if kept is not None: env_metrics["read_count_baseline"] = kept
    prov = {}
    for line in open(f"{h2h}/none/pig.provenance.log"):
        if "\t" in line and not line.startswith("#"):
            k, v = line.rstrip("\n").split("\t", 1); prov.setdefault(k, v)
    env = {
        "protocol": "sqanti3_filter_h2h", "scope": "gencode_v49_chr22_sqanti_sim", "status": "tracked",
        "tool_version": prov.get("tool_version"), "ruleset_version": prov.get("ruleset_version"),
        "generated_utc": datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"), "source": None,
        "data_provenance": "SQANTI-SIM GENCODE v49 chr22 truth set of benchmark/sqanti_sim (FLAIR + SQANTI3 6.0.1); "
                           "non-FSM multi-exon isoforms, 730 genuine / 140 false. Short reads: none, the oracle truth "
                           "SJ.tab, or wgsim 2x100 pairs (250k/1M/4M) from the simulated transcripts weighted by "
                           "long-read counts -> STAR 2.7.4a 2-pass. Public/simulated.",
        "command": "bash benchmark/sqanti3_filter_h2h/run.sh (after benchmark/sqanti_sim/run.sh); "
                   "benchmark/sqanti3_filter_h2h/emit_metrics.py <work> <h2h> --emit-metrics ...; bootstrap CIs: "
                   "2000 resamples of the non-FSM isoforms, seed 1",
        "metrics": env_metrics,
        "notes": "Per setting: non-FSM genuine-vs-false metrics per method. allSJ3 = keep an isoform iff every "
                 "junction has >= 3 unique short reads (SQANTI3 min_cov). SQ3strict = SQANTI3 rules filter with "
                 "min_cov >= 3 required. SQ3ml uses SQANTI3's default TP/TN (FSM vs NNC) which is mismatched to "
                 "this simulation (most NNC are genuine), so it is reported but not used for conclusions. "
                 "Conclusion: PanIsoGuard is not more accurate than a one-line short-read rule; PIG+bam's small "
                 "AUPRC gain is within the bootstrap CI at every depth since 0.0.6 (the BAM gate needs >= 3 "
                 "spanning reads). With no short reads and no BAM it confirms nothing; with the BAM it ranks above "
                 "SQANTI3's default rules and level with the caller's own read count (read_count_baseline: the "
                 "caller's count as a filter and a ranking, SQANTI3's rules with FL >= k required, the whole-chain "
                 "read count alone; count_baseline.py). holding_rules: the comparison at an equal share decided. "
                 "allSJ3_holding accepts where allSJ3 does and holds the rest; best_thresholds_on_truth is the pair "
                 "of thresholds on the same count (accept at or above one, reject at or below another, hold between) "
                 "that is wrong least among the pairs deciding at least PanIsoGuard's share, chosen on the truth; "
                 "frontier lists [coverage, selective risk] of the pairs no other pair beats. With short reads the "
                 "holding rule is within the bootstrap interval of PanIsoGuard; without them the caller's read "
                 "count is not (read_count_baseline, block `holding`).",
    }
    json.dump(env, open(out, "w"), indent=2, sort_keys=True); open(out, "a").write("\n")
    print("wrote", out, file=sys.stderr)


if __name__ == "__main__":
    main()
