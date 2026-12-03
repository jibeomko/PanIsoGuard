#!/usr/bin/env python3
"""Head-to-head: PanIsoGuard vs the SQANTI3 rules / ML filter on SQANTI-SIM truth.

Same truth labels as ../sqanti_sim/score.py (exact intron-chain match):
genuine_novel = chain of a simulated transcript deleted from the reduced annotation,
false_novel = multi-exon chain matching no simulated transcript. Task: genuine vs
false among multi-exon isoforms, reported overall (non-FSM) and per SQANTI category.

Methods are NAME=KIND:PATH, KIND one of
  pig     PanIsoGuard adjudicated.tsv   positive = NOVEL_CONFIRMED/NOVEL_PROBABLE, score = class rank
  piglen  PanIsoGuard adjudicated.tsv   positive = anything but ARTIFACT (keep-filter semantics)
  rules   SQANTI3 *_RulesFilter_classification.txt   positive = filter_result == Isoform
  ml      SQANTI3 *_ML_classification.txt            positive = filter_result == Isoform, score = POS_MLprob
  mincov  SQANTI3 classification run with -c         positive = min_cov >= 3 (every junction has >= 3 unique
                                                     SR reads, the same gate as sj_min_uniq_reads)
  srcount SQANTI3 classification run with -c         the same call, ranked by min_cov itself

Usage: score_h2h.py <flair.isoforms.gtf> <truth.tsv> <sqanti_classification.txt> NAME=KIND:PATH ...
"""
import sys
from collections import defaultdict
from sklearn.metrics import average_precision_score

RANK = {"NOVEL_CONFIRMED": 1.0, "NOVEL_PROBABLE": 0.75, "UNRESOLVED": 0.5, "UNCONFIRMED": 0.25,
        "KNOWN": 0.1, "KNOWN_FRAGMENT": 0.1, "ARTIFACT": 0.0, "REFERENCE_BIAS": 0.0}
# risk-coverage: PanIsoGuard holds some isoforms (UNRESOLVED / UNCONFIRMED / the KNOWN pass-through). A decision is
# a call of genuine (NOVEL_CONFIRMED / NOVEL_PROBABLE / REFERENCE_BIAS) or of false (ARTIFACT); coverage is the
# share of isoforms decided, selective risk the share of decisions that are wrong.
POSITIVE = {"NOVEL_CONFIRMED", "NOVEL_PROBABLE", "REFERENCE_BIAS"}
DECISIVE = POSITIVE | {"ARTIFACT"}
# SQANTI3 categories scored apart: an ISM is a known fragment when reads carry it whole (not a decision); a NIC or NNC
# isoform has a novel junction or a novel combination of known ones
GROUPS = (("ISM", {"incomplete-splice_match"}), ("NIC+NNC", {"novel_in_catalog", "novel_not_in_catalog"}))


def table(path):
    it = (l.rstrip('\n').split('\t') for l in open(path))
    hdr = next(it)
    return [dict(zip(hdr, f)) for f in it]


def build_labels(flair_gtf, truth_tsv, cls_tsv):
    """-> (label: isoform -> genuine_novel|false_novel, cat: isoform -> structural_category)."""
    def tid_of(a):
        return a.split('transcript_id "')[1].split('"')[0]
    ex = defaultdict(list); strand = {}; chrom = {}
    for line in open(flair_gtf):
        f = line.rstrip('\n').split('\t')
        if len(f) < 9 or f[2] != 'exon':
            continue
        t = tid_of(f[8]); ex[t].append((int(f[3]), int(f[4]))); strand[t] = f[6]; chrom[t] = f[0]

    def chain_key(t):
        e = sorted(ex[t])
        intr = [(e[i][1] + 1, e[i + 1][0] - 1) for i in range(len(e) - 1)]
        return f"{chrom[t]}|{strand[t]}|" + ",".join(f"{s}-{ee}" for s, ee in intr) if intr else None

    truth = dict(l.rstrip('\n').split('\t') for l in open(truth_tsv))
    cat = {r['isoform']: r['structural_category'] for r in table(cls_tsv)}
    label = {}
    for t in cat:
        ck = chain_key(t) if t in ex else None
        if ck is not None:
            label[t] = truth.get(ck, 'false_novel')
    return {t: l for t, l in label.items() if l in ('genuine_novel', 'false_novel')}, cat


def load(kind, path):
    """-> {isoform: (predicted_positive, score)}"""
    out = {}
    if kind in ('pig', 'piglen'):
        for r in table(path):
            c = r['confidence_class']
            pos = c in ("NOVEL_CONFIRMED", "NOVEL_PROBABLE") if kind == 'pig' else c != "ARTIFACT"
            out[r['isoform_id']] = (pos, RANK.get(c, 0.0))
    elif kind in ('rules', 'ml'):
        for r in table(path):
            pos = r['filter_result'] == 'Isoform'
            ml = kind == 'ml' and r['POS_MLprob'] != 'NA'  # NA only on mono-exonic (unlabelled)
            out[r['isoform']] = (pos, float(r['POS_MLprob']) if ml else float(pos))
    elif kind in ('mincov', 'srcount'):
        for r in table(path):
            c = float(r['min_cov']) if r['min_cov'] not in ('NA', '') else 0.0
            out[r['isoform']] = (c >= 3, c if kind == 'srcount' else float(c >= 3))
    else:
        sys.exit(f"unknown kind {kind}")
    return out


def pig_decisions(path, ids):
    """-> {isoform: called genuine?} over the isoforms PanIsoGuard decides."""
    cls = {r["isoform_id"]: r["confidence_class"] for r in table(path)}
    return {t: cls[t] in POSITIVE for t in ids if cls[t] in DECISIVE}


def risk(dec, sample, label):
    """Share of the decisions that are wrong, over a list of isoforms (a resample may repeat one)."""
    d = [t for t in sample if t in dec]
    return sum(dec[t] != (label[t] == "genuine_novel") for t in d) / len(d) if d else float("nan")


def point(dec, ids, label):
    wrong = sum(pos != (label[t] == "genuine_novel") for t, pos in dec.items())
    return {"decided": len(dec), "wrong": wrong, "coverage": round(len(dec) / len(ids), 3), "selective_risk": round(wrong / len(dec), 3) if dec else None}


def band(score, ids, reject_le, accept_ge):
    """A count rule that may hold: genuine at or above one threshold, false at or below a lower one (None: it never
    rejects), held between. -> {isoform: called genuine?}"""
    dec = {t: True for t in ids if score[t] >= accept_ge}
    if reject_le is not None: dec.update({t: False for t in ids if score[t] <= reject_le})
    return dec


def hold_frontier(score, ids, label):
    """Every pair of thresholds of `band`, reduced to the pairs no other pair beats on both the share decided and
    the share of decisions that are wrong; by rising share. The thresholds are chosen on the truth, so this is the
    best a count that may hold can do, not a rule anyone could have fixed beforehand."""
    vals = sorted({score[t] for t in ids}); n = len(ids)
    acc, rej = {}, {None: (0, 0)}
    for v in vals:
        a = [t for t in ids if score[t] >= v]; acc[v] = (len(a), sum(label[t] != "genuine_novel" for t in a))
        r = [t for t in ids if score[t] <= v]; rej[v] = (len(r), sum(label[t] == "genuine_novel" for t in r))
    bands = [(acc[hi][0] + rej[lo][0], acc[hi][1] + rej[lo][1], lo, hi) for hi in vals for lo in [None] + [v for v in vals if v < hi]]
    out, best = [], None
    for d, w, lo, hi in sorted(bands, key=lambda b: (-b[0], b[1] / b[0])):
        if best is None or w / d < best:
            best = w / d; out.append({"reject_le": lo, "accept_ge": hi, "decided": d, "wrong": w, "coverage": round(d / n, 3), "selective_risk": round(w / d, 3)})
    return out[::-1]


def at_share(frontier, n, share):
    """The pair of thresholds that is wrong least among those deciding at least `share` of the isoforms."""
    return next(b for b in frontier if b["decided"] / n >= share)


def metrics(pred, ids, label):
    y = [label[t] == 'genuine_novel' for t in ids]
    p = [pred[t][0] for t in ids]; s = [pred[t][1] for t in ids]
    tp = sum(a and b for a, b in zip(y, p)); fp = sum(b and not a for a, b in zip(y, p))
    fn = sum(a and not b for a, b in zip(y, p)); tn = sum(not a and not b for a, b in zip(y, p))
    div = lambda a, b: a / b if b else float('nan')
    prec, rec = div(tp, tp + fp), div(tp, tp + fn)
    auprc = average_precision_score(y, s) if 0 < sum(y) < len(y) else float('nan')
    return dict(n=len(ids), pos=sum(y), tp=tp, fp=fp, prec=prec, rec=rec, spec=div(tn, tn + fp),
                f1=div(2 * prec * rec, prec + rec), auprc=auprc)


def main():
    flair_gtf, truth_tsv, cls_tsv = sys.argv[1:4]
    methods = [a.split('=', 1) for a in sys.argv[4:]]
    label, cat = build_labels(flair_gtf, truth_tsv, cls_tsv)
    preds = {name: load(*spec.split(':', 1)) for name, spec in methods}
    for name, pred in preds.items():
        missing = set(label) - set(pred)
        if missing:
            sys.exit(f"{name}: {len(missing)} labelled isoforms missing from output")

    strata = [("non-FSM (novel candidates)", [t for t in label if cat[t] != 'full-splice_match'])]
    for c in sorted({cat[t] for t in label}):
        strata.append((c, [t for t in label if cat[t] == c]))

    cols = ["prec", "rec", "spec", "f1", "auprc"]
    for title, ids in strata:
        m0 = metrics(next(iter(preds.values())), ids, label)
        print(f"\n=== {title}: n={m0['n']} genuine={m0['pos']} false={m0['n'] - m0['pos']} ===")
        print("method".ljust(16) + "".join(c.rjust(8) for c in ["TP", "FP"] + cols))
        for name, pred in preds.items():
            m = metrics(pred, ids, label)
            print(name.ljust(16) + f"{m['tp']:8d}{m['fp']:8d}" + "".join(f"{m[c]:8.3f}" for c in cols))


if __name__ == "__main__":
    main()
