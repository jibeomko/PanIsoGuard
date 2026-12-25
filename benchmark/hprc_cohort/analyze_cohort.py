#!/usr/bin/env python3
"""Aggregate multi-ancestry reference-bias metrics and build the recurrent junction atlas.

Reads completed samples from `$BENCH/pig_<sample_lower>` (works on any subset of completed samples
during an ongoing batch run, as well as the finished 50-sample cohort) and produces:
  1. Per-individual summary (`per_sample_summary.tsv`): full-depth and 10 M depth-matched rates of
     reference-bias junctions (`created`, `deleted`, `unspliced`) and isoforms, SQANTI3 filter
     discard rate, circularity firewall check, phasing method, library quality, achieved depth, and heterozygous `read_phase` consistency.
  2. Superpopulation summary (`superpop_summary.tsv`): median & IQR of reference-bias rates per
     10,000 novel junctions across `AFR, AMR, EAS, EUR, SAS` (full-depth and 10 M depth-matched).
  3. Out-of-sample pangenome + short-read WGS complementation (`pangenome_complement.tsv`):
     recovery of assembly-explained deletions (`< 50 bp` vs `>= 50 bp`) by 1000G short-read VCF
     alone versus `1000G VCF + HPRC v1.1 population deletions` across the 47 out-of-v1 samples.
  4. Matched MAGE Illumina short-read RNA-seq audit (`mage_short_read_audit.tsv`): share of
     reference-bias isoforms called `ARTIFACT` when only GRCh38-aligned short reads are supplied.
  5. Recurrent human reference-bias splice & pseudo-intron atlas (`atlas_junctions.tsv`):
     every novel junction attributed to the personal genome across evaluated individuals, with the
     number of individuals whose RNA showed it (not the number who carry the allele), mechanism breakdown, superpopulation distribution, and GENCODE gene overlap.
  6. Precision and recall per mechanism against the personal assembly (`b2_calibration.tsv`), for the
     samples with an Arm B2, each call set on its own row, with the definitions of
     ../refbias_3way/score.py; `--check ENVELOPE` compares them with that protocol's tracked numbers.
  7. The same Illumina reads on GRCh38 and on the person's haplotypes (`realign_recovery.tsv`, from
     personal_star.py): junctions supported, gained and lost by group, per sample and pooled.
  8. JSON summary (`summary_metrics.json`) for manuscript tables and figures.

Coordinates: the tool's junction table is 1-based inclusive; everything here is 0-based half-open.
"""
import argparse, collections, csv, json, os, statistics, sys


def load_sqanti_filter(path: str) -> dict:
    """Return isoform_id -> 'Isoform' | 'Artifact' from SQANTI3 rules filter output."""
    if not os.path.exists(path):
        return {}
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            iso = r.get("isoform") or r.get("associated_transcript") or ""
            res = r.get("filter_result", "")
            if iso and res:
                out[iso] = res
    return out


def library_quality(c: str, classification: str) -> dict:
    """What else differs between libraries: FSM share of the isoforms, spliced share of the reads, achieved depth."""
    out = dict.fromkeys(("fsm_share", "mono_exonic_read_share", "introns_per_read", "flnc_total", "sub10m_primary_aligned"), "NA")
    if os.path.exists(classification):
        with open(classification) as f:
            cat = collections.Counter(r["structural_category"] for r in csv.DictReader(f, delimiter="\t"))
        out["fsm_share"] = f"{cat['full-splice_match'] / sum(cat.values()):.4f}"
    if os.path.exists(os.path.join(c, "library_qc.tsv")):
        with open(os.path.join(c, "library_qc.tsv")) as f:
            r = next(csv.DictReader(f, delimiter="\t"))
        out["mono_exonic_read_share"], out["introns_per_read"] = r["mono_exonic_share"], r["introns_per_read"]
    if os.path.exists(os.path.join(c, "sub10m", "depth.json")):
        with open(os.path.join(c, "sub10m", "depth.json")) as f:
            r = json.load(f)
        out["flnc_total"], out["sub10m_primary_aligned"] = r["flnc_total"], r["primary_aligned"]
    return out


def summarize_adjudicated(adj_tsv: str, sq_filter: dict) -> dict:
    counts = collections.Counter()
    rb_reasons = collections.Counter()
    rb_sq_discarded = 0
    rb_isoforms = set()
    with open(adj_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            cat = r["structural_category"]
            if cat in ("novel_in_catalog", "novel_not_in_catalog"):
                counts["nic_nnc_total"] += 1
            cls = r["confidence_class"]
            counts[f"class_{cls}"] += 1
            if cls == "REFERENCE_BIAS":
                rb_isoforms.add(r["isoform_id"])
                rb_reasons[r["verdict_reason"]] += 1
                if sq_filter.get(r["isoform_id"]) == "Artifact":
                    rb_sq_discarded += 1
    return {
        "nic_nnc_total": counts["nic_nnc_total"],
        "rb_isoforms": counts["class_REFERENCE_BIAS"],
        "rb_isoforms_set": rb_isoforms,
        "rb_sq_discarded": rb_sq_discarded,
        "rb_by_reason": dict(rb_reasons),
        "unresolved": counts["class_UNRESOLVED"],
        "artifact": counts["class_ARTIFACT"],
        "probable": counts["class_NOVEL_PROBABLE"],
        "confirmed": counts["class_NOVEL_CONFIRMED"],
    }


RECOVERY = ("n", "supported_grch38", "supported_own_genome", "gained", "lost")   # columns of realign_recovery.tsv
KINDS = ("created", "deleted", "unspliced")   # the ways the variant axis explains a junction


def summarize_junctions(jx_tsv: str) -> dict:
    novel = set()   # intervals: one written on both strands counts once, as in ../refbias_3way/score.py
    contradicted_keys = set()   # a variant explains them, the junction reads come from the other haplotype
    explained = {}
    phase = collections.Counter()
    with open(jx_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["known"] != "false":
                continue
            key = (r["chrom"], int(r["start"]) - 1, int(r["end"]), r["strand"])
            novel.add(key[:3])
            var = r["variant"]
            pan = r["pangenome_supported"] == "true"
            rp = r.get("read_phase", "NA")
            if var in KINDS and rp in ("consistent", "contradicted", "mixed"):
                phase[f"{var}_{rp}"] += 1
                phase[f"all_{rp}"] += 1
            if var in KINDS and rp == "contradicted":
                contradicted_keys.add(key)
            is_var_exp = var in KINDS and rp != "contradicted"
            if is_var_exp or pan:
                mech = var if is_var_exp else "pangenome"
                explained[key] = {
                    "mech": mech,
                    "ref_motif": r["ref_motif"],
                    "hap_motifs": r["hap_motifs"],
                    "read_phase": rp,
                    "n_motif_reads": r.get("read_phase_n_motif", "NA"),
                    "n_other_reads": r.get("read_phase_n_other", "NA"),
                    "bam_n_spanning": r.get("bam_n_spanning", "NA"),
                }
    by_mech = collections.Counter(v["mech"] for v in explained.values())
    return {
        "n_novel": len(novel),
        "n_explained": len(explained),
        "created": by_mech["created"],
        "deleted": by_mech["deleted"],
        "unspliced": by_mech["unspliced"],
        "pangenome": by_mech["pangenome"],
        "phase": dict(phase),
        "explained_map": explained,
        "contradicted": contradicted_keys,
    }


def load_b2_truth(path: str) -> tuple:
    """(T_created, T_unspliced, T) of junction_classes.tsv, as score.py defines them: keys (chrom, start0, end)."""
    created, unspliced, shifted = set(), set(), set()
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            k = (r["chrom"], int(r["start0"]), int(r["end"]))
            if r["label"] == "same-canonical" and r["canonical_A"] != "True":
                created.add(k)
            elif r["label"] == "unspliced":
                unspliced.add(k)
            elif r["label"] == "shifted-known":
                shifted.add(k)
    return created, unspliced, created | unspliced | shifted


def calibrate(jx: dict, truth: tuple) -> list:
    """[(mechanism, called, confirmed, truth, found)]: precision = confirmed / called, recall = found / truth.
    A read-fit call is confirmed by any class of the truth (a shifted-known junction is not spliced there either);
    its recall, like that of `deleted`, is over the junctions unspliced on the assembly."""
    t_created, t_unspliced, t_all = truth
    called = {m: {k[:3] for k, v in jx["explained_map"].items() if v["mech"] == m} for m in KINDS + ("pangenome",)}
    every = set().union(*called.values())
    no_intron = called["deleted"] | called["unspliced"] | called["pangenome"]
    rows = [("created", called["created"], t_created, t_created), ("deleted", called["deleted"], t_unspliced, t_unspliced),
            ("unspliced", called["unspliced"], t_all, t_unspliced)]
    if called["pangenome"]:
        rows.append(("pangenome", called["pangenome"], t_unspliced, t_unspliced))
    rows += [("deleted_or_unspliced", no_intron, t_all, t_unspliced), ("all", every, t_all, t_all)]
    return [(m, len(c), len(c & ok), len(t), len(c & t)) for m, c, ok, t in rows]


def check_against(envelope: str, rows: list, samples: list) -> int:
    """Compare with the tracked refbias_3way envelope; returns the number of differences."""
    env = json.load(open(envelope))["metrics"]["samples"]
    got = {(r["sample_id"], r["call_set"], r["mechanism"]): r for r in rows}
    n = bad = 0

    def same(what, a, b):
        nonlocal n, bad
        n += 1
        if a != b:
            bad += 1
            print(f"DIFFERENT {what}: here {a}, envelope {b}", file=sys.stderr)

    by_id = {s["sample_id"]: s for s in samples}
    for sid, e in env.items():
        if sid not in by_id:
            continue
        s, top = by_id[sid], e["vcf_route"]
        same(f"{sid} novel junctions", s["novel_junctions_full"], e["n_novel_junctions_A"])
        same(f"{sid} explained", s["explained_full"], top["V_rule"])
        same(f"{sid} isoforms", s["rb_isoforms_full"], top["rescued_isoforms"])
        same(f"{sid} discarded by SQANTI3", s["sqanti3_discarded_full"], sum(d.get("Artifact", 0) for d in top["rescued_sqanti3_rules"].values()))
        for p in ("consistent", "mixed", "contradicted"):
            same(f"{sid} read phase {p}", s[f"phase_{p}"], sum(d.get(p, 0) for d in top["read_phase"].values()))
        runs = {"assembly_vcf": e["arms"]["B2"]["vcf_route"]}
        for name, c in e.get("call_sets", {}).items():
            if name.endswith("_phased") or name == "phased":
                runs["1000G_vcf"] = c["arms"]["B2"]
        for cs, v in runs.items():
            g = lambda m, col: got[(sid, cs, m)][col]
            for col, k in (("called", "V_rule"), ("confirmed", "V_rule_and_T")):
                same(f"{sid} {cs} all {col}", g("all", col), v[k])
            same(f"{sid} {cs} recall", round(g("all", "found") / g("all", "truth"), 6), round(v["sensitivity"], 6))
            for m, k, ok, sens in (("created", "created", "in_T_snv_class", "sensitivity_snv_class"),
                                   ("deleted", "deleted", "unspliced", "sensitivity_unspliced"), ("unspliced", "read_fit", "in_T", "sensitivity_unspliced")):
                same(f"{sid} {cs} {m} called", g(m, "called"), v[k]["n"])
                same(f"{sid} {cs} {m} confirmed", g(m, "confirmed"), v[k][ok])
                same(f"{sid} {cs} {m} recall", round(g(m, "found") / g(m, "truth"), 6), round(v[k][sens], 6))
    print(f"check against {envelope}: {n} numbers compared, {bad} different", file=sys.stderr)
    return bad if n else 1


def load_gene_intervals(ref_gtf: str) -> dict:
    by_chrom = collections.defaultdict(list)
    if not ref_gtf or not os.path.exists(ref_gtf):
        return by_chrom
    with open(ref_gtf) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) > 8 and p[2] == "gene":
                gname = p[8].split('gene_name "')[1].split('"')[0] if 'gene_name "' in p[8] else ""
                by_chrom[p[0]].append((int(p[3]) - 1, int(p[4]), p[6], gname))
    for c in by_chrom:
        by_chrom[c].sort()
    return by_chrom


def lookup_gene(genes_by_chrom: dict, chrom: str, start: int, end: int, strand: str) -> str:
    hits = []
    for g0, g1, gs, gname in genes_by_chrom.get(chrom, ()):
        if g0 >= end:
            break
        if g1 > start and (gs == strand or strand == ".") and gname:
            hits.append(gname)
    return ",".join(sorted(set(hits))) if hits else "-"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--bench", required=True)
    ap.add_argument("--ref-gtf", default="")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--check", default="", help="tracked refbias_3way metrics.json; exit 1 when a shared number differs")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    manifest = list(csv.DictReader(open(args.manifest), delimiter="\t"))
    genes_by_chrom = load_gene_intervals(args.ref_gtf)

    sample_rows = []
    atlas = collections.defaultdict(lambda: {
        "people": [], "superpops": collections.Counter(), "mechs": collections.Counter(),
        "ref_motif": "-", "phase_consistent": 0,
    })
    pangenome_rows = []
    mage_rows = []
    b2_rows = []
    realign_rows = []
    contradicted_in = collections.Counter()

    for m in manifest:
        sid = m["sample_id"]; slc = sid.lower(); spop = m["superpop"]; pop = m["pop"]
        d = os.path.join(args.bench, f"pig_{slc}")
        w = os.path.join(d, "refbias_3way")
        c = os.path.join(d, "cohort_runs")
        asm_adj = os.path.join(w, "armC_vcf", "wgs.adjudicated.tsv")
        asm_jx = os.path.join(w, "armC_vcf", "wgs.junctions.tsv")
        if not (os.path.exists(asm_adj) and os.path.exists(asm_jx)):
            continue

        sq_filt = load_sqanti_filter(os.path.join(w, "armA", "sq", "rules", "rules_RulesFilter_classification.txt"))
        s_adj = summarize_adjudicated(asm_adj, sq_filt)
        s_jx = summarize_junctions(asm_jx)

        # Firewall check if present (either cohort_runs/c_asm_firewall or armC/unk)
        fw_adj = os.path.join(c, "c_asm_firewall.adjudicated.tsv")
        fw_rb = summarize_adjudicated(fw_adj, {})["rb_isoforms"] if os.path.exists(fw_adj) else "NA"

        # 10M depth-matched arm if present
        sub_jx_path = os.path.join(c, "sub10m", "c_sub10m_asm_vcf.junctions.tsv")
        sub_adj_path = os.path.join(c, "sub10m", "c_sub10m_asm_vcf.adjudicated.tsv")
        sub_jx = summarize_junctions(sub_jx_path) if os.path.exists(sub_jx_path) else None
        sub_adj = summarize_adjudicated(sub_adj_path, {}) if os.path.exists(sub_adj_path) else None

        # 1000 Genomes arm
        kgp_jx_path = os.path.join(w, "armC_1kgp", "phased.junctions.tsv")
        kgp_jx = summarize_junctions(kgp_jx_path) if os.path.exists(kgp_jx_path) else None

        # Record into recurrent atlas
        for key, info in s_jx["explained_map"].items():
            ent = atlas[key]
            ent["people"].append(sid)
            ent["superpops"][spop] += 1
            ent["mechs"][info["mech"]] += 1
            if info["ref_motif"] != "NA":
                ent["ref_motif"] = info["ref_motif"]
            if info["read_phase"] == "consistent":
                ent["phase_consistent"] += 1
        contradicted_in.update(s_jx["contradicted"])   # not counted; reported on the row when it is explained in others

        # Per-mechanism precision and recall against the personal assembly
        b2_path = os.path.join(w, "armB2", "junction_classes.tsv")
        if os.path.exists(b2_path):
            truth = load_b2_truth(b2_path)
            for name, path in (("assembly_vcf", asm_jx), ("1000G_vcf", kgp_jx_path),
                               ("1000G_vcf+pangenome", os.path.join(c, "c_1kgp_pangenome.junctions.tsv"))):
                if os.path.exists(path):
                    for mech, called, ok, t, found in calibrate(summarize_junctions(path), truth):
                        b2_rows.append({"sample_id": sid, "superpop": spop, "phasing": m["phasing"], "call_set": name, "mechanism": mech,
                                        "called": called, "confirmed": ok, "truth": t, "found": found})

        # Out-of-sample pangenome + 1000G comparison
        pan_jx_path = os.path.join(c, "c_1kgp_pangenome.junctions.tsv")
        if m["in_hprc_v1"] == "false" and kgp_jx is not None and os.path.exists(pan_jx_path):
            pan_jx = summarize_junctions(pan_jx_path)
            asm_del_ge50 = {k for k, v in s_jx["explained_map"].items() if v["mech"] in ("deleted", "unspliced") and (k[2] - k[1]) >= 50}
            asm_del_lt50 = {k for k, v in s_jx["explained_map"].items() if v["mech"] in ("deleted", "unspliced") and (k[2] - k[1]) < 50}
            kgp_set = set(kgp_jx["explained_map"])
            pan_set = set(pan_jx["explained_map"])
            pangenome_rows.append({
                "sample_id": sid, "superpop": spop, "pop": pop,
                "asm_del_lt50": len(asm_del_lt50),
                "found_1kgp_lt50": len(asm_del_lt50 & kgp_set),
                "found_1kgp_plus_pan_lt50": len(asm_del_lt50 & pan_set),
                "asm_del_ge50": len(asm_del_ge50),
                "found_1kgp_ge50": len(asm_del_ge50 & kgp_set),
                "found_1kgp_plus_pan_ge50": len(asm_del_ge50 & pan_set),
                "extra_pan_outside_asm": len(pan_set - set(s_jx["explained_map"])),
            })

        # Personal-genome realignment of the same short reads
        re_path = os.path.join(c, "realign", "metrics.json")
        if os.path.exists(re_path):
            with open(re_path) as f:
                e = json.load(f)
            for group, by in e["groups"].items():
                for support, x in by.items():
                    realign_rows.append({"sample_id": sid, "superpop": spop, "group": group, "support": support, **{k: x[k] for k in RECOVERY}})
            for support, x in e["created_heterozygous"].items():   # the carrying haplotype against the other one
                realign_rows.append({"sample_id": sid, "superpop": spop, "group": "created_het_carrier_vs_other", "support": support, "n": x["n"],
                                     "supported_grch38": x["supported_on_the_other"], "supported_own_genome": x["supported_on_its_haplotype"],
                                     "gained": "NA", "lost": "NA"})

        # MAGE short-read audit
        mage_nohap = os.path.join(c, "c_mage_nohap.adjudicated.tsv")
        mage_asm = os.path.join(c, "c_mage_asm_vcf.adjudicated.tsv")
        if os.path.exists(mage_nohap) and os.path.exists(mage_asm):
            rb_set = summarize_adjudicated(mage_asm, {})["rb_isoforms_set"]
            nohap_classes = collections.Counter()
            with open(mage_nohap) as f:
                for r in csv.DictReader(f, delimiter="\t"):
                    if r["isoform_id"] in rb_set:
                        nohap_classes[r["confidence_class"]] += 1
            mage_rows.append({
                "sample_id": sid, "superpop": spop, "pop": pop,
                "rb_isoforms_with_genotypes": len(rb_set),
                "called_artifact_by_short_reads_alone": nohap_classes["ARTIFACT"],
                "held_by_short_reads_alone": nohap_classes["UNCONFIRMED"] + nohap_classes["UNRESOLVED"],
                "confirmed_or_probable_by_short_reads_alone": nohap_classes["NOVEL_CONFIRMED"] + nohap_classes["NOVEL_PROBABLE"],
            })

        rate_full = 10000.0 * s_jx["n_explained"] / s_jx["n_novel"] if s_jx["n_novel"] else 0.0
        rate_10m = (10000.0 * sub_jx["n_explained"] / sub_jx["n_novel"]) if (sub_jx and sub_jx["n_novel"]) else None
        sample_rows.append({
            "sample_id": sid, "superpop": spop, "pop": pop, "sex": m["sex"], "tier": m["tier"], "phasing": m["phasing"],
            **library_quality(c, os.path.join(w, "armA", "sq", "iq_classification.txt")),
            "novel_junctions_full": s_jx["n_novel"],
            "explained_full": s_jx["n_explained"],
            "created_full": s_jx["created"],
            "deleted_full": s_jx["deleted"],
            "unspliced_full": s_jx["unspliced"],
            "rate_per_10k_full": f"{rate_full:.1f}",
            "rb_isoforms_full": s_adj["rb_isoforms"],
            "sqanti3_discarded_full": s_adj["rb_sq_discarded"],
            "firewall_rb_isoforms": fw_rb,
            "phase_consistent": s_jx["phase"].get("all_consistent", 0),
            "phase_mixed": s_jx["phase"].get("all_mixed", 0),
            "phase_contradicted": s_jx["phase"].get("all_contradicted", 0),
            "explained_1kgp": kgp_jx["n_explained"] if kgp_jx else "NA",
            "novel_junctions_10m": sub_jx["n_novel"] if sub_jx else "NA",
            "explained_10m": sub_jx["n_explained"] if sub_jx else "NA",
            "created_10m": sub_jx["created"] if sub_jx else "NA",
            "deleted_plus_unspliced_10m": (sub_jx["deleted"] + sub_jx["unspliced"]) if sub_jx else "NA",
            "rate_per_10k_10m": f"{rate_10m:.1f}" if rate_10m is not None else "NA",
            "rb_isoforms_10m": sub_adj["rb_isoforms"] if sub_adj else "NA",
        })

    def write_tsv(name: str, rows: list) -> None:
        if not rows:
            return
        p = os.path.join(args.out_dir, name)
        with open(p, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)

    write_tsv("per_sample_summary.tsv", sample_rows)
    write_tsv("pangenome_complement.tsv", pangenome_rows)
    write_tsv("mage_short_read_audit.tsv", mage_rows)
    pooled = collections.OrderedDict()
    for r in b2_rows:
        p = pooled.setdefault((r["call_set"], r["mechanism"]), collections.Counter())
        p["n"] += 1
        p.update({x: r[x] for x in ("called", "confirmed", "truth", "found")})
    b2_rows += [{"sample_id": f"pooled_{p['n']}", "superpop": "-", "phasing": "-", "call_set": cs, "mechanism": mech,
                 **{x: p[x] for x in ("called", "confirmed", "truth", "found")}} for (cs, mech), p in pooled.items()]
    for r in b2_rows:
        r["precision"] = f"{r['confirmed'] / r['called']:.4f}" if r["called"] else "NA"
        r["recall"] = f"{r['found'] / r['truth']:.4f}" if r["truth"] else "NA"
    write_tsv("b2_calibration.tsv", b2_rows)
    total = collections.OrderedDict()
    for r in realign_rows:
        p = total.setdefault((r["group"], r["support"]), collections.Counter())
        p["samples"] += 1
        p.update({k: r[k] for k in RECOVERY if r[k] != "NA"})
    realign_rows += [{"sample_id": f"pooled_{p['samples']}", "superpop": "-", "group": g, "support": s,
                      **{k: "NA" if g == "created_het_carrier_vs_other" and k in ("gained", "lost") else p[k] for k in RECOVERY}}
                     for (g, s), p in total.items()]
    write_tsv("realign_recovery.tsv", realign_rows)

    # Superpopulation table
    spop_rows = []
    for sp in ("AFR", "AMR", "EAS", "EUR", "SAS"):
        sub = [r for r in sample_rows if r["superpop"] == sp]
        if not sub:
            continue
        r_full = [float(r["rate_per_10k_full"]) for r in sub]
        r_10m = [float(r["rate_per_10k_10m"]) for r in sub if r["rate_per_10k_10m"] != "NA"]
        spop_rows.append({
            "superpop": sp,
            "n_completed": len(sub),
            "n_hic_phased": sum(r["phasing"] != "trio" for r in sub),
            "median_fsm_share": f"{statistics.median(float(r['fsm_share']) for r in sub if r['fsm_share'] != 'NA'):.4f}",
            "median_explained_full": statistics.median(r["explained_full"] for r in sub),
            "median_created_full": statistics.median(r["created_full"] for r in sub),
            "median_del_unspliced_full": statistics.median(r["deleted_full"] + r["unspliced_full"] for r in sub),
            "median_rate_per_10k_full": f"{statistics.median(r_full):.1f}",
            "median_rate_per_10k_10m": f"{statistics.median(r_10m):.1f}" if r_10m else "NA",
        })
    write_tsv("superpop_summary.tsv", spop_rows)

    # Recurrent reference-bias junction atlas (sorted by number of individuals descending, then coordinate)
    atlas_rows = []
    for (chrom, start, end, strand), ent in sorted(atlas.items(), key=lambda kv: (-len(kv[1]["people"]), kv[0])):
        top_mech = ent["mechs"].most_common(1)[0][0]
        sp_str = ",".join(f"{sp}:{ent['superpops'][sp]}" for sp in ("AFR", "AMR", "EAS", "EUR", "SAS") if ent["superpops"][sp])
        atlas_rows.append({
            "chrom": chrom, "start_0based": start, "end_0based": end, "length_bp": end - start, "strand": strand,
            "gene_name": lookup_gene(genes_by_chrom, chrom, start, end, strand),
            "mechanism": top_mech, "ref_motif": ent["ref_motif"],
            "n_individuals": len(ent["people"]),
            "superpop_counts": sp_str,
            "phase_consistent_individuals": ent["phase_consistent"],
            "phase_contradicted_individuals": contradicted_in[(chrom, start, end, strand)],
            "individuals": ",".join(sorted(ent["people"])),
        })
    write_tsv("atlas_junctions.tsv", atlas_rows)

    summary = {
        "n_completed_samples": len(sample_rows),
        "n_unique_reference_bias_junctions": len(atlas_rows),
        "n_recurrent_ge2_individuals": sum(r["n_individuals"] >= 2 for r in atlas_rows),
        "total_phase_consistent": sum(r["phase_consistent"] for r in sample_rows),
        "total_phase_contradicted": sum(r["phase_contradicted"] for r in sample_rows),
        "n_pangenome_complement_samples": len(pangenome_rows),
        "n_mage_audit_samples": len(mage_rows),
        "n_realigned_samples": sum(r["group"] == "created" and r["support"] == "sj" and not r["sample_id"].startswith("pooled_") for r in realign_rows),
        "superpopulations": spop_rows,
        "b2_calibration_pooled": [r for r in b2_rows if r["sample_id"].startswith("pooled_")],
    }
    with open(os.path.join(args.out_dir, "summary_metrics.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))
    if args.check and check_against(args.check, b2_rows, sample_rows):
        sys.exit(1)


if __name__ == "__main__":
    main()
