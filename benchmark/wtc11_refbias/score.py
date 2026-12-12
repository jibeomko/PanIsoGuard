#!/usr/bin/env python3
"""WTC-11 with its own genotypes: what the variant axis does, per platform and short-read setting.

Compares each run with the genotypes (wtc11_refbias/<p>_<s>) to the run without them that
lrgasp_wtc11 wrote (<p>/adj_<s>), on the same isoforms. Reports the verdicts that move, the
junctions the genotypes explain and how, the phase of the junction reads at the explained
junctions, the explained junctions both platforms observe, the short-read junctions at them, the
LRGASP validation targets, and the control run with another person's genotypes.

Usage: score.py --work $BENCH/pig_lrgasp [--bcftools PATH] [--emit-metrics m.json]
"""
import argparse, collections, csv, datetime, json, os, subprocess

RUNS = [(p, s) for p in ("pb", "ont") for s in ("nosr", "sr")]


def table(path):
    return list(csv.DictReader(open(path), delimiter="\t"))


def provenance(path):
    return dict(l.rstrip("\n").split("\t", 1)[:2] for l in open(path) if "\t" in l and not l.startswith("#"))


def jkey(r):
    return (r["chrom"], r["start"], r["end"], r["strand"])


def explained(junctions):
    return {jkey(r): r for r in junctions if r["reference_bias"] != "-"}


def wtc11_deletion(bcftools, vcf, k, end="."):
    """A deletion of the junction's length (within 5 bp) that the WTC-11 file calls near the junction, with its FILTER.
    end is %INFO/END for a file of symbolic <DEL> records."""
    chrom, s, e = k[0], int(k[1]), int(k[2]); n = e - s + 1
    out = subprocess.run([bcftools, "query", "-r", f"{chrom}:{max(1, s - 60)}-{e + 60}", "-f", f"%POS\t%REF\t%ALT\t%FILTER\t{end}\n", vcf],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        pos, ref, alt, filt, end = line.split("\t")
        for allele in alt.split(","):
            d = int(end) - int(pos) if allele == "<DEL>" and end != "." else (len(ref) - len(allele) if not allele.startswith("<") else 0)
            if d > 0 and abs(d - n) <= 5:
                return filt
    return None


def run_metrics(base, new, junctions, prov):
    b = {r["isoform_id"]: r for r in base}
    moved = collections.Counter()
    for r in new:
        old = b[r["isoform_id"]]["confidence_class"]
        if old != r["confidence_class"]:
            moved[f'{old} -> {r["confidence_class"]} ({r["verdict_reason"]})'] += 1
    rb = [r for r in new if r["confidence_class"] == "REFERENCE_BIAS"]
    ex = explained(junctions)
    m = {
        "isoforms": len(new),
        "classes_without_genotypes": dict(collections.Counter(r["confidence_class"] for r in base).most_common()),
        "classes_with_genotypes": dict(collections.Counter(r["confidence_class"] for r in new).most_common()),
        "verdicts_moved": sum(moved.values()),
        "moves": dict(moved.most_common()),
        "reference_bias_isoforms": len(rb),
        "reference_bias_by_category": dict(collections.Counter(r["structural_category"] for r in rb).most_common()),
        "novel_junctions": sum(1 for r in junctions if r["known"] != "true"),
        "explained_junctions": len(ex),
        "explained_by": dict(collections.Counter(r["reference_bias"] for r in ex.values()).most_common()),
        "explained_variant_phase": dict(collections.Counter(r["variant_phase"] for r in ex.values()).most_common()),
        "explained_read_phase": dict(collections.Counter(r["read_phase"] for r in ex.values()).most_common()),
        "explained_on_both_haplotypes": sum(1 for r in ex.values() if r["canonical_on_haplotypes"] == "1,2"),
        "junction_reads_phased_motif_other": [sum(int(r[f]) for r in ex.values() if r["read_phase"] in ("consistent", "mixed", "contradicted"))
                                              for f in ("read_phase_n_motif", "read_phase_n_other")],
        "vcf_counters": {k: int(v) for k, v in prov.items() if k.startswith("haplotype_vcf_") and v.isdigit()},
    }
    if "sr_n_uniq" in junctions[0] and prov.get("sj_tab", "<none>") != "<none>":
        m["explained_with_short_reads"] = sum(1 for r in ex.values() if r["sr_n_uniq"] not in ("", "0", "NA"))
    return m


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True); ap.add_argument("--emit-metrics")
    ap.add_argument("--bcftools", default=os.path.join(os.environ.get("CONDA", os.path.expanduser("~/miniconda3/envs")), "pigval/bin/bcftools"))
    a = ap.parse_args(); W = a.work; O = f"{W}/wtc11_refbias"
    metrics, ex_by, seen_by, prov = {}, {}, {}, {}
    for p, s in RUNS:
        name = f"{p}_{s}"
        junctions = table(f"{O}/{name}.junctions.tsv"); prov = provenance(f"{O}/{name}.provenance.log")
        metrics[name] = run_metrics(table(f"{W}/{p}/adj_{s}.adjudicated.tsv"), table(f"{O}/{name}.adjudicated.tsv"), junctions, prov)
        t = open(f"{O}/{name}.time").read().split()
        metrics[name]["wall_s"], metrics[name]["peak_gb"] = float(t[0]), round(int(t[2]) / 1e6, 2)
        ex_by[name], seen_by[name] = explained(junctions), {jkey(r) for r in junctions}
        print(f"{name}: {metrics[name]['verdicts_moved']} verdicts moved, {metrics[name]['reference_bias_isoforms']} REFERENCE_BIAS, "
              f"{metrics[name]['explained_junctions']} explained junctions {metrics[name]['explained_by']}, read phase {metrics[name]['explained_read_phase']}")

    # the explained junctions both libraries observe, without short reads
    pb, ont = ex_by["pb_nosr"], ex_by["ont_nosr"]
    both_seen = seen_by["pb_nosr"] & seen_by["ont_nosr"]
    metrics["platforms"] = {
        "explained_pb": len(pb), "explained_ont": len(ont), "explained_both": len(pb.keys() & ont.keys()),
        "explained_pb_seen_by_ont": sum(1 for k in pb if k in both_seen), "explained_ont_seen_by_pb": sum(1 for k in ont if k in both_seen),
        "explained_by_one_of_two_observing": sum(1 for k in (pb.keys() | ont.keys()) & both_seen if (k in pb) != (k in ont)),
    }
    print("platforms:", metrics["platforms"])

    # the LRGASP validation targets a caller reconstructed
    moved = []
    rows = [r for r in table(f"{W}/targets/per_target_verdicts.tsv") if r["status"] == "called" and r["isoforms"]]
    for p, s in RUNS:
        new = {r["isoform_id"]: r for r in table(f"{O}/{p}_{s}.adjudicated.tsv")}
        for r in rows:
            if r["platform"] == p and r["short_reads"] == s:
                for i in r["isoforms"].split(";"):
                    if i in new and new[i]["confidence_class"] != r["class"]:
                        moved.append(f'{p}_{s} {r["set"]} {r["target"]} ({r["validation"]}): {r["class"]} -> {new[i]["confidence_class"]}')
    metrics["validation_targets"] = {"called_rows": len(rows), "moved": moved}
    print("validation targets:", metrics["validation_targets"])

    # control: the same run with another person's genotypes (HG00621, assembly calls)
    if os.path.exists(f"{O}/control_pb_nosr.junctions.tsv"):
        c = explained(table(f"{O}/control_pb_nosr.junctions.tsv")); w = pb
        ca = table(f"{O}/control_pb_nosr.adjudicated.tsv")
        only = {k: c[k] for k in c.keys() - w.keys()}
        calls = collections.Counter()
        for k, r in only.items():   # does WTC-11's own call set carry the deletion that explains it for HG00621?
            if r["reference_bias"] == "haplotype_deletion":
                small = wtc11_deletion(a.bcftools, f"{W}/genome/phased_variants.vcf.gz", k)
                large = wtc11_deletion(a.bcftools, f"{W}/genome/dels.vcf.gz", k, "%INFO/END")
                calls["small-variant file, " + small if small else ("deletion file (Long Ranger), " + large if large else "no WTC-11 call")] += 1
        metrics["control_pb_nosr"] = {
            "genotypes": "; ".join("/".join(l.split("\t")[1].strip().split("/")[-2:])
                                   for l in open(f"{O}/control_pb_nosr.provenance.log") if l.startswith("haplotype_vcf\t")),
            "explained_junctions": len(c), "explained_by": dict(collections.Counter(r["reference_bias"] for r in c.values()).most_common()),
            "also_explained_by_wtc11": len(c.keys() & w.keys()),
            "same_reason_where_both": sum(1 for k in c.keys() & w.keys() if c[k]["reference_bias"] == w[k]["reference_bias"]),
            "explained_by_wtc11_only": len(w.keys() - c.keys()),
            "wtc11_only_by": dict(collections.Counter(w[k]["reference_bias"] for k in w.keys() - c.keys()).most_common()),
            "explained_by_control_only": len(only), "control_only_by": dict(collections.Counter(r["reference_bias"] for r in only.values()).most_common()),
            "control_only_deletions_in_wtc11_calls": dict(calls.most_common()),
            "reference_bias_isoforms": sum(1 for r in ca if r["confidence_class"] == "REFERENCE_BIAS"),
        }
        print("control:", metrics["control_pb_nosr"])

    if a.emit_metrics:
        pv = provenance(f"{O}/pb_nosr.provenance.log")
        env = {"protocol": "wtc11_refbias", "scope": "lrgasp_wtc11_ipsc_pacbio_ont_illumina_with_allen_linkedread_genotypes", "status": "tracked",
               "tool_version": pv.get("tool_version"), "ruleset_version": pv.get("ruleset_version"),
               "generated_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), "source": None,
               "data_provenance": "real public LRGASP WTC11 (WTC-11 iPSC; ENCODE PacBio cDNA ENCSR507JOF, ONT cDNA ENCSR539ZXJ, Illumina "
                                  "ENCSR673UKZ) as aligned, called (IsoQuant 3.13), classified (SQANTI3 6.0.1, GENCODE v49) and adjudicated "
                                  "without genotypes by benchmark/lrgasp_wtc11; genotypes of the same line from the Allen Institute for Cell "
                                  "Science (10x linked-read WGS, Long Ranger 2.2.2 with GATK 4.0.3, phased, FILTER PASS: 4,611,422 records); "
                                  "control genotypes HG00621 (HPRC R2 assembly calls, refbias_3way C_vcf). No private data.",
               "command": "bash benchmark/wtc11_refbias/run.sh all; benchmark/wtc11_refbias/score.py --work $BENCH/pig_lrgasp --emit-metrics ...",
               "metrics": metrics,
               "notes": "No junction-level truth: the personal-genome alignment arms of refbias_3way were not run. The checks that do not "
                        "come from the rule are the phase of the junction reads (read_phase), the second library and the short reads."}
        json.dump(env, open(a.emit_metrics, "w"), indent=2); open(a.emit_metrics, "a").write("\n")


if __name__ == "__main__":
    main()
