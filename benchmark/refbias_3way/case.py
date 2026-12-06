#!/usr/bin/env python3
"""One reference-bias junction followed through every individual of the benchmark.

For a junction that a variant at one of its splice sites makes canonical: the variant in the
1000 Genomes panel (allele frequencies, each individual's genotype); the reads that use the
junction on GRCh38 next to the other introns that share its other splice site; the haplotype of
those reads and the variant call, as the tool's junction table reports them; where the same reads
splice on the person's assembly (arm B2); and what SQANTI3's rules filter and PanIsoGuard say
about the isoforms that carry the junction, with the row of isoform_check.py for each.

For a junction that a deletion of the panel covers (a record that removes 5 bases or more and
overlaps it): the same, with the reads that cross the junction's bases on GRCh38 counted by
whether they have that gap, no gap or another one, the annotated exons that hold those bases,
and the row of sequence_check.py for the junction.

Usage:
  case.py --name HSD17B7 --junction chr1:162806951-162812297 \
      --individual HG03516=WORK,DATA --individual HG02717=WORK,DATA --individual HG00621=WORK,DATA \
      --panel-record site.vcf --panel-columns columns.txt --annotation gencode.v49.annotation.gtf \
      [--rsid rs74116796] [--emit-metrics ../results/refbias_3way/metrics.json]

  WORK            the individual's work directory of run.sh (armA, armB2, armC_vcf, armC_1kgp)
  DATA            the directory with rna.aln.bam, the reads on GRCh38
  --panel-record  the panel's record at the variant: tabix <panel file of the chromosome> chrN:POS-POS
                  (the first line of the file is read)
  --panel-columns the names of that record's columns, one per line (fetch_1kgp.sh leaves them as
                  columns.txt in its working directory)

With --emit-metrics the result goes into the envelope as metrics.cases.<name>.
"""
import argparse, collections, csv, datetime, json, os, re
import pysam


def tsv(path):
    with open(path) as f: return list(csv.DictReader(f, delimiter="\t"))


def introns_at(bam_path, chrom, pos, side):
    """Primary alignments by the intron they have with its `side` ("start" or "end") at pos (1-based)."""
    n = collections.Counter()
    with pysam.AlignmentFile(bam_path) as bam:
        for r in bam.fetch(chrom, pos - 2, pos + 1):
            if r.is_unmapped or r.is_secondary or r.is_supplementary: continue
            p = r.reference_start
            for op, length in r.cigartuples:
                if op == 3 and (p + 1 if side == "start" else p + length) == pos: n[(p + 1, p + length)] += 1
                if op in (0, 2, 3, 7, 8): p += length
    return n


def reads_over(bam_path, chrom, start, end):
    """Primary alignments that cover the interval (1-based) and 10 bases on either side, by what they
    have over it: a gap (N or D) equal to it, another gap of 5 bases or more, or neither."""
    n = collections.Counter()
    with pysam.AlignmentFile(bam_path) as bam:
        for r in bam.fetch(chrom, start - 1, end):
            if r.is_unmapped or r.is_secondary or r.is_supplementary or r.reference_start > start - 11 or r.reference_end < end + 10: continue
            p = r.reference_start; kind = "contiguous"
            for op, length in r.cigartuples:
                if op in (2, 3) and length >= 5 and p < end and p + length >= start:
                    kind = "with_the_gap" if (p + 1, p + length) == (start, end) else "another_gap"
                    if kind == "with_the_gap": break
                if op in (0, 2, 3, 7, 8): p += length
            n[kind] += 1
    return n


def exons_over(gtf, chrom, start, end):
    """Annotated exons that hold the whole interval: the genes, the transcripts, and those with it in their CDS."""
    genes = set(); n = {"exon": set(), "CDS": set()}
    with open(gtf) as f:
        for line in f:
            if not line.startswith(chrom + "\t"): continue
            c = line.split("\t", 9)
            if c[2] in n and int(c[3]) <= start and int(c[4]) >= end:
                n[c[2]].add(re.search(r'transcript_id "([^"]+)"', c[8]).group(1)); genes.add(re.search(r'gene_name "([^"]+)"', c[8]).group(1))
    return {"genes": sorted(genes), "transcripts": len(n["exon"]), "transcripts_coding_there": len(n["CDS"])}


def annotated_introns(gtf, chrom, pos, side):
    """Annotated introns with that splice site, each with the number of transcripts that have it."""
    exons = collections.defaultdict(list)
    with open(gtf) as f:
        for line in f:
            if not line.startswith(chrom + "\t"): continue
            c = line.split("\t", 9)
            if c[2] == "exon": exons[re.search(r'transcript_id "([^"]+)"', c[8]).group(1)].append((int(c[3]), int(c[4])))
    n = collections.Counter()
    for ex in exons.values():
        ex.sort()
        for (_, e1), (s2, _) in zip(ex, ex[1:]):
            if (e1 + 1 if side == "start" else s2 - 1) == pos: n[(e1 + 1, s2 - 1)] += 1
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--name", required=True); ap.add_argument("--junction", required=True, help="chrN:START-END of the intron, 1-based")
    ap.add_argument("--individual", action="append", required=True, help="ID=WORK,DATA")
    ap.add_argument("--panel-record", required=True); ap.add_argument("--panel-columns", required=True)
    ap.add_argument("--annotation"); ap.add_argument("--rsid", help="the variant's dbSNP identifier, recorded as given"); ap.add_argument("--emit-metrics")
    a = ap.parse_args()
    chrom, start, end = re.match(r"(\S+):(\d+)-(\d+)$", a.junction).groups(); start, end = int(start), int(end)

    rec = open(a.panel_record).readline().rstrip("\n").split("\t"); cols = [c.strip() for c in open(a.panel_columns) if c.strip()]
    info = dict(x.split("=", 1) for x in rec[7].split(";") if "=" in x); vpos = int(rec[1])
    removed = len(rec[3]) - len(rec[4])
    deletion = removed >= 5 and vpos < end and vpos + removed >= start   # a deletion over the junction; otherwise a variant at a splice site
    if rec[0] != chrom or not (deletion or min(abs(vpos - start), abs(vpos - end)) <= 2): raise SystemExit(f"the panel record {rec[0]}:{vpos} is not at a splice site of {a.junction} and is not a deletion over it")
    at_start = abs(vpos - start) <= 2; side, shared = ("end", end) if at_start else ("start", start)   # the splice site the variant does not touch
    case = {"junction": a.junction,
            "variant": {"chrom": chrom, "pos": vpos, "ref": rec[3], "alt": rec[4], "panel_id": rec[2], "rsid": a.rsid,
                        "panel_samples": len(cols) - 9,
                        "panel_allele_frequency": {"all": round(float(info["AF"]), 4), **{p: round(float(info[f"AF_{p}"]), 4) for p in ("AFR", "AMR", "EAS", "EUR", "SAS")}}},
            "individuals": {}}
    if deletion:
        case["variant"]["bases_removed"] = removed; case["junction_length"] = end - start + 1
        if a.annotation: case["annotated_exons_over_the_junction"] = exons_over(a.annotation, chrom, start, end)
    else:
        case["variant"]["at_the_intron"] = "start" if at_start else "end"; case["shared_splice_site"] = {"side_of_the_intron": side, "pos": shared}
    known = annotated_introns(a.annotation, chrom, shared, side) if a.annotation and not deletion else {}
    if known:
        s0, e0 = max(known, key=known.get)   # the annotated intron most transcripts have
        case["most_annotated_intron_at_that_site"] = {"intron": f"{chrom}:{s0}-{e0}", "transcripts": known[(s0, e0)], "junction_start_minus_its_start": start - s0, "junction_end_minus_its_end": end - e0}

    for spec in a.individual:
        ind, rest = spec.split("=", 1); work, data = rest.split(",")
        if deletion:
            reads = reads_over(f"{data}/rna.aln.bam", chrom, start, end)
            out = {"panel_genotype": rec[cols.index(ind)], "reads_over_the_junction": sum(reads.values()), "reads_with_the_gap": reads["with_the_gap"],
                   "reads_contiguous": reads["contiguous"], "reads_with_another_gap": reads["another_gap"]}
        else:
            reads = introns_at(f"{data}/rna.aln.bam", chrom, shared, side)
            out = {"panel_genotype": rec[cols.index(ind)], "reads_at_the_shared_site": sum(reads.values()), "reads_on_the_junction": reads.get((start, end), 0),
                   "introns_at_the_shared_site": [{"intron": f"{chrom}:{s}-{e}", "reads": n, **({"annotated": (s, e) in known} if a.annotation else {})}
                                                  for (s, e), n in sorted(reads.items(), key=lambda x: -x[1])[:5]]}
        runs = {"1kgp": f"{work}/armC_1kgp/phased", "assembly_calls": f"{work}/armC_vcf/wgs"}
        row = {r: next((p for p in tsv(pre + ".junctions.tsv") if (p["chrom"], int(p["start"]), int(p["end"])) == (chrom, start, end)), None) for r, pre in runs.items()}
        if row["1kgp"]:
            p = row["1kgp"]; strand = p["strand"]; case["strand"] = strand
            out["tool"] = {"ref_motif": p["ref_motif"], "haplotype_motifs": p["hap_motifs"], "variant_1kgp_calls": p["variant"],
                           "variant_assembly_calls": row["assembly_calls"]["variant"] if row["assembly_calls"] else None,
                           "spanning_reads": int(p["bam_n_spanning"]), "read_phase": p["read_phase"],
                           "reads_from_the_explaining_haplotype": None if p["read_phase_n_motif"] == "NA" else int(p["read_phase_n_motif"]),
                           "reads_from_the_other_haplotype": None if p["read_phase_n_other"] == "NA" else int(p["read_phase_n_other"])}
            b2 = next((q for q in tsv(f"{work}/armB2/junction_classes.tsv") if (q["chrom"], int(q["start0"]) + 1, int(q["end"])) == (chrom, start, end)), None)
            if b2: out["on_the_assembly"] = {"label": b2["label"], "reads": int(b2["n_reads_A"]), "reads_same_canonical": int(b2["n_same-canonical"]), "motif": b2["B_motif"], "contig": b2["B_contig"]}
            if b2 and deletion:
                out["on_the_assembly"]["reads_unspliced"] = int(b2["n_unspliced"])
                seq = next((q for q in tsv(f"{work}/armB2/sequence_check.tsv") if (q["chrom"], int(q["start0"]) + 1, int(q["end"])) == (chrom, start, end)), None)
                if seq and seq["haplotypes_75"] != "NA":   # the junction reads' most frequent 150-mer across the gap
                    out["on_the_assembly"]["sequence_across_the_gap"] = {"reads_with_75_bases_each_side": int(seq["reads_75"]), "in_assembly_haplotypes": seq["haplotypes_75"], "in_grch38": seq["in_grch38_75"] == "True"}
            cls = {q["isoform"]: q for q in tsv(f"{work}/armA/sq/iq_classification.txt")}
            rules = {q["isoform"]: q["filter_result"] for q in tsv(f"{work}/armA/sq/rules/rules_RulesFilter_classification.txt")}
            why = collections.defaultdict(list)
            for line in open(f"{work}/armA/sq/rules/rules_filtering_reasons.txt"):
                c = line.rstrip("\n").split("\t")
                if len(c) > 2: why[c[0]].append(c[2])
            adj = {r: {q["isoform_id"]: q for q in tsv(pre + ".adjudicated.tsv")} for r, pre in runs.items()}
            out["isoforms"] = [{"isoform": i, "structural_category": cls[i]["structural_category"], "exons": int(cls[i]["exons"]),
                                "sqanti3_rules_filter": rules.get(i), "sqanti3_reasons": "; ".join(why.get(i, [])),
                                "panisoguard_1kgp_calls": adj["1kgp"][i]["confidence_class"], "panisoguard_reason": adj["1kgp"][i]["verdict_reason"],
                                "panisoguard_assembly_calls": adj["assembly_calls"].get(i, {}).get("confidence_class")}
                               for i in p["isoforms"].split(",")]
            chains = {q["isoform"]: q for q in tsv(f"{work}/armB2/isoform_check.tsv")} if os.path.exists(f"{work}/armB2/isoform_check.tsv") else {}
            for iso in out["isoforms"]:   # the reads with the model's whole chain, on the assembly (isoform_check.py)
                q = chains.get(iso["isoform"])
                if q: iso["on_the_assembly"] = {"chain_reads": int(q["reads_on_assembly"]), "annotation_compatible": int(q["n_annotation_compatible"]), "intronless": int(q["n_intronless"]),
                                                "annotation_incompatible": int(q["n_annotation_incompatible"]), "category": q["assembly"], "explained_junctions_removed_on_grch38": q["kgp_closed"]}
        case["individuals"][ind] = out

    print(json.dumps(case, indent=1))
    if a.emit_metrics:
        env = json.load(open(a.emit_metrics)); env["metrics"].setdefault("cases", {})[a.name] = case
        if "case.py" not in env["command"]: env["command"] += "; benchmark/refbias_3way/case.py for metrics.cases"
        env["generated_utc"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        json.dump(env, open(a.emit_metrics, "w"), indent=2, sort_keys=True); open(a.emit_metrics, "a").write("\n")
        print("updated", a.emit_metrics)


if __name__ == "__main__":
    main()
