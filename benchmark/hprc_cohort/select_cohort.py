#!/usr/bin/env python3
"""Deterministically build the 50-individual HPRC Release 2 multi-ancestry cohort manifest.

Criteria (applied identically across all 206 HPRC Release 2 Kinnex entries):
  1. PacBio Kinnex LCL (`cell_type == lymph`, `check-flnc reads == True`) with >= 10,000,000 FLNC
     reads, enabling a uniform 10 M-read depth-matched subsampling arm across all 50 samples.
  2. Complete HPRC Release 2 phased diploid assembly (`haplotype 1` and `haplotype 2`).
  3. Present in the 1000 Genomes high-coverage 3,202 phased WGS panel (Byrska-Bishop et al., 2022).
  4. Excluded if listed in HPRC Release 2 `noteworthy_samples.md` (omitted, assembly QC anomalies,
     or EBV integrations) or affected by the MAGE 2026-03 sample-swap notice (`HG00237`, `NA11919`).
  5. Strictly unrelated across the entire 50-sample cohort (at most one sample per 1000G FamilyID,
     and no parent-child pairs).
  6. Balanced 10 individuals per continental superpopulation (`AFR, AMR, EAS, EUR, SAS` = 50 total),
     5 female and 5 male in every superpopulation (25 F / 25 M), guaranteeing >= 1 representative of
     all 25 1000 Genomes subpopulations present in HPRC Release 2.
  7. Retains the 3 completed `refbias_3way` individuals (`HG03516` ESN, `HG02717` GWD, `HG00621` CHS)
     and requires all 47 newly added individuals to be strictly outside the 44-individual HPRC v1.1
     Minigraph-Cactus pangenome graph (`in_hprc_v1 == False`), so `--pangenome-junctions` is
     evaluated on people the graph does not hold. HG002, HG005 and NA19240 are excluded too: the graph
     left them out for evaluation.
  8. Prioritizes samples with matched single-run MAGE Illumina short-read RNA-seq (`PRJNA851328`)
     within each subpopulation, and designates one MAGE-matched representative in each remaining
     superpopulation (`AMR`, `EUR`, `SAS`) for Tier-1 full diploid-assembly (`Arm B2`) calibration.

Usage:
  python3 select_cohort.py [--cache-dir DIR] [--out cohort_50.tsv] [--verify-s3]
"""
import argparse, collections, concurrent.futures, csv, os, subprocess, sys, urllib.request

HPRC_RAW = "https://raw.githubusercontent.com/human-pangenomics/hprc_intermediate_assembly/main/data_tables"
URLS = {
    "hprc_r2_kinnex.csv": f"{HPRC_RAW}/sequencing_data/data_kinnex_release2_v1.0.index.csv",
    "hprc_r2_assemblies.csv": f"{HPRC_RAW}/assemblies_release2_v1.0.index.csv",
    "kgp_3202_ped.txt": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt",
    "mage_updated_metadata.tsv": "https://raw.githubusercontent.com/mccoy-lab/MAGE/main/analysis_pipeline/01_data_preparation/splicing_quantification/scripts/updated_metadata.tsv",
    "mage_ena.tsv": "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA851328&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,library_name,read_count,fastq_ftp&format=tsv",
}

# HPRC Release 2 noteworthy_samples.md omitted / QC-flagged / anomaly samples
HPRC_R2_ANOMALIES = {
    "NA18612", "HG02683", "HG03458", "HG04153", "HG00867", "NA19131",
    "HG03492", "HG02738", "NA19159", "HG00272", "HG02145",
}
# MAGE 2026-03 sample-swap notice samples
MAGE_SWAP_EXCLUDED = {"HG00237", "NA11919"}
# The 44 individuals in the HPRC v1.1 Minigraph-Cactus graph (hprc-v1.1-mc-grch38)
HPRC_V1_GRAPH = {
    "HG00438", "HG00621", "HG00673", "HG00733", "HG00735", "HG00741",
    "HG01071", "HG01106", "HG01109", "HG01123", "HG01175", "HG01243", "HG01258", "HG01358",
    "HG01361", "HG01891", "HG01928", "HG01952", "HG01978", "HG02055", "HG02080", "HG02109",
    "HG02145", "HG02148", "HG02257", "HG02486", "HG02559", "HG02572", "HG02622", "HG02630",
    "HG02717", "HG02723", "HG02818", "HG02886", "HG03098", "HG03453", "HG03486", "HG03492",
    "HG03516", "HG03540", "HG03579", "NA18906", "NA20129", "NA21309",
}
HPRC_V1_HELD_OUT = {"HG002", "HG005", "NA19240"}   # HPRC year 1 people the graph left out for evaluation
EXISTING_B2 = {"HG03516", "HG02717", "HG00621"}
MIN_FLNC_READS = 10_000_000


def ensure_inputs(cache_dir: str) -> None:
    os.makedirs(cache_dir, exist_ok=True)
    for fname, url in URLS.items():
        dst = os.path.join(cache_dir, fname)
        if not os.path.exists(dst) or os.path.getsize(dst) == 0:
            urllib.request.urlretrieve(url, dst)


def select_50(cache_dir: str) -> list:
    ped = {}
    for row in open(os.path.join(cache_dir, "kgp_3202_ped.txt")):
        if row.startswith("FamilyID") or not row.strip():
            continue
        fid, sid, pat, mat, sex, pop, spop = row.strip().split()
        ped[sid] = {"fid": fid, "pat": pat, "mat": mat, "sex": "M" if sex == "1" else "F", "pop": pop, "spop": spop}

    asm = collections.defaultdict(dict)
    for r in csv.DictReader(open(os.path.join(cache_dir, "hprc_r2_assemblies.csv"))):
        if r["haplotype"] in ("1", "2"):
            asm[r["sample_id"]][r["haplotype"]] = r

    kinnex = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(cache_dir, "hprc_r2_kinnex.csv"))):
        if r.get("check-flnc reads") == "True":
            kinnex[r["sample_id"]].append(r)

    mage_meta = {r["kgp_id"]: r for r in csv.DictReader(open(os.path.join(cache_dir, "mage_updated_metadata.tsv")), delimiter="\t")}
    mage_ena = collections.defaultdict(list)
    for r in csv.DictReader(open(os.path.join(cache_dir, "mage_ena.tsv")), delimiter="\t"):
        sid = r["sample_alias"].strip()
        if sid.startswith("GM") and ("NA" + sid[2:]) in ped:
            sid = "NA" + sid[2:]
        mage_ena[sid].append(r)

    pool = collections.defaultdict(list)
    for sid, klist in sorted(kinnex.items()):
        if sid not in ped or sid in HPRC_R2_ANOMALIES or sid in MAGE_SWAP_EXCLUDED:
            continue
        if "1" not in asm[sid] or "2" not in asm[sid]:
            continue
        if sorted(set(x["cell_type"] for x in klist)) != ["lymph"]:
            continue
        tot = sum(int(x["total_reads"]) for x in klist)
        if tot < MIN_FLNC_READS:
            continue
        in_v1 = sid in HPRC_V1_GRAPH | HPRC_V1_HELD_OUT
        if sid not in EXISTING_B2 and in_v1:
            continue
        in_mage = (sid in mage_meta) and (len(mage_ena[sid]) == 1)
        pool[ped[sid]["spop"]].append({
            "sample_id": sid,
            "superpop": ped[sid]["spop"],
            "pop": ped[sid]["pop"],
            "sex": ped[sid]["sex"],
            "family_id": ped[sid]["fid"],
            "pat": ped[sid]["pat"],
            "mat": ped[sid]["mat"],
            "tier": "tier1_b2_done" if sid in EXISTING_B2 else "tier2_atlas",
            "phasing": asm[sid]["1"]["phasing"],
            "in_hprc_v1": "true" if in_v1 else "false",
            "flnc_reads": tot,
            "n_flnc_bams": len(klist),
            "in_mage": "true" if in_mage else "false",
            "mage_srr": mage_ena[sid][0]["run_accession"] if in_mage else "-",
            "mage_reads": int(mage_ena[sid][0]["read_count"]) if in_mage else 0,
            "mage_fastq_ftp": mage_ena[sid][0]["fastq_ftp"] if in_mage else "-",
            "hap1_s3": asm[sid]["1"]["assembly"],
            "hap2_s3": asm[sid]["2"]["assembly"],
            "kinnex_s3": ";".join(x["path"] for x in klist),
        })

    selected = []
    used_fids, used_sids = set(), set()

    for spop in ("AFR", "AMR", "EAS", "EUR", "SAS"):
        cands = pool[spop]
        chosen = []
        for c in cands:
            if c["sample_id"] in EXISTING_B2:
                chosen.append(c)
                used_fids.add(c["family_id"])
                used_sids.add(c["sample_id"])

        pops = sorted(set(c["pop"] for c in cands))
        # Pass 1: guarantee >= 1 representative of every available subpopulation
        for pop in pops:
            if any(x["pop"] == pop for x in chosen) or len(chosen) >= 10:
                continue
            sex_counts = collections.Counter(x["sex"] for x in chosen)
            want_sex = "F" if sex_counts["F"] <= sex_counts["M"] else "M"
            avail = [
                c for c in cands
                if c["pop"] == pop and c["sample_id"] not in used_sids
                and c["family_id"] not in used_fids
                and c["pat"] not in used_sids and c["mat"] not in used_sids
            ]
            avail.sort(key=lambda c: (
                0 if c["in_mage"] == "true" else 1,
                0 if c["sex"] == want_sex else 1,
                0 if c["phasing"] == "trio" else 1,
                c["sample_id"],
            ))
            pick = avail[0]
            chosen.append(pick)
            used_fids.add(pick["family_id"])
            used_sids.add(pick["sample_id"])

        # Pass 2: fill remaining slots to 10, prioritizing MAGE, subpopulation balance, and 5F/5M
        while len(chosen) < 10:
            pop_counts = collections.Counter(x["pop"] for x in chosen)
            sex_counts = collections.Counter(x["sex"] for x in chosen)
            rem = 10 - len(chosen)
            need_sex = "F" if sex_counts["F"] < 5 and rem <= (5 - sex_counts["F"]) else (
                       "M" if sex_counts["M"] < 5 and rem <= (5 - sex_counts["M"]) else None)
            prefer_sex = need_sex or ("F" if sex_counts["F"] <= sex_counts["M"] else "M")
            avail = [
                c for c in cands
                if c["sample_id"] not in used_sids and c["family_id"] not in used_fids
                and c["pat"] not in used_sids and c["mat"] not in used_sids
                and (need_sex is None or c["sex"] == need_sex)
            ]
            avail.sort(key=lambda c: (
                0 if c["in_mage"] == "true" else 1,
                pop_counts[c["pop"]],
                0 if c["sex"] == prefer_sex else 1,
                0 if c["phasing"] == "trio" else 1,
                c["sample_id"],
            ))
            pick = avail[0]
            chosen.append(pick)
            used_fids.add(pick["family_id"])
            used_sids.add(pick["sample_id"])

        # Designate 1 Tier-1 full B2 representative in AMR, EUR, SAS
        if spop in ("AMR", "EUR", "SAS"):
            t1 = sorted(chosen, key=lambda c: (
                0 if c["in_mage"] == "true" else 1,
                0 if c["phasing"] == "trio" else 1,
                c["sample_id"],
            ))[0]
            t1["tier"] = "tier1_b2_new"

        chosen.sort(key=lambda c: (0 if c["tier"].startswith("tier1") else 1, c["pop"], c["sample_id"]))
        selected.extend(chosen)

    assert len(selected) == 50, f"expected 50 samples, got {len(selected)}"
    return selected


def verify_s3(rows: list) -> None:
    urls = []
    for r in rows:
        urls.extend([r["hap1_s3"], r["hap2_s3"], *r["kinnex_s3"].split(";")])

    def check_one(u: str) -> str:
        res = subprocess.run(["aws", "s3", "ls", "--no-sign-request", u], capture_output=True, text=True)
        return "" if res.returncode == 0 and res.stdout.strip() else u

    with concurrent.futures.ThreadPoolExecutor(max_workers=16) as ex:
        missing = [m for m in ex.map(check_one, urls) if m]
    if missing:
        raise RuntimeError(f"Missing {len(missing)} S3 objects: {missing[:5]}")
    print(f"Verified all {len(urls)} S3 objects on s3://human-pangenomics.", file=sys.stderr)


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default=os.path.join(here, "data", "manifests"))
    ap.add_argument("--out", default=os.path.join(here, "cohort_50.tsv"))
    ap.add_argument("--verify-s3", action="store_true")
    args = ap.parse_args()

    ensure_inputs(args.cache_dir)
    rows = select_50(args.cache_dir)
    if args.verify_s3:
        verify_s3(rows)

    cols = [
        "sample_id", "superpop", "pop", "sex", "family_id", "tier", "phasing",
        "in_hprc_v1", "flnc_reads", "n_flnc_bams", "in_mage", "mage_srr",
        "mage_reads", "mage_fastq_ftp", "hap1_s3", "hap2_s3", "kinnex_s3",
    ]
    with open(args.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({k: r[k] for k in cols})

    n_mage = sum(r["in_mage"] == "true" for r in rows)
    n_out_v1 = sum(r["in_hprc_v1"] == "false" for r in rows)
    n_pops = len(set(r["pop"] for r in rows))
    print(f"Wrote {args.out}: {len(rows)} samples, {n_pops} subpopulations, "
          f"{n_mage} MAGE-matched, {n_out_v1} out-of-HPRC-v1.1.", file=sys.stderr)


if __name__ == "__main__":
    main()
