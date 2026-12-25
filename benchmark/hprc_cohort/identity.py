#!/usr/bin/env python3
"""Is this RNA from the person whose assembly we have? Reads at SNVs that both haplotypes of the assembly carry.

For every such site with at least 5 reads, the share of reads with the assembly's base; the mean over sites is close
to 1 for the right person and far below for anybody else. One row: source, sites, mean share, sites below half.

  identity.py --source NAME --bam BAM --mat VCF --pat VCF --region chr19:1-8000000

A BAM without an index is read from end to end, in any order. The sites must be an unselected region: around
junctions that a variant explains the right person reaches 0.89 only.
"""
import argparse, bisect, collections

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
for x in ("source", "bam", "mat", "pat", "region"): ap.add_argument("--" + x, required=True)
ap.add_argument("--min-reads", type=int, default=5); ap.add_argument("--min-mapq", type=int, default=20)


def snvs(path, region):
    import pysam
    t = pysam.TabixFile(path); out = set()
    for l in t.fetch(region=region):
        c, p, _, r, a = l.split("\t", 5)[:5]
        if len(r) == len(a) == 1: out.add((c, int(p) - 1, a.upper()))
    return out


def tally(reads, sites):
    """{(chrom, pos): Counter of bases}. sites: {chrom: sorted positions}; reads give name, mapping quality and blocks."""
    n = collections.defaultdict(collections.Counter)
    for c, start, cigar, seq in reads:
        pos = sites.get(c)
        if not pos: continue
        r, q = start, 0
        for op, k in cigar:
            if op in (0, 7, 8):
                for p in pos[bisect.bisect_left(pos, r):bisect.bisect_left(pos, r + k)]: n[c, p][seq[q + p - r]] += 1
                r += k; q += k
            elif op in (2, 3): r += k
            elif op in (1, 4): q += k
    return n


def main():
    import pysam
    a = ap.parse_args()
    both = {(c, p): b for c, p, b in snvs(a.mat, a.region) & snvs(a.pat, a.region)}
    sites = collections.defaultdict(list)
    for c, p in sorted(both): sites[c].append(p)
    bam = pysam.AlignmentFile(a.bam, check_sq=False, require_index=False)
    reads = ((r.reference_name, r.reference_start, r.cigartuples, r.query_sequence)
             for r in (bam.fetch(region=a.region) if bam.has_index() else bam.fetch(until_eof=True))
             if not r.flag & 0x904 and r.mapping_quality >= a.min_mapq and r.query_sequence)
    share = [n[both[k]] / sum(n.values()) for k, n in tally(reads, sites).items() if sum(n.values()) >= a.min_reads]
    print(a.source, len(share), f"{sum(share) / len(share):.4f}" if share else "NA", sum(x < .5 for x in share), sep="\t")


# 5 soft-clipped, 3 aligned, 1 inserted, 2 deleted, 100 skipped: the site after the intron is read at the right base
assert tally([("c", 10, [(4, 5), (0, 3), (1, 1), (2, 2), (3, 100), (0, 2)], "NNNNNACGTCA")], {"c": [11, 13, 50, 116]}) == {("c", 11): {"C": 1}, ("c", 116): {"A": 1}}
if __name__ == "__main__":
    main()
