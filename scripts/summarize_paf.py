#!/usr/bin/env python3
"""Summarize a minimap2 haplotype-to-GRCh38 PAF (from `minimap2 -cx asmN --cs --secondary=no`) in one TSV row.

Columns:
  sample, haplotype, preset
  hap_length, hap_contigs            total length and number of contigs in the haplotype FASTA (.fai)
  n_primary, n_inversion             alignments with tp:A:P and tp:A:I (inversions minimap2 reports separately)
  hap_aligned_bp, hap_aligned_frac   haplotype bases covered by primary alignments, and fraction of hap_length
  GRCh38_aligned_bp, GRCh38_aligned_frac GRCh38 bases covered by primary alignments, and fraction of GRCh38 non-N bases
  GRCh38_multi_bp                      GRCh38 bases covered by more than one primary alignment (not 1:1)
  mean_de                            alignment-length-weighted mean gap-compressed divergence (de:f), in %
  de_<bin>                           fraction of aligned bases in alignments with de in each bin
  mapq_<bin>                         fraction of aligned bases in alignments with MAPQ in each bin
Aligned bases are counted on the haplotype (query) side of each alignment.
"""

import argparse
from collections import defaultdict

DE_BINS = [(0.001, "de_lt0.1pct"), (0.005, "de_0.1-0.5pct"), (0.01, "de_0.5-1pct"), (0.05, "de_1-5pct"),
           (float("inf"), "de_ge5pct")]
MAPQ_BINS = [(5, "mapq_lt5"), (20, "mapq_5-19"), (60, "mapq_20-59"), (float("inf"), "mapq_60")]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--paf", required=True)
    p.add_argument("--hap-fai", required=True, help=".fai of the haplotype FASTA")
    p.add_argument("--ref-fai", required=True, help=".fai of the GRCh38 FASTA")
    p.add_argument("--ref-fasta", required=True, help="GRCh38 FASTA, to count non-N bases")
    p.add_argument("--sample", required=True)
    p.add_argument("--haplotype", required=True)
    p.add_argument("--preset", required=True)
    p.add_argument("--output", required=True)
    return p.parse_args()


def covered(intervals):
    """Return (bases covered at least once, bases covered more than once) for a list of (start, end)."""
    events = defaultdict(int)
    for s, e in intervals:
        events[s] += 1
        events[e] -= 1
    once = multi = depth = 0
    prev = None
    for pos in sorted(events):
        if prev is not None and depth > 0:
            once += pos - prev
            if depth > 1:
                multi += pos - prev
        depth += events[pos]
        prev = pos
    return once, multi


def bin_name(value, bins):
    return next(name for upper, name in bins if value < upper)


def count_non_n(fasta):
    n = 0
    with open(fasta, "rb") as f:
        for line in f:
            if not line.startswith(b">"):
                line = line.rstrip()
                n += len(line) - line.count(b"N") - line.count(b"n")
    return n


def main():
    args = parse_args()
    with open(args.hap_fai) as f:
        hap_lengths = [int(line.split("\t")[1]) for line in f]

    hap_iv, ref_iv = defaultdict(list), defaultdict(list)
    n_primary = n_inversion = 0
    total = de_sum = 0
    de_bp = dict.fromkeys((name for _, name in DE_BINS), 0)
    mapq_bp = dict.fromkeys((name for _, name in MAPQ_BINS), 0)
    with open(args.paf) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            tags = {t[:5]: t[5:] for t in fields[12:]}
            tp = tags.get("tp:A:")
            if tp == "I":
                n_inversion += 1
            if tp != "P":
                continue
            n_primary += 1
            q_start, q_end, t_start, t_end = int(fields[2]), int(fields[3]), int(fields[7]), int(fields[8])
            hap_iv[fields[0]].append((q_start, q_end))
            ref_iv[fields[5]].append((t_start, t_end))
            length, de, mapq = q_end - q_start, float(tags["de:f:"]), int(fields[11])
            total += length
            de_sum += de * length
            de_bp[bin_name(de, DE_BINS)] += length
            mapq_bp[bin_name(mapq, MAPQ_BINS)] += length

    hap_aligned = sum(covered(iv)[0] for iv in hap_iv.values())
    ref_cov = [covered(iv) for iv in ref_iv.values()]
    ref_aligned, ref_multi = sum(c[0] for c in ref_cov), sum(c[1] for c in ref_cov)
    ref_non_n = count_non_n(args.ref_fasta)

    row = {
        "sample": args.sample, "haplotype": args.haplotype, "preset": args.preset,
        "hap_length": sum(hap_lengths), "hap_contigs": len(hap_lengths),
        "n_primary": n_primary, "n_inversion": n_inversion,
        "hap_aligned_bp": hap_aligned, "hap_aligned_frac": f"{hap_aligned / sum(hap_lengths):.4f}",
        "GRCh38_aligned_bp": ref_aligned, "GRCh38_aligned_frac": f"{ref_aligned / ref_non_n:.4f}",
        "GRCh38_multi_bp": ref_multi,
        "mean_de": f"{100 * de_sum / total:.3f}" if total else "NA",
    }
    row.update({k: f"{v / total:.4f}" if total else "NA" for k, v in de_bp.items()})
    row.update({k: f"{v / total:.4f}" if total else "NA" for k, v in mapq_bp.items()})
    with open(args.output, "w") as out:
        out.write("\t".join(row) + "\n")
        out.write("\t".join(str(v) for v in row.values()) + "\n")


if __name__ == "__main__":
    main()
