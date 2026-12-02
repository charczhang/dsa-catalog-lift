#!/usr/bin/env python3
"""Step 4: flag, don't force. Collect, per catalog locus, every reason not to trust its converted coordinate.

Flags (a locus can have several; any flag keeps it out of the final catalog):
  not_converted: <reason>   step 2 left the locus unmapped (e.g. a flank in a region without a 1:1 counterpart:
                            multiple alignments, inversion, unaligned, low MAPQ, short alignment; or compound repeat)
  not_confirmed: <reason>   step 3 did not confirm step 2 (e.g. a flank with two near-equal hits, flanks partly
                            aligned or on different contigs, boundaries differing by more than the tolerance)
  near_contig_end           the converted locus is within --contig-end-distance bp of a haplotype contig end
  near_haplotype_gap        within --gap-distance bp of a run of N in the haplotype
  near_GRCh38_gap           the GRCh38 locus is within --GRCh38-gap-distance bp of a run of N in GRCh38 (its flanks,
                            which steps 2 and 3 rely on, are incomplete)

Region labels (information only, never a flag): the names of the --annotation BEDs (e.g. segdup, satellite) that
overlap the GRCh38 locus or its flanks (+/- --annotation-window bp, the flanks steps 2, 3 and 5 rely on), to name the
region type behind a flag.

Output TSV, one row per catalog locus:
  id GRCh38_chrom GRCh38_start GRCh38_end flagged flags region_types step2_status confident
  hap_contig hap_start hap_end strand dist_contig_end dist_haplotype_gap dist_GRCh38_gap
"""

import argparse
import bisect
import sys
from collections import Counter, defaultdict


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--catalog", required=True)
    p.add_argument("--step2-details", required=True, help="step 2 lift details TSV")
    p.add_argument("--flank-check", required=True, help="step 3 flank check table")
    p.add_argument("--hap-fai", required=True, help=".fai of the haplotype FASTA (contig lengths)")
    p.add_argument("--hap-gaps", required=True, help="BED of N runs in the haplotype")
    p.add_argument("--GRCh38-gaps", required=True, help="BED of N runs in GRCh38")
    p.add_argument("--annotation", action="append", default=[], metavar="NAME=BED",
                   help="GRCh38 region annotation, e.g. segdup=GRCh38_segdups_ucsc.bed (repeatable)")
    p.add_argument("--contig-end-distance", type=int, default=10000)
    p.add_argument("--gap-distance", type=int, default=10000)
    p.add_argument("--GRCh38-gap-distance", type=int, default=500)
    p.add_argument("--annotation-window", type=int, default=500,
                   help="label a locus if an annotated region overlaps it or this many bp on either side [500]")
    p.add_argument("--output", required=True)
    return p.parse_args()


class Intervals:
    """Merged intervals per sequence, for distance and overlap queries."""

    def __init__(self, path=None):
        raw = defaultdict(list)
        if path:
            with open(path) as f:
                for line in f:
                    if line.strip() and not line.startswith(("#", "track", "browser")):
                        c, s, e = line.split("\t")[:3]
                        raw[c].append((int(s), int(e)))
        self.iv = {}
        for c, v in raw.items():
            merged = []
            for s, e in sorted(v):
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            self.iv[c] = ([m[0] for m in merged], [m[1] for m in merged])

    def distance(self, c, s, e):
        """Distance from [s, e) to the nearest interval on c (0 if overlapping), or None if c has none."""
        if c not in self.iv:
            return None
        starts, ends = self.iv[c]
        i = bisect.bisect_left(starts, e)  # intervals before i start before e
        best = None
        if i < len(starts):
            best = starts[i] - e
        if i > 0:
            d = max(0, s - ends[i - 1])
            best = d if best is None else min(best, d)
        return best

    def overlaps(self, c, s, e):
        """True if [s, e) shares at least one base with an interval on c."""
        if c not in self.iv:
            return False
        starts, ends = self.iv[c]
        i = bisect.bisect_left(starts, e)
        return i > 0 and ends[i - 1] > s


def main():
    args = parse_args()
    with open(args.hap_fai) as f:
        contig_len = {line.split("\t")[0]: int(line.split("\t")[1]) for line in f}
    hap_gaps, GRCh38_gaps = Intervals(args.hap_gaps), Intervals(args.GRCh38_gaps)
    annotations = []
    for spec in args.annotation:
        name, path = spec.split("=", 1)
        annotations.append((name, Intervals(path)))

    details = {}
    with open(args.step2_details) as f:
        header = next(f).rstrip("\n").split("\t")
        for line in f:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            details[row["id"]] = row
    check = {}
    with open(args.flank_check) as f:
        header = next(f).rstrip("\n").split("\t")
        for line in f:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            check[row["id"]] = row

    counts = Counter()
    with open(args.catalog) as cat, open(args.output, "w") as out:
        out.write("id\tGRCh38_chrom\tGRCh38_start\tGRCh38_end\tflagged\tflags\tregion_types\tstep2_status\tconfident\t"
                  "hap_contig\thap_start\thap_end\tstrand\tdist_contig_end\tdist_haplotype_gap\tdist_GRCh38_gap\n")
        for line in cat:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end, info = line.rstrip("\n").split("\t")[:4]
            start, end = int(start), int(end)
            locus_id = info.split(";")[0].replace("ID=", "")
            d, ch = details.get(locus_id, {}), check.get(locus_id, {})
            flags = []
            status = d.get("status", "?")
            if status != "Converted":
                flags.append(f"not_converted: {status}")
            elif ch.get("confident") != "yes":
                flags.append(f"not_confirmed: {ch.get('disagreement', '?')}")
            elif ch.get("step3_status", "ok") != "ok":
                flags.append(f"not_confirmed: {ch['step3_status']}")
            if status != "Converted" and "two near-equal hits" in ch.get("step3_status", ""):
                flags.append("not_confirmed: two near-equal hits")

            dist_end = dist_gap = "."
            if status == "Converted":
                hc, hs, he = d["hap_contig"], int(d["hap_start"]), int(d["hap_end"])
                dist_end = min(hs, contig_len[hc] - he)
                if dist_end < args.contig_end_distance:
                    flags.append("near_contig_end")
                g = hap_gaps.distance(hc, hs, he)
                dist_gap = "." if g is None else g
                if g is not None and g < args.gap_distance:
                    flags.append("near_haplotype_gap")
            g38 = GRCh38_gaps.distance(chrom, start, end)
            dist_GRCh38 = "." if g38 is None else g38
            if g38 is not None and g38 < args.GRCh38_gap_distance:
                flags.append("near_GRCh38_gap")
            w = args.annotation_window
            regions = [name for name, iv in annotations if iv.overlaps(chrom, max(0, start - w), end + w)]

            for fl in flags:
                counts[fl.split(":")[0]] += 1
            counts["flagged" if flags else "not flagged"] += 1
            out.write("\t".join([locus_id, chrom, str(start), str(end), "yes" if flags else "no",
                                 "; ".join(flags) or ".", ",".join(regions) or ".", status, ch.get("confident", "."),
                                 d.get("hap_contig", "."), d.get("hap_start", "."), d.get("hap_end", "."),
                                 d.get("strand", "."), str(dist_end), str(dist_gap), str(dist_GRCh38)]) + "\n")

    for k, n in counts.most_common():
        print(f"{k}\t{n}", file=sys.stderr)


if __name__ == "__main__":
    main()
