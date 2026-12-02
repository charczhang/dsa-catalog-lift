#!/usr/bin/env python3
"""Step 5 round trip: write the haplotype flanks of every converted locus, oriented like GRCh38, as FASTA.

For a converted locus at contig:start-end on strand s (step 2 stranded BED), two records are written:
  >ID|L   the haplotype sequence just before the locus in GRCh38 orientation
  >ID|R   the haplotype sequence just after the locus in GRCh38 orientation
On "+" these are hap[start - flank : start] and hap[end : end + flank]; on "-" they are the reverse complements
of hap[end : end + flank] and hap[start - flank : start]. Mapped back to GRCh38, ID|L should end at the base before
the locus and ID|R should start at the base after it.
"""

import argparse

from lift_catalog import Fasta, revcomp


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--stranded", required=True, help="step 2 converted 6-column BED")
    p.add_argument("--hap-fasta", required=True)
    p.add_argument("--hap-fai", required=True)
    p.add_argument("--flank", type=int, default=500)
    p.add_argument("--output", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    hap = Fasta(args.hap_fasta, args.hap_fai)
    with open(args.stranded) as f, open(args.output, "w") as out:
        for line in f:
            contig, start, end, info, _, strand = line.rstrip("\n").split("\t")[:6]
            start, end = int(start), int(end)
            locus_id = info.split(";")[0].replace("ID=", "")
            before, after = hap.fetch(contig, start - args.flank, start), hap.fetch(contig, end, end + args.flank)
            left, right = (before, after) if strand == "+" else (revcomp(after), revcomp(before))
            out.write(f">{locus_id}|L\n{left}\n>{locus_id}|R\n{right}\n")


if __name__ == "__main__":
    main()
