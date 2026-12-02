#!/usr/bin/env python3
"""Write the GRCh38 flanks of every catalog locus as FASTA, for mapping directly to a DSA haplotype (step 3).

For each locus <ID> at chrom:start-end (0-based, half-open), two records are written:
  >ID|L   GRCh38[start - flank : start]   (ends at the base just before the locus)
  >ID|R   GRCh38[end : end + flank]       (starts at the base just after the locus)
Flanks are shorter where a chromosome ends. The ID is the ID= field of the catalog's info column.
"""

import argparse


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--catalog", required=True, help="GRCh38 catalog BED (chrom, start, end, info)")
    p.add_argument("--ref-fasta", required=True, help="GRCh38 FASTA (with .fai)")
    p.add_argument("--flank", type=int, default=500, help="flank length in bp [500]")
    p.add_argument("--output", required=True, help="output FASTA")
    return p.parse_args()


def read_fai(path):
    with open(path) as f:
        return {line.split("\t")[0]: tuple(int(x) for x in line.split("\t")[1:5]) for line in f}


def load_sequence(handle, entry):
    length, offset, line_bases, line_width = entry
    handle.seek(offset)
    raw = handle.read((length // line_bases) * line_width + length % line_bases)
    return raw.replace(b"\n", b"").replace(b"\r", b"").upper().decode()


def main():
    args = parse_args()
    fai = read_fai(args.ref_fasta + ".fai")
    loci = []
    with open(args.catalog) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                chrom, start, end, info = line.rstrip("\n").split("\t")[:4]
                loci.append((chrom, int(start), int(end), info.split(";")[0].replace("ID=", "")))
    with open(args.ref_fasta, "rb") as ref, open(args.output, "w") as out:
        chrom_seq, current = "", None
        for chrom, start, end, locus_id in loci:  # catalog is grouped by chromosome, so each is loaded once
            if chrom != current:
                chrom_seq, current = load_sequence(ref, fai[chrom]), chrom
            out.write(f">{locus_id}|L\n{chrom_seq[max(0, start - args.flank):start]}\n")
            out.write(f">{locus_id}|R\n{chrom_seq[end:end + args.flank]}\n")


if __name__ == "__main__":
    main()
