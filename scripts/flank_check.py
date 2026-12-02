#!/usr/bin/env python3
"""Step 3: independent check of the step 2 lift by mapping each locus's GRCh38 flanks directly to the haplotype.

The flanks (extract_flanks.py: ID|L ends at the base before the locus, ID|R starts at the base after it) are
mapped to the haplotype with minimap2 (-c, secondary alignments kept). For each flank, the primary alignment must be:
  - unique: MAPQ >= --min-mapq and no other alignment (secondary or supplementary) with an alignment score
    >= --near-equal-ratio x the primary's (two near-equal hits);
  - high identity: gap-compressed divergence (de) <= --max-divergence;
  - nearly complete: >= --min-coverage of the flank aligned.

Anchors, not extrapolation: minimap2 often leaves the last few bases of a flank unaligned (soft-clipped) when an
indel lies close to the locus, typically a different number of units in a small neighbouring repeat. So each flank
is anchored at its last ALIGNED base facing the locus, and the clipped bases are kept as an uncertainty: the true
locus boundary lies between the anchor and the anchor plus the number of clipped bases. Both flanks must lie on
the same contig and strand; if their aligned parts overlap, the flanks are inside a tandem array where they can align
at several offsets, and step 3 cannot place the locus independently.

The step 3 interval [step3_start, step3_end) is the span between the two anchors, i.e. the locus plus any clipped
flank bases; step3_clipped gives the clipped bases at the start and end side. diff_start / diff_end are how far step
2's boundaries lie outside the range each flank allows (anchor to anchor + clipped bases; 0 = inside, negative =
toward the outside of the flanks for the start, positive = toward the inside; the reverse for the end).

A locus is "confident" when step 2 converted it on the same contig and strand and either
  exact      both boundaries are within the range the flanks allow, give or take --tolerance bp, or
  bracketed  the flanks enclose step 2's interval (give or take --tolerance bp) and each boundary is at most
             --max-bracket-extra bp further inside than the clipped bases explain. This covers a neighbouring repeat
             (at the start of a flank) that changes length on the haplotype: a flank on its own cannot tell whether
             the extra units belong to it or to the locus, so step 3 confirms the region and step 5 checks the exact
             bases at step 2's boundaries.
The kind of confirmation is in step3_confirmation.

Outputs:
  --table          one row per catalog locus: step 2 and step 3 results side by side, flank details, boundary
                   differences, confident yes/no and the disagreement (if any)
  --disagreements  the rows of --table where step 2 and step 3 disagree (both failing is not a disagreement)
  --confident      4-column BED of confident loci, as in step 2's converted BED (motifs on the contig's strand)
"""

import argparse
import re
import sys
from collections import Counter

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
OVERLAP = "flank alignments overlap (flanks in a tandem array)"

COLUMNS = ["id", "GRCh38_chrom", "GRCh38_start", "GRCh38_end",
           "step2_status", "step2_contig", "step2_start", "step2_end", "step2_strand",
           "step3_status", "step3_contig", "step3_start", "step3_end", "step3_strand", "step3_clipped",
           "left_flank", "right_flank", "diff_start", "diff_end", "step3_confirmation", "confident", "disagreement"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--paf", required=True, help="minimap2 -c PAF of the flanks mapped to the haplotype")
    p.add_argument("--catalog", required=True, help="GRCh38 catalog BED")
    p.add_argument("--flank", type=int, required=True, help="flank length used by extract_flanks.py")
    p.add_argument("--step2-details", required=True, help="step 2 lift details TSV")
    p.add_argument("--step2-stranded", required=True, help="step 2 converted 6-column BED")
    p.add_argument("--table", required=True)
    p.add_argument("--disagreements", required=True)
    p.add_argument("--confident", required=True)
    p.add_argument("--min-mapq", type=int, default=20, help="minimum MAPQ of a flank's primary alignment [20]")
    p.add_argument("--near-equal-ratio", type=float, default=0.95,
                   help="another alignment scoring >= this fraction of the primary's makes the flank ambiguous [0.95]")
    p.add_argument("--max-divergence", type=float, default=0.02, help="maximum gap-compressed divergence [0.02]")
    p.add_argument("--min-coverage", type=float, default=0.9, help="minimum fraction of the flank aligned [0.9]")
    p.add_argument("--max-span", type=int, default=10000, help="maximum locus length between the flanks [10000]")
    p.add_argument("--tolerance", type=int, default=10,
                   help="bp a step 2 boundary may lie outside the range the flanks allow [10]")
    p.add_argument("--max-bracket-extra", type=int, default=50,
                   help="for a 'bracketed' confirmation, bp a step 2 boundary may lie inside the flank range beyond "
                        "what the clipped bases explain [50]")
    return p.parse_args()


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def strand_info(info, strand):
    """Info column with each MOTIFS= motif reverse-complemented when the locus is on the contig's "-" strand."""
    if strand == "+":
        return info
    fields = info.split(";")
    for i, field in enumerate(fields):
        if field.startswith("MOTIFS="):
            fields[i] = "MOTIFS=" + ",".join(revcomp(m) for m in field[len("MOTIFS="):].split(","))
    return ";".join(fields)


class Alignment:
    __slots__ = ("qlen", "qs", "qe", "strand", "contig", "ts", "te", "mapq", "AS", "de", "cigar")

    def __init__(self, fields, tags):
        self.qlen, self.qs, self.qe, self.strand = int(fields[1]), int(fields[2]), int(fields[3]), fields[4]
        self.contig, self.ts, self.te, self.mapq = fields[5], int(fields[7]), int(fields[8]), int(fields[11])
        self.AS, self.de = int(tags.get("AS:i:", 0)), float(tags.get("de:f:", 1))
        self.cigar = tags.get("cg:Z:", "")


class FlankHits:
    """The best primary alignment of one flank, and the best score among its other alignments."""
    __slots__ = ("primary", "best_other")

    def __init__(self):
        self.primary, self.best_other = None, 0

    def add(self, aln, is_primary):
        if is_primary and (self.primary is None or aln.AS > self.primary.AS):
            if self.primary is not None:
                self.best_other = max(self.best_other, self.primary.AS)
            self.primary = aln
        else:
            self.best_other = max(self.best_other, aln.AS)


def read_flank_alignments(path):
    """{(locus id, "L"/"R"): FlankHits} from the flank PAF."""
    hits = {}
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            tags = {t[:5]: t[5:] for t in fields[12:]}
            locus_id, side = fields[0].rsplit("|", 1)
            hits.setdefault((locus_id, side), FlankHits()).add(Alignment(fields, tags), tags.get("tp:A:") == "P")
    return hits


def project(aln, q):
    """Haplotype position aligned to flank base q (0-based, flank orientation), for q within [qs, qe).

    A base inside an insertion maps to the haplotype position next to the insertion.
    """
    plus = aln.strand == "+"
    t = aln.ts
    qq = aln.qs if plus else aln.qe - 1  # query position at the current CIGAR step
    for n, op in CIGAR_RE.findall(aln.cigar):
        n = int(n)
        if op in "M=X":
            off = (q - qq) if plus else (qq - q)
            if 0 <= off < n:
                return t + off
            t += n
            qq = qq + n if plus else qq - n
        elif op == "I":
            off = (q - qq) if plus else (qq - q)
            if 0 <= off < n:
                return t if plus else t - 1
            qq = qq + n if plus else qq - n
        elif op in "DN":
            t += n
    return t


def flank_status(hits, args):
    """(primary alignment or None, status, summary string) for one flank."""
    if hits is None or hits.primary is None:
        return None, "unmapped", "unmapped"
    p = hits.primary
    cov = (p.qe - p.qs) / p.qlen if p.qlen else 0
    second = hits.best_other / p.AS if p.AS else 0
    summary = f"mapq={p.mapq},de={p.de:.4f},cov={cov:.2f},second={second:.2f}"
    if p.AS > 0 and hits.best_other >= args.near_equal_ratio * p.AS:
        return p, "two near-equal hits", summary
    if p.mapq < args.min_mapq:
        return p, "low MAPQ", summary
    if p.de > args.max_divergence:
        return p, "low identity", summary
    if cov < args.min_coverage:
        return p, "partly aligned", summary
    return p, "ok", summary


def anchors(left, right):
    """Locus range from the last aligned base of each flank facing the locus.

    Returns (status, (start, end, clipped_start_side, clipped_end_side)): the locus plus any clipped flank bases lie
    in [start, end) on the target, on the flanks' strand; the true start is in [start, start + clipped_start_side]
    and the true end in [end - clipped_end_side, end].
    """
    if left.contig != right.contig:
        return "flanks on different contigs", None
    if left.strand != right.strand:
        return "flanks on different strands", None
    a_left, clip_left = project(left, left.qe - 1), left.qlen - left.qe    # left flank: its last aligned base
    a_right, clip_right = project(right, right.qs), right.qs               # right flank: its first aligned base
    if left.strand == "+":
        start, end, clip_start, clip_end = a_left + 1, a_right, clip_left, clip_right
    else:
        start, end, clip_start, clip_end = a_right + 1, a_left, clip_right, clip_left
    if end < start:
        return OVERLAP, None
    return "ok", (start, end, clip_start, clip_end)


def outside(x, lo, hi):
    """Signed distance of x outside [lo, hi] (0 if inside)."""
    return x - lo if x < lo else x - hi if x > hi else 0


def read_bed6(path):
    out = {}
    with open(path) as f:
        for line in f:
            c, s, e, info, _, strand = line.rstrip("\n").split("\t")[:6]
            out[info.split(";")[0].replace("ID=", "")] = (c, int(s), int(e), strand)
    return out


def main():
    args = parse_args()
    hits = read_flank_alignments(args.paf)
    step2_status = {}
    with open(args.step2_details) as f:
        next(f)
        for line in f:
            fields = line.split("\t")
            step2_status[fields[0]] = fields[4]
    step2_pos = read_bed6(args.step2_stranded)

    counts = Counter()
    with open(args.catalog) as cat, open(args.table, "w") as tab, open(args.disagreements, "w") as dis, \
            open(args.confident, "w") as conf:
        tab.write("\t".join(COLUMNS) + "\n")
        dis.write("\t".join(COLUMNS) + "\n")
        for line in cat:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end, info = line.rstrip("\n").split("\t")[:4]
            start, end = int(start), int(end)
            locus_id = info.split(";")[0].replace("ID=", "")

            left, l_status, l_sum = flank_status(hits.get((locus_id, "L")), args)
            right, r_status, r_sum = flank_status(hits.get((locus_id, "R")), args)
            s3 = None
            if l_status != "ok" or r_status != "ok":
                parts = [f"left flank {l_status}"] * (l_status != "ok") + [f"right flank {r_status}"] * (r_status != "ok")
                s3_status = "; ".join(parts)
            else:
                s3_status, rng = anchors(left, right)
                if rng and rng[1] - rng[0] > args.max_span:
                    s3_status, rng = "flanks too far apart", None
                if rng:
                    s3 = (left.contig, rng[0], rng[1], left.strand, rng[2], rng[3])

            s2 = step2_pos.get(locus_id)
            diff, confirmation = (".", "."), "."
            if s2 and s3:
                if s2[0] != s3[0] or s2[3] != s3[3]:
                    disagreement = "different contig or strand"
                else:
                    # start: negative = before the left anchor (outside), positive = further inside than clipped bases
                    # end: positive = after the right anchor (outside), negative = further inside than clipped bases
                    diff = (outside(s2[1], s3[1], s3[1] + s3[4]), outside(s2[2], s3[2] - s3[5], s3[2]))
                    beyond_flanks = max(-diff[0], diff[1], 0)   # step 2 extends past a flank anchor
                    inside_extra = max(diff[0], -diff[1], 0)    # step 2 boundary inside, beyond the clipped bases
                    if beyond_flanks <= args.tolerance and inside_extra <= args.tolerance:
                        disagreement, confirmation = ".", "exact"
                    elif beyond_flanks > args.tolerance:
                        disagreement = f"boundary outside the flanks by {beyond_flanks} bp"
                    elif inside_extra <= args.max_bracket_extra:
                        disagreement, confirmation = ".", "bracketed"
                    else:
                        disagreement = f"boundary {inside_extra} bp inside the flank range beyond the clipped bases"
            elif s2:
                disagreement = f"step 3 failed: {s3_status}"
            elif s3:
                disagreement = f"step 2 unmapped ({step2_status.get(locus_id, '?')}), step 3 placed it"
            else:
                disagreement = "."  # both steps leave the locus unmapped
            confident = "yes" if s2 and s3 and disagreement == "." else "no"

            row = [locus_id, chrom, str(start), str(end), step2_status.get(locus_id, "?")]
            row += [s2[0], str(s2[1]), str(s2[2]), s2[3]] if s2 else [".", ".", ".", "."]
            row += [s3_status] + ([s3[0], str(s3[1]), str(s3[2]), s3[3], f"{s3[4]},{s3[5]}"] if s3 else ["."] * 5)
            row += [l_sum, r_sum, str(diff[0]), str(diff[1]), confirmation, confident, disagreement]
            tab.write("\t".join(row) + "\n")
            if disagreement != ".":
                dis.write("\t".join(row) + "\n")
                counts["disagree: " + re.sub(r"\d+ bp", "N bp", re.sub(r"\(.*\)", "(...)", disagreement))] += 1
            elif confident == "yes":
                counts[f"confident ({confirmation})"] += 1
                conf.write(f"{s2[0]}\t{s2[1]}\t{s2[2]}\t{strand_info(info, s2[3])}\n")
            else:
                counts["both unmapped"] += 1

    total = sum(counts.values())
    for k, n in counts.most_common():
        print(f"{k}\t{n}\t{100 * n / total:.2f}%", file=sys.stderr)


if __name__ == "__main__":
    main()
