#!/usr/bin/env python3
"""Keep only the 1:1 part of a haplotype-to-GRCh38 alignment (minimap2 -cx asmN --cs --secondary=no PAF).

1:1 means each GRCh38 base maps to at most one haplotype base and vice versa, the same principle as dipcall's
confident regions.

Steps:
  1. Primary alignments (tp:A:P) with MAPQ >= --min-mapq and haplotype span >= --min-length are kept.
     Inversion alignments (tp:A:I) and primary alignments failing the filters are not used for 1:1 blocks;
     their GRCh38 regions are reported with a reason instead.
  2. Bases covered by more than one kept alignment, on the GRCh38 side or on the haplotype side, are not 1:1.
     Bases in inversion alignments are excluded on both sides as well.
  3. Each kept alignment's CIGAR is walked into gapless aligned blocks, which are trimmed to the 1:1 bases.

Output 1, --blocks (BED-like, 0-based half-open, sorted by GRCh38 position; header line starts with #):
  GRCh38_chrom GRCh38_start GRCh38_end hap_contig hap_start hap_end strand segment_id aln_id mapq de
  Each line is a gapless run of aligned bases. hap_start/hap_end are always start < end on the contig as written;
  on "+" GRCh38_start corresponds to hap_start, on "-" GRCh38_start corresponds to hap_end - 1.
  segment_id: blocks from one alignment share a segment while the run stays 1:1; indels between blocks do not
  break a segment, but any excluded base does. So two flanks in the same segment are joined by a 1:1 stretch.
  aln_id: 0-based line number of the source alignment in the PAF.

Output 2, --non-one-to-one (BED: GRCh38_chrom start end reason): every GRCh38 base not in a 1:1 block, labelled by the
first matching reason in this order:
  multiple_alignments            covered by more than one kept alignment (e.g. an extra SD copy on the haplotype)
  inversion                      covered by an inversion alignment (tp:A:I)
  alignment_deletion             inside a kept alignment, but deleted on the haplotype (D in the CIGAR)
  haplotype_multiple_alignments  covered by one kept alignment, but its haplotype bases are covered by another
                                 kept alignment or an inversion alignment
  low_mapq                       covered only by primary alignments with MAPQ < --min-mapq
  short_alignment                covered only by primary alignments shorter than --min-length
  unaligned                      not covered by any primary or inversion alignment (incl. N gaps)
"""

import argparse
import bisect
import re
import sys
from collections import Counter, defaultdict

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--paf", required=True, help="minimap2 -c PAF of the haplotype aligned to GRCh38")
    p.add_argument("--ref-fai", required=True, help=".fai of the GRCh38 FASTA (chromosome lengths)")
    p.add_argument("--blocks", required=True, help="output 1:1 aligned blocks")
    p.add_argument("--non-one-to-one", required=True, help="output GRCh38 regions that are not 1:1, with reasons")
    p.add_argument("--min-mapq", type=int, default=5, help="minimum MAPQ of a kept alignment [5]")
    p.add_argument("--min-length", type=int, default=10000, help="minimum haplotype span of a kept alignment [10000]")
    return p.parse_args()


def merge(intervals):
    """Sort and merge overlapping or touching intervals."""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def depth_split(intervals):
    """Return (merged regions with depth == 1, merged regions with depth >= 2)."""
    events = defaultdict(int)
    for s, e in intervals:
        events[s] += 1
        events[e] -= 1
    single, multi = [], []
    depth, prev = 0, None
    for pos in sorted(events):
        if prev is not None and pos > prev:
            if depth == 1:
                single.append((prev, pos))
            elif depth >= 2:
                multi.append((prev, pos))
        depth += events[pos]
        prev = pos
    return merge(single), merge(multi)


class IntervalSet:
    """Merged, sorted intervals with fast overlap and membership queries."""

    def __init__(self, intervals):
        self.iv = merge(intervals)
        self.starts = [s for s, _ in self.iv]

    def overlaps(self, s, e):
        """Yield (max(s, a), min(e, b)) for each interval [a, b) overlapping [s, e)."""
        i = max(bisect.bisect_right(self.starts, s) - 1, 0)
        while i < len(self.iv) and self.iv[i][0] < e:
            a, b = self.iv[i]
            if b > s:
                yield max(s, a), min(e, b)
            i += 1

    def contains(self, x):
        i = bisect.bisect_right(self.starts, x) - 1
        return i >= 0 and self.iv[i][1] > x


def read_paf(path, min_mapq, min_length):
    kept, inversions, low_mapq, short = [], [], [], []
    with open(path) as f:
        for aln_id, line in enumerate(f):
            fields = line.rstrip("\n").split("\t")
            tags = {t[:5]: t[5:] for t in fields[12:]}
            rec = {
                "id": aln_id, "contig": fields[0], "q_start": int(fields[2]), "q_end": int(fields[3]),
                "strand": fields[4], "chrom": fields[5], "t_start": int(fields[7]), "t_end": int(fields[8]),
                "mapq": int(fields[11]), "de": tags.get("de:f:", "NA"), "cigar": tags.get("cg:Z:"),
            }
            tp = tags.get("tp:A:")
            if tp == "I":
                inversions.append(rec)
            elif tp == "P":
                if rec["cigar"] is None:
                    raise ValueError("PAF record without cg:Z: tag; run minimap2 with -c")
                if rec["mapq"] < min_mapq:
                    low_mapq.append(rec)
                elif rec["q_end"] - rec["q_start"] < min_length:
                    short.append(rec)
                else:
                    kept.append(rec)
    return kept, inversions, low_mapq, short


def by_key(records, key, start, end):
    out = defaultdict(list)
    for r in records:
        out[r[key]].append((r[start], r[end]))
    return out


def aligned_blocks(rec):
    """Yield ('M', t_start, hap_lo, length) for gapless runs and ('D', t_start, None, length) for deletions."""
    t, j = rec["t_start"], 0  # j = query bases consumed, counted from the alignment start in CIGAR order
    for n, op in CIGAR_RE.findall(rec["cigar"]):
        n = int(n)
        if op in "M=X":
            hap_lo = rec["q_start"] + j if rec["strand"] == "+" else rec["q_end"] - j - n
            yield "M", t, hap_lo, n
            t += n
            j += n
        elif op in "DN":
            yield "D", t, None, n
            t += n
        elif op == "I":
            j += n


def allowed_offsets(t, hap_lo, length, strand, t_mask, q_mask):
    """Offsets [a, b) within a gapless block whose GRCh38 and haplotype bases are both outside the masks."""
    masked = [(a - t, b - t) for a, b in t_mask.overlaps(t, t + length)]
    hap_hi = hap_lo + length
    for a, b in q_mask.overlaps(hap_lo, hap_hi):
        masked.append((a - hap_lo, b - hap_lo) if strand == "+" else (hap_hi - b, hap_hi - a))
    pieces, pos = [], 0
    for a, b in merge(masked):
        if a > pos:
            pieces.append((pos, a))
        pos = max(pos, b)
    if pos < length:
        pieces.append((pos, length))
    return pieces


def main():
    args = parse_args()
    with open(args.ref_fai) as f:
        chrom_len = {line.split("\t")[0]: int(line.split("\t")[1]) for line in f}

    kept, inversions, low_mapq, short = read_paf(args.paf, args.min_mapq, args.min_length)

    # Depth of kept alignments on each side; inversions are masked on both sides too
    kept_t, kept_q = by_key(kept, "chrom", "t_start", "t_end"), by_key(kept, "contig", "q_start", "q_end")
    inv_t, inv_q = by_key(inversions, "chrom", "t_start", "t_end"), by_key(inversions, "contig", "q_start", "q_end")
    single_t, multi_t = {}, {}
    for chrom, iv in kept_t.items():
        single_t[chrom], multi_t[chrom] = depth_split(iv)
    t_mask = {c: IntervalSet(multi_t.get(c, []) + inv_t.get(c, [])) for c in set(kept_t) | set(inv_t)}
    q_mask = {c: IntervalSet(depth_split(kept_q.get(c, []))[1] + inv_q.get(c, [])) for c in set(kept_q) | set(inv_q)}
    empty = IntervalSet([])

    # Walk kept alignments into 1:1 gapless blocks
    blocks, deletions = [], defaultdict(list)
    segment = -1
    for rec in kept:
        tm, qm = t_mask.get(rec["chrom"], empty), q_mask.get(rec["contig"], empty)
        cut = True  # start a new segment at the first 1:1 base of each alignment
        for kind, t, hap_lo, n in aligned_blocks(rec):
            if kind == "D":
                deletions[rec["chrom"]].append((t, t + n))
                continue
            pieces = allowed_offsets(t, hap_lo, n, rec["strand"], tm, qm)
            if not pieces:
                cut = True
            for a, b in pieces:
                if cut or a > 0:
                    segment += 1
                if rec["strand"] == "+":
                    h_s, h_e = hap_lo + a, hap_lo + b
                else:
                    h_s, h_e = hap_lo + n - b, hap_lo + n - a
                blocks.append((rec["chrom"], t + a, t + b, rec["contig"], h_s, h_e, rec["strand"], segment,
                               rec["id"], rec["mapq"], rec["de"]))
                cut = b < n

    blocks.sort(key=lambda b: (b[0], b[1]))
    with open(args.blocks, "w") as out:
        out.write("#GRCh38_chrom\tGRCh38_start\tGRCh38_end\thap_contig\thap_start\thap_end\tstrand\tsegment_id\t"
                  "aln_id\tmapq\tde\n")
        for b in blocks:
            out.write("\t".join(map(str, b)) + "\n")

    # Label every GRCh38 base outside the 1:1 blocks
    one_t = by_key([{"chrom": b[0], "s": b[1], "e": b[2]} for b in blocks], "chrom", "s", "e")
    low_t, short_t = by_key(low_mapq, "chrom", "t_start", "t_end"), by_key(short, "chrom", "t_start", "t_end")
    reasons = [
        ("multiple_alignments", multi_t), ("inversion", inv_t), ("alignment_deletion", deletions),
        ("haplotype_multiple_alignments", single_t), ("low_mapq", low_t), ("short_alignment", short_t),
    ]
    totals = Counter()
    with open(args.non_one_to_one, "w") as out:
        for chrom, length in chrom_len.items():
            one = IntervalSet(one_t.get(chrom, []))
            sets = [(name, IntervalSet(d.get(chrom, []))) for name, d in reasons]
            bounds = {0, length}
            for iv in [one.iv] + [s.iv for _, s in sets]:
                for s, e in iv:
                    bounds.update((min(s, length), min(e, length)))
            bounds = sorted(bounds)
            current = None  # [start, end, reason] being extended
            for x, y in zip(bounds, bounds[1:]):
                if one.contains(x):
                    reason = None
                else:
                    reason = next((name for name, s in sets if s.contains(x)), "unaligned")
                if current and reason == current[2] and x == current[1]:
                    current[1] = y
                    continue
                if current:
                    out.write(f"{chrom}\t{current[0]}\t{current[1]}\t{current[2]}\n")
                    totals[current[2]] += current[1] - current[0]
                current = [x, y, reason] if reason else None
            if current:
                out.write(f"{chrom}\t{current[0]}\t{current[1]}\t{current[2]}\n")
                totals[current[2]] += current[1] - current[0]
            totals["one_to_one"] += sum(e - s for s, e in one.iv)

    print(f"alignments: kept {len(kept)}, inversion {len(inversions)}, low MAPQ {len(low_mapq)}, "
          f"short {len(short)}; 1:1 blocks {len(blocks)}, segments {segment + 1}", file=sys.stderr)
    total = sum(chrom_len.values())
    for reason, bp in totals.most_common():
        print(f"{reason}\t{bp}\t{100 * bp / total:.2f}%", file=sys.stderr)


if __name__ == "__main__":
    main()
