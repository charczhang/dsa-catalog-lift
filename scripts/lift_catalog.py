#!/usr/bin/env python3
"""Lift GRCh38 TR catalog loci onto one DSA haplotype by their flanks, using 1:1 aligned blocks (one_to_one.py).

For each locus, the GRCh38 base just before it (start - 1) and the base just after it (end) are looked up in the
haplotype's 1:1 blocks. If a flank base is not in a block (e.g. it sits in a small deletion), the search steps
outward up to --max-anchor-shift bases. The converted interval is everything between the two lifted flank bases,
so it takes whatever length the repeat has on the haplotype.

Indel assignment and boundary normalization
  Where an indel sits inside a repeat is arbitrary, and minimap2 tends to place it at the leftmost equivalent
  position, which can push a repeat expansion or contraction just outside the locus. So for every indel near a
  catalog locus, the range of equivalent positions is worked out (positions where it can be placed with exactly
  the same sequences, within --max-shift-distance bp). Each indel is then assigned to ONE locus among those its
  equivalent positions reach, preferring (1) a locus for which the indel is a pure STR change of its motif,
  (2) the locus closest to where minimap2 placed it, (3) the shorter locus. A locus only moves indels assigned to
  it across its boundary: an insertion just outside a flank is pulled into the locus, and a deletion covering a
  flank base is shifted into the locus so the flank counts as aligned. The GRCh38 bases between the moved indel
  and the locus stay outside the interval, so the locus keeps its GRCh38 boundaries.

Indel classification
  Every indel between the two final flanks is classified by its content (inserted or deleted sequence; for a
  mixed replacement, the longer side). p = motif length.
    STR        the sequence is exact copies of the motif (any rotation, either strand, partial units allowed), or
               it is >= --min-classify-length bp with motif fraction >= --str-min-motif-fraction and a match at the
               motif's own period (fraction of i with seq[i] == seq[i + p]) >= --str-min-period-match
    short      shorter than --min-classify-length bp and not motif copies (e.g. a 1 bp interruption); allowed
    compound   a tandem repeat of another or longer unit: periodicity (best match over periods 2..--max-period)
               >= --min-periodicity
    non_repeat anything else
  There is no size cutoff; sizes are reported in --details.

A locus is converted only if:
  - both flanks fall in the same 1:1 segment (same alignment, contig and strand, with only 1:1 bases between them),
    in the correct order;
  - every indel between the flanks is STR or short;
  - its length on the haplotype is > 0 and <= --max-hifi-length bp (longer loci cannot be spanned by HiFi reads).

Outputs:
  --stranded:  <hap contig> <start> <end> <original info> 0 <strand>, in catalog order
  --converted: <hap contig> <start> <end> <info>, with each MOTIFS= motif reverse-complemented on "-" loci
               so it matches the contig as written (TRGT input)
  --unmapped:  a "#<reason>" line followed by the original 4-column GRCh38 catalog line
  --details:   one row per catalog locus (header line): ID, GRCh38 position, status, haplotype position and strand,
               GRCh38 and haplotype length, length change, number of indels, largest indel, and each indel as
               type:size:class (ins/del/complex; STR/short/compound/non_repeat)

Unmapped reasons:
  #<Not 1:1 reason> in haplotype        a flank is not in a 1:1 block; the reason is the non_one_to_one.bed label at
                                        that flank (Multiple alignments, Inversion, Alignment deletion, Haplotype
                                        multiple alignments, Low mapq, Short alignment, Unaligned). If the two flanks
                                        have different labels, both are given, separated by " / "
  #Split in haplotype                   flanks in 1:1 blocks but in different segments, or in the wrong order
  #Insertion in haplotype,              a non-repeat indel lies between the flanks
  #Deletion in haplotype
  #Compound repeat in haplotype         an indel between the flanks is a tandem repeat of another or longer unit
  #Repeat deleted in haplotype          the flanks are adjacent on the haplotype, so the repeat has length 0
  #Longer than HiFi reads in haplotype  the locus is longer than --max-hifi-length bp on the haplotype
"""

import argparse
import bisect
import re
import sys
from collections import Counter, OrderedDict, defaultdict

import numpy as np

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

SPLIT = "Split in haplotype"
REPEAT_DELETED = "Repeat deleted in haplotype"
COMPOUND = "Compound repeat in haplotype"
INSERTION = "Insertion in haplotype"
DELETION = "Deletion in haplotype"
TOO_LONG = "Longer than HiFi reads in haplotype"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--blocks", required=True, help="1:1 blocks from one_to_one.py")
    p.add_argument("--non-one-to-one", required=True, help="non-1:1 GRCh38 regions with reasons from one_to_one.py")
    p.add_argument("--catalog", required=True, help="GRCh38 catalog BED (chrom, start, end, info)")
    p.add_argument("--ref-fasta", required=True, help="GRCh38 FASTA (with .fai)")
    p.add_argument("--hap-fasta", required=True, help="haplotype FASTA (uncompressed)")
    p.add_argument("--hap-fai", required=True, help=".fai index of --hap-fasta")
    p.add_argument("--stranded", required=True, help="output 6-column BED of converted loci with strand")
    p.add_argument("--converted", required=True, help="output 4-column BED of converted loci, motifs on the contig's strand")
    p.add_argument("--unmapped", required=True, help="output BED of unmapped loci with reasons")
    p.add_argument("--details", required=True, help="output TSV with one row per locus (status, lengths, indels)")
    p.add_argument("--max-anchor-shift", type=int, default=10,
                   help="how far to step outward when a flank base is not in a 1:1 block [10]")
    p.add_argument("--max-shift-distance", type=int, default=100,
                   help="how far an indel may be moved to an equivalent position [100]")
    p.add_argument("--min-classify-length", type=int, default=20,
                   help="indels shorter than this that are not motif copies are allowed as 'short' [20]")
    p.add_argument("--str-min-motif-fraction", type=float, default=0.8,
                   help="minimum motif fraction for an indel to count as a pure STR change [0.8]")
    p.add_argument("--str-min-period-match", type=float, default=0.85,
                   help="minimum match at the motif's own period for a pure STR change [0.85]")
    p.add_argument("--min-periodicity", type=float, default=0.55,
                   help="periodicity at or above which a non-STR indel is a compound repeat, not a non-repeat [0.55]")
    p.add_argument("--max-period", type=int, default=100, help="longest repeat unit tried for periodicity [100]")
    p.add_argument("--max-hifi-length", type=int, default=10000,
                   help="loci longer than this on the haplotype are flagged as too long for HiFi reads [10000]")
    return p.parse_args()


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


class Fasta:
    """Uncompressed FASTA read through its .fai index, in 1 Mb chunks kept in a small cache (uppercase bytes).

    Loci are processed in genome order, so almost every lookup hits a cached chunk.
    """

    CHUNK = 1 << 20

    def __init__(self, fasta, fai, cache_size=16):
        self.handle = open(fasta, "rb")
        self.index = {}
        with open(fai) as f:
            for line in f:
                name, length, offset, line_bases, line_width = line.split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(line_bases), int(line_width))
        self.cache, self.cache_size = OrderedDict(), cache_size

    def _chunk(self, name, c):
        key = (name, c)
        if key not in self.cache:
            length, offset, line_bases, line_width = self.index[name]
            start, end = c * self.CHUNK, min((c + 1) * self.CHUNK, length)
            first = offset + (start // line_bases) * line_width + start % line_bases
            last = offset + (end // line_bases) * line_width + end % line_bases
            self.handle.seek(first)
            self.cache[key] = self.handle.read(last - first).replace(b"\n", b"").replace(b"\r", b"").upper()
            if len(self.cache) > self.cache_size:
                self.cache.popitem(last=False)
        self.cache.move_to_end(key)
        return self.cache[key]

    def fetch(self, name, start, end):
        start, end = max(0, start), min(end, self.index[name][0])
        if end <= start:
            return ""
        parts = []
        for c in range(start // self.CHUNK, (end - 1) // self.CHUNK + 1):
            base = c * self.CHUNK
            parts.append(self._chunk(name, c)[max(start, base) - base:min(end, base + self.CHUNK) - base])
        return b"".join(parts).decode()


def motif_units(motifs):
    """All rotations of each motif and of its reverse complement."""
    units = set()
    for motif in motifs:
        for m in (motif.upper(), revcomp(motif.upper())):
            units.update(m[i:] + m[:i] for i in range(len(m)))
    return units


def motif_fraction(seq, motifs):
    """Fraction of seq in runs of >= 2 copies of any motif, in any rotation, on either strand."""
    seq = seq.upper()
    if not seq:
        return 0.0
    covered = bytearray(len(seq))
    for unit in motif_units(motifs):
        for hit in re.finditer(f"(?=((?:{unit}){{2,}}))", seq):
            covered[hit.start():hit.start() + len(hit.group(1))] = b"\x01" * len(hit.group(1))
    return sum(covered) / len(seq)


def period_match(seq, period):
    """Fraction of positions i with seq[i] == seq[i + period]."""
    a = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    return float((a[:-period] == a[period:]).mean()) if len(a) > period else 0.0


def periodicity(seq, max_period):
    """Best fraction of positions i with seq[i] == seq[i + p], over periods p = 2..max_period."""
    a = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    best = 0.0
    for p in range(2, min(max_period, len(a) // 2) + 1):
        best = max(best, float((a[:-p] == a[p:]).mean()))
    return best


_CLASS_CACHE = {}


def classify(seq, motifs, args):
    """STR / short / compound / non_repeat for the sequence of one indel at a locus with these motifs."""
    key = (seq, tuple(motifs))
    if key not in _CLASS_CACHE:
        _CLASS_CACHE[key] = _classify(seq.upper(), motifs, args)
    return _CLASS_CACHE[key]


def _classify(seq, motifs, args):
    for unit in motif_units(motifs):
        if seq in unit * (len(seq) // len(unit) + 2):
            return "STR"
    if len(seq) < args.min_classify_length:
        return "short"
    pm = max(period_match(seq, len(m)) for m in motifs)
    if motif_fraction(seq, motifs) >= args.str_min_motif_fraction and pm >= args.str_min_period_match:
        return "STR"
    return "compound" if periodicity(seq, args.max_period) >= args.min_periodicity else "non_repeat"


def motifs_of(info):
    for field in info.split(";"):
        if field.startswith("MOTIFS="):
            return field[len("MOTIFS="):].split(",")
    return []


def strand_info(info, strand):
    """Info column with each MOTIFS= motif reverse-complemented when the locus is on the contig's "-" strand."""
    if strand == "+":
        return info
    fields = info.split(";")
    for i, field in enumerate(fields):
        if field.startswith("MOTIFS="):
            fields[i] = "MOTIFS=" + ",".join(revcomp(m) for m in field[len("MOTIFS="):].split(","))
    return ";".join(fields)


def load_blocks(path):
    """Per GRCh38 chromosome, arrays of 1:1 blocks sorted by start (blocks never overlap on GRCh38)."""
    rows = defaultdict(list)
    contigs, contig_idx = [], {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, s, e, contig, hs, he, strand, seg = line.split("\t")[:8]
            if contig not in contig_idx:
                contig_idx[contig] = len(contigs)
                contigs.append(contig)
            rows[chrom].append((int(s), int(e), contig_idx[contig], int(hs), int(he), 1 if strand == "+" else -1,
                                int(seg)))
    index = {}
    for chrom, r in rows.items():
        r.sort(key=lambda x: x[0])
        index[chrom] = {k: [x[i] for x in r] for i, k in enumerate(("start", "end", "contig", "hap_start",
                                                                     "hap_end", "sign", "segment"))}
    return index, contigs


def load_reasons(path):
    """Per GRCh38 chromosome, sorted (starts, ends, reasons) of non-1:1 regions."""
    rows = defaultdict(list)
    with open(path) as f:
        for line in f:
            chrom, s, e, reason = line.rstrip("\n").split("\t")
            rows[chrom].append((int(s), int(e), reason))
    out = {}
    for chrom, r in rows.items():
        r.sort()
        out[chrom] = ([x[0] for x in r], [x[1] for x in r], [x[2] for x in r])
    return out


def load_catalog(path):
    """Catalog lines in file order, plus per-chromosome arrays of loci sorted by start."""
    loci = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            loci.append((fields[0], int(fields[1]), int(fields[2]), fields[3], fields[:4]))
    by_chrom = defaultdict(list)
    for lid, (chrom, s, e, _, _) in enumerate(loci):
        by_chrom[chrom].append((s, e, lid))
    arrays = {}
    for chrom, v in by_chrom.items():
        v.sort()
        arrays[chrom] = ([x[0] for x in v], [x[1] for x in v], [x[2] for x in v], max(x[1] - x[0] for x in v))
    return loci, arrays


def block_at(index, chrom, x):
    idx = index.get(chrom)
    if idx is None or x < 0:
        return None
    i = bisect.bisect_right(idx["start"], x) - 1
    return i if i >= 0 and idx["end"][i] > x else None


def reason_at(reasons, chrom, x):
    if chrom not in reasons:
        return "unaligned"
    starts, ends, labels = reasons[chrom]
    i = bisect.bisect_right(starts, x) - 1
    return labels[i] if i >= 0 and ends[i] > x else "unaligned"


def find_flank(index, chrom, x0, step, max_shift):
    """First 1:1 block index at x0, x0+step, ... (up to max_shift steps), as (block index, GRCh38 position)."""
    for k in range(max_shift + 1):
        x = x0 + step * k
        i = block_at(index, chrom, x)
        if i is not None:
            return i, x
    return None


def hap_pos(idx, i, x):
    if idx["sign"][i] == 1:
        return int(idx["hap_start"][i] + (x - idx["start"][i]))
    return int(idx["hap_end"][i] - 1 - (x - idx["start"][i]))


def gap_sizes(idx, a):
    """(GRCh38 gap, haplotype gap, haplotype start, haplotype end) between consecutive blocks a and a + 1."""
    ref_gap = int(idx["start"][a + 1] - idx["end"][a])
    if idx["sign"][a] == 1:
        hap_s, hap_e = int(idx["hap_end"][a]), int(idx["hap_start"][a + 1])
    else:
        hap_s, hap_e = int(idx["hap_end"][a + 1]), int(idx["hap_start"][a])
    return ref_gap, hap_e - hap_s, hap_s, hap_e


class Gap:
    """An indel between consecutive blocks a and a + 1 of one segment, with its range of equivalent positions."""

    def __init__(self, idx, a, chrom, contig, ref, hap, max_dist):
        self.ref_gap, self.hap_gap, hap_s, hap_e = gap_sizes(idx, a)
        self.g0, self.g1 = int(idx["end"][a]), int(idx["start"][a + 1])  # GRCh38 position(s) of the indel
        self.size = max(self.ref_gap, self.hap_gap)
        hap_seq = hap.fetch(contig, hap_s, hap_e).upper() if self.hap_gap > 0 else ""
        if hap_seq and idx["sign"][a] == -1:
            hap_seq = revcomp(hap_seq)
        w0 = max(int(idx["start"][a]), self.g0 - max_dist)
        w1 = min(int(idx["end"][a + 1]), self.g1 + max_dist)
        win = ref.fetch(chrom, w0, w1).upper()  # aligned GRCh38 sequence around the indel
        self.lo, self.hi = self.g0, self.g1
        if self.ref_gap <= 0 and self.hap_gap <= 0:
            self.kind, self.seq = "none", ""
        elif self.ref_gap > 0 and self.hap_gap > 0:
            self.kind = "complex"
            self.seq = hap_seq if self.hap_gap >= self.ref_gap else win[self.g0 - w0:self.g1 - w0]
        elif self.hap_gap > 0:
            # insertion S at g: equivalent at g + k iff ref[g + i] == S[i mod L] for i < k (and mirrored leftward)
            self.kind, self.seq, s, n = "ins", hap_seq, hap_seq, len(hap_seq)
            k = 0
            while self.g0 + k < w1 and win[self.g0 + k - w0] == s[k % n]:
                k += 1
            self.hi = self.g0 + k
            k = 0
            while self.g0 - k - 1 >= w0 and win[self.g0 - k - 1 - w0] == s[(n - 1 - k) % n]:
                k += 1
            self.lo = self.g0 - k
        else:
            # deletion of ref[g0:g1]: equivalent to ref[g0+k:g1+k] iff ref[g0+i] == ref[g1+i] for i < k
            self.kind, self.seq = "del", win[self.g0 - w0:self.g1 - w0]
            k = 0
            while self.g1 + k < w1 and win[self.g0 + k - w0] == win[self.g1 + k - w0]:
                k += 1
            self.hi = self.g1 + k
            k = 0
            while self.g0 - k - 1 >= w0 and win[self.g0 - k - 1 - w0] == win[self.g1 - k - 1 - w0]:
                k += 1
            self.lo = self.g0 - k

    def distance(self, s, e):
        """Distance from where minimap2 placed the indel to locus [s, e) (0 if it lies in or touches it)."""
        if self.g0 <= e and self.g1 >= s:
            return 0
        return s - self.g1 if self.g1 < s else self.g0 - e


def assign_gaps(index, contigs, loci, arrays, ref, hap, args):
    """Assign each indel near a catalog locus to one locus. Returns {(chrom, a): (locus id, Gap)}."""
    assigned = {}
    for chrom, idx in index.items():
        if chrom not in arrays:
            continue
        starts, ends, lids, max_len = arrays[chrom]
        seg = idx["segment"]
        for a in range(len(seg) - 1):
            if seg[a] != seg[a + 1]:
                continue
            g0, g1 = idx["end"][a], idx["start"][a + 1]
            lo_i = bisect.bisect_left(starts, g0 - args.max_shift_distance - max_len)
            hi_i = bisect.bisect_right(starts, g1 + args.max_shift_distance)
            near = [k for k in range(lo_i, hi_i) if ends[k] >= g0 - args.max_shift_distance]
            if not near:
                continue
            gap = Gap(idx, a, chrom, contigs[int(idx["contig"][a])], ref, hap, args.max_shift_distance)
            cands = [k for k in near if starts[k] <= gap.hi and ends[k] >= gap.lo]
            if not cands:
                continue
            best = min(cands, key=lambda k: (classify(gap.seq, motifs_of(loci[lids[k]][3]), args) != "STR",
                                             gap.distance(int(starts[k]), int(ends[k])),
                                             int(ends[k] - starts[k]), int(starts[k])))
            assigned[(chrom, a)] = (lids[best], gap)
    return assigned


def normalize_left(idx, i, x, chrom, start, lid, assigned, ref):
    """Move the left anchor past indels assigned to this locus that lie just left of it.

    Returns (block, anchor position, extra): extra is the number of haplotype bases between the anchor's block and
    the locus start that stay outside the interval.
    """
    extra = 0
    # Aligned sequence between the indel just before block i and the locus start (present on the haplotype too)
    between = ref.fetch(chrom, int(idx["start"][i]), min(int(idx["end"][i]), start)).upper()
    if x < start - 1:  # the flank base is deleted; shift that deletion into the locus if it belongs to this locus
        owner = assigned.get((chrom, i))
        k = start - int(idx["end"][i])
        if owner and owner[0] == lid and owner[1].kind == "del" and owner[1].hi - owner[1].g1 >= k:
            extra = k
            between += ref.fetch(chrom, int(idx["end"][i]), int(idx["end"][i]) + k).upper()
    while i > 0 and idx["segment"][i - 1] == idx["segment"][i]:
        owner = assigned.get((chrom, i - 1))
        if not owner or owner[0] != lid or owner[1].kind != "ins" or owner[1].hi < start:
            break
        extra = len(between)
        i, x = i - 1, int(idx["end"][i - 1]) - 1
        between = ref.fetch(chrom, int(idx["start"][i]), int(idx["end"][i])).upper() + between
    return i, x, extra


def normalize_right(idx, j, x, chrom, end, lid, assigned, ref):
    """Move the right anchor past indels assigned to this locus that lie just right of it.

    Returns (block, anchor position, extra): extra is the number of haplotype bases between the locus end and the
    anchor's block that stay outside the interval.
    """
    extra = 0
    n = len(idx["start"])
    between = ref.fetch(chrom, max(int(idx["start"][j]), end), int(idx["end"][j])).upper()
    if x > end:  # the flank base is deleted; shift that deletion into the locus if it belongs to this locus
        owner = assigned.get((chrom, j - 1))
        if owner and owner[0] == lid and owner[1].kind == "del" and owner[1].lo <= end - (owner[1].g1 - owner[1].g0):
            k = int(idx["start"][j]) - end
            extra = k
            between = ref.fetch(chrom, int(idx["start"][j]) - k, int(idx["start"][j])).upper() + between
    while j + 1 < n and idx["segment"][j + 1] == idx["segment"][j]:
        owner = assigned.get((chrom, j))
        if not owner or owner[0] != lid or owner[1].kind != "ins" or owner[1].lo > end:
            break
        extra = len(between)
        j, x = j + 1, int(idx["start"][j + 1])
        between = between + ref.fetch(chrom, int(idx["start"][j]), int(idx["end"][j])).upper()
    return j, x, extra


def nice(reason):
    return reason.replace("_", " ").capitalize()


def lift(index, reasons, contigs, ref, hap, assigned, lid, chrom, start, end, motifs, args):
    """Return (result, indels): result is (contig index, start, end, strand) or an unmapped reason."""
    left = find_flank(index, chrom, start - 1, -1, args.max_anchor_shift)
    right = find_flank(index, chrom, end, 1, args.max_anchor_shift)
    if left is None or right is None:
        labels = []
        for flank, x in ((left, start - 1), (right, end)):
            if flank is None:
                label = nice(reason_at(reasons, chrom, x))
                if label not in labels:
                    labels.append(label)
        return " / ".join(labels) + " in haplotype", []
    idx = index[chrom]
    (i, xl), (j, xr) = left, right
    if idx["segment"][i] != idx["segment"][j] or j < i:
        return SPLIT, []
    contig = contigs[int(idx["contig"][i])]
    i, xl, extra_l = normalize_left(idx, i, xl, chrom, start, lid, assigned, ref)
    j, xr, extra_r = normalize_right(idx, j, xr, chrom, end, lid, assigned, ref)

    # Classify every indel between the final flanks
    indels = []
    for a in range(i, j):
        gap = assigned.get((chrom, a), (None, None))[1] or Gap(idx, a, chrom, contig, ref, hap, 0)
        if gap.kind != "none":
            indels.append((gap.kind, gap.size, classify(gap.seq, motifs, args)))

    hl, hr = hap_pos(idx, i, xl), hap_pos(idx, j, xr)
    if idx["sign"][i] == 1:
        new_start, new_end = hl + 1 + extra_l, hr - extra_r
    else:
        new_start, new_end = hr + 1 + extra_r, hl - extra_l
    result = (int(idx["contig"][i]), new_start, new_end, "+" if idx["sign"][i] == 1 else "-")
    non_repeat = [ind for ind in indels if ind[2] == "non_repeat"]
    if new_end < new_start:
        return SPLIT, indels
    if non_repeat:
        return (DELETION if max(non_repeat, key=lambda ind: ind[1])[0] == "del" else INSERTION), indels, result
    if any(ind[2] == "compound" for ind in indels):
        return COMPOUND, indels, result
    if new_end == new_start:
        return REPEAT_DELETED, indels, result
    if new_end - new_start > args.max_hifi_length:
        return TOO_LONG, indels, result
    return result, indels


def main():
    args = parse_args()
    index, contigs = load_blocks(args.blocks)
    reasons = load_reasons(args.non_one_to_one)
    hap = Fasta(args.hap_fasta, args.hap_fai)
    ref = Fasta(args.ref_fasta, args.ref_fasta + ".fai")
    loci, arrays = load_catalog(args.catalog)
    assigned = assign_gaps(index, contigs, loci, arrays, ref, hap, args)
    print(f"Indels near catalog loci assigned to a locus: {len(assigned)}", file=sys.stderr)

    counts = Counter()
    with open(args.stranded, "w") as strd, open(args.converted, "w") as conv, open(args.unmapped, "w") as unm, \
            open(args.details, "w") as det:
        det.write("id\tGRCh38_chrom\tGRCh38_start\tGRCh38_end\tstatus\thap_contig\thap_start\thap_end\tstrand\t"
                  "GRCh38_length\thap_length\tlength_change\tn_indels\tlargest_indel\tindels\n")
        for lid, (chrom, start, end, info, fields) in enumerate(loci):
            out = lift(index, reasons, contigs, ref, hap, assigned, lid, chrom, start, end, motifs_of(info), args)
            result, indels = out[0], out[1]
            position = out[2] if len(out) > 2 else (result if not isinstance(result, str) else None)
            status = "Converted" if not isinstance(result, str) else result
            counts[status] += 1
            if position:
                ci, ns, ne, strand = position
                hap_cols = [contigs[ci], str(ns), str(ne), strand, str(end - start), str(ne - ns),
                            str((ne - ns) - (end - start))]
            else:
                hap_cols = [".", ".", ".", ".", str(end - start), ".", "."]
            det.write("\t".join([info.split(";")[0].replace("ID=", ""), chrom, str(start), str(end), status]
                                + hap_cols + [str(len(indels)), str(max((ind[1] for ind in indels), default=0)),
                                              ";".join(f"{k}:{s}:{c}" for k, s, c in indels) or "."]) + "\n")
            if isinstance(result, str):
                unm.write(f"#{result}\n" + "\t".join(fields) + "\n")
                continue
            ci, new_start, new_end, strand = result
            contig = contigs[ci]
            strd.write(f"{contig}\t{new_start}\t{new_end}\t{info}\t0\t{strand}\n")
            conv.write(f"{contig}\t{new_start}\t{new_end}\t{strand_info(info, strand)}\n")

    total = sum(counts.values())
    for reason, n in counts.most_common():
        print(f"{reason}\t{n}\t{100 * n / total:.2f}%", file=sys.stderr)


if __name__ == "__main__":
    main()
