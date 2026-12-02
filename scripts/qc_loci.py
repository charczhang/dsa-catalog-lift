#!/usr/bin/env python3
"""Step 5: QC of every converted locus, then the final catalog.

Checks on each locus converted in step 2:
  round trip   the haplotype flanks of the converted interval (extract_hap_flanks.py, oriented like GRCh38) are mapped
               back to GRCh38. Each must have a unique, high-identity hit (same criteria as step 3), on the locus's
               GRCh38 chromosome and "+" strand, and must return the original GRCh38 coordinates: each flank is
               anchored at its last aligned base facing the locus (bases minimap2 left unaligned there widen the
               allowed range rather than being extrapolated, as in step 3), and the original start and end must lie
               within the range the anchors allow, give or take --tolerance bp. Flanks whose aligned parts overlap are
               inside a tandem array and fail.
  flanks       the --flank-check-length bp of haplotype sequence on each side of the interval (strand-adjusted)
               match GRCh38's flanks with at most --max-flank-edits edits per side (edit distance: mismatches,
               insertions and deletions, so a single-base indel next to the locus counts as 1-2 edits rather than
               shifting every position after it).
  motif        the interval, read on the contig as written, contains >= 2 consecutive copies of the strand-adjusted
               motif (any rotation). Loci whose GRCh38 sequence has no 2 consecutive copies either (very short
               loci) are "not testable" and pass. For non-palindromic motifs, the reverse complement must not fit
               better (which would mean the strand adjustment is wrong).

Final catalog: loci not flagged in step 4 (so converted and confirmed by step 3) that pass all three checks.

Outputs:
  --table    one row per catalog locus: step 4 flags, each QC result, and whether it is in the final catalog
  --final    final converted loci: 4-column BED in haplotype coordinates (motifs on the contig's strand; TRGT input)
  --unmapped every other catalog locus: a "#<reason>" line followed by the original 4-column GRCh38 line. The reason
             is the step 4 flags (e.g. "not_converted: Compound repeat in haplotype", "not_confirmed: ...",
             "near_contig_end"), or, for unflagged loci, the step 5 checks that failed ("QC failed: round trip: ...;
             flanks: ...")
  --summary  counts for this haplotype (one row per category)
"""

import argparse
import re
import sys
from collections import Counter

from flank_check import anchors, flank_status, outside, read_flank_alignments
from lift_catalog import Fasta, revcomp, strand_info


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--catalog", required=True)
    p.add_argument("--stranded", required=True, help="step 2 converted 6-column BED")
    p.add_argument("--flags", required=True, help="step 4 flag table")
    p.add_argument("--roundtrip-paf", required=True, help="haplotype flanks mapped back to GRCh38")
    p.add_argument("--ref-fasta", required=True)
    p.add_argument("--hap-fasta", required=True)
    p.add_argument("--hap-fai", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--haplotype", required=True)
    p.add_argument("--table", required=True)
    p.add_argument("--final", required=True)
    p.add_argument("--unmapped", required=True)
    p.add_argument("--summary", required=True)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--near-equal-ratio", type=float, default=0.95)
    p.add_argument("--max-divergence", type=float, default=0.02)
    p.add_argument("--min-coverage", type=float, default=0.9)
    p.add_argument("--tolerance", type=int, default=10, help="allowed round-trip boundary difference [10]")
    p.add_argument("--flank-check-length", type=int, default=10)
    p.add_argument("--max-flank-edits", type=int, default=2)
    return p.parse_args()


def copies_fraction(seq, motifs):
    """Fraction of seq in runs of >= 2 consecutive copies of any motif, any rotation (one strand only)."""
    seq = seq.upper()
    if not seq:
        return 0.0
    covered = bytearray(len(seq))
    for motif in motifs:
        m = motif.upper()
        for unit in {m[i:] + m[:i] for i in range(len(m))}:
            for hit in re.finditer(f"(?=((?:{unit}){{2,}}))", seq):
                covered[hit.start():hit.start() + len(hit.group(1))] = b"\x01" * len(hit.group(1))
    return sum(covered) / len(seq)


def edit_distance(a, b):
    """Levenshtein distance (mismatches, insertions and deletions) between two short sequences."""
    prev = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cur = [i]
        for j, y in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (x != y)))
        prev = cur
    return prev[-1]


def motifs_of(info):
    for field in info.split(";"):
        if field.startswith("MOTIFS="):
            return field[len("MOTIFS="):].split(",")
    return []


def roundtrip(alns, locus_id, chrom, start, end, args):
    """(status, diff_start, diff_end) for the haplotype flanks mapped back to GRCh38."""
    left, l_status, _ = flank_status(alns.get((locus_id, "L")), args)
    right, r_status, _ = flank_status(alns.get((locus_id, "R")), args)
    bad = [f"left flank {l_status}"] * (l_status != "ok") + [f"right flank {r_status}"] * (r_status != "ok")
    if bad:
        return "fail: " + "; ".join(bad), ".", "."
    if left.contig != chrom or right.contig != chrom:
        return "fail: maps to another chromosome", ".", "."
    if left.strand != "+" or right.strand != "+":
        return "fail: maps to the opposite strand", ".", "."
    status, rng = anchors(left, right)
    if not rng:
        return f"fail: {status}", ".", "."
    lo, hi, clip_start, clip_end = rng
    diff = (outside(start, lo, lo + clip_start), outside(end, hi - clip_end, hi))
    if max(abs(diff[0]), abs(diff[1])) > args.tolerance:
        return f"fail: returns {max(abs(diff[0]), abs(diff[1]))} bp away", str(diff[0]), str(diff[1])
    return "pass", str(diff[0]), str(diff[1])


def main():
    args = parse_args()
    ref, hap = Fasta(args.ref_fasta, args.ref_fasta + ".fai"), Fasta(args.hap_fasta, args.hap_fai)
    alns = read_flank_alignments(args.roundtrip_paf)
    converted = {}
    with open(args.stranded) as f:
        for line in f:
            c, s, e, info, _, strand = line.rstrip("\n").split("\t")[:6]
            converted[info.split(";")[0].replace("ID=", "")] = (c, int(s), int(e), strand)
    flags = {}
    with open(args.flags) as f:
        header = next(f).rstrip("\n").split("\t")
        for line in f:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            flags[row["id"]] = row

    counts = Counter()
    k = args.flank_check_length
    with open(args.catalog) as cat, open(args.table, "w") as tab, open(args.final, "w") as fin, \
            open(args.unmapped, "w") as unm:
        tab.write("id\tGRCh38_chrom\tGRCh38_start\tGRCh38_end\tflagged\tflags\tregion_types\troundtrip\t"
                  "roundtrip_diff_start\troundtrip_diff_end\tflanks\tflank_edits\tmotif\tmotif_fraction\t"
                  "qc_pass\tfinal\n")
        for line in cat:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start, end, info = line.rstrip("\n").split("\t")[:4]
            start, end = int(start), int(end)
            locus_id = info.split(";")[0].replace("ID=", "")
            fl = flags.get(locus_id, {})
            counts["catalog loci"] += 1
            pos = converted.get(locus_id)
            if not pos:
                rt, rtd, flank_res, flank_mm, motif_res, mf, qc = "NA", (".", "."), "NA", ".", "NA", ".", "NA"
            else:
                counts["converted (step 2)"] += 1
                c, s, e, strand = pos
                rt, d0, d1 = roundtrip(alns, locus_id, chrom, start, end, args)
                rtd = (d0, d1)

                # flanks: haplotype sequence next to the interval, read like GRCh38, vs GRCh38's own flanks
                before, after = hap.fetch(c, s - k, s), hap.fetch(c, e, e + k)
                h_left, h_right = (before, after) if strand == "+" else (revcomp(after), revcomp(before))
                r_left, r_right = ref.fetch(chrom, start - k, start).upper(), ref.fetch(chrom, end, end + k).upper()
                mm = (edit_distance(h_left, r_left), edit_distance(h_right, r_right))
                flank_res = "pass" if max(mm) <= args.max_flank_edits else "fail"
                flank_mm = f"{mm[0]},{mm[1]}"

                # motif: strand-adjusted motif present in the interval as written on the contig
                motifs = motifs_of(info)
                adjusted = [m if strand == "+" else revcomp(m) for m in motifs]
                seq = hap.fetch(c, s, e)
                fwd, rev = copies_fraction(seq, adjusted), copies_fraction(seq, [revcomp(m) for m in adjusted])
                palindromic = all(revcomp(m) in {m[i:] + m[:i] for i in range(len(m))} for m in adjusted)
                if copies_fraction(ref.fetch(chrom, start, end), motifs) == 0:
                    motif_res = "not testable"
                elif fwd == 0:
                    motif_res = "fail: motif not present"
                elif not palindromic and rev > fwd:
                    motif_res = "fail: fits the opposite strand better"
                else:
                    motif_res = "pass"
                mf = f"{fwd:.2f}"
                qc = "pass" if rt == "pass" and flank_res == "pass" and motif_res in ("pass", "not testable") else "fail"
                for name, res in (("round trip", rt), ("flanks", flank_res), ("motif", motif_res)):
                    if res != "pass" and res != "not testable":
                        counts[f"QC fail: {name}"] += 1
            unflagged = fl.get("flagged") == "no"
            final = unflagged and qc == "pass"
            counts["not flagged (step 4)"] += unflagged
            counts["QC pass (step 5)"] += qc == "pass"
            counts["final catalog"] += final
            tab.write("\t".join([locus_id, chrom, str(start), str(end), fl.get("flagged", "."), fl.get("flags", "."),
                                 fl.get("region_types", "."), rt, rtd[0], rtd[1], flank_res, flank_mm, motif_res,
                                 mf, qc, "yes" if final else "no"]) + "\n")
            if final:
                c, s, e, strand = pos
                fin.write(f"{c}\t{s}\t{e}\t{strand_info(info, strand)}\n")
            else:
                if not unflagged:
                    reason = fl.get("flags", "not in the step 4 flag table")
                else:
                    failed = [f"round trip: {rt.replace('fail: ', '')}"] * (rt != "pass")
                    failed += [f"flanks: {flank_mm} edits"] * (flank_res != "pass")
                    failed += [f"motif: {motif_res.replace('fail: ', '')}"] * (motif_res not in ("pass", "not testable"))
                    reason = "QC failed: " + "; ".join(failed)
                unm.write(f"#{reason}\n{chrom}\t{start}\t{end}\t{info}\n")

    order = ["catalog loci", "converted (step 2)", "not flagged (step 4)", "QC pass (step 5)", "final catalog"]
    with open(args.summary, "w") as out:
        out.write("sample\thaplotype\tcategory\tloci\n")
        for key in order + sorted(k for k in counts if k not in order):
            out.write(f"{args.sample}\t{args.haplotype}\t{key}\t{counts[key]}\n")
            print(f"{key}\t{counts[key]}", file=sys.stderr)


if __name__ == "__main__":
    main()
