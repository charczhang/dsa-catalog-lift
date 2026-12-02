#!/usr/bin/env python3
"""Write runs of N (assembly gaps) in a FASTA as BED: <sequence> <start> <end> (0-based, half-open)."""

import argparse
import re

N_RUN = re.compile(rb"[Nn]+")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fasta", required=True)
    p.add_argument("--min-length", type=int, default=10, help="shortest N run reported [10]")
    p.add_argument("--output", required=True)
    return p.parse_args()


def main():
    args = parse_args()
    name, pos, open_start = None, 0, None  # open_start: start of an N run that reached the end of the last line

    with open(args.fasta, "rb") as f, open(args.output, "w") as out:
        def close(start, end):
            if end - start >= args.min_length:
                out.write(f"{name}\t{start}\t{end}\n")

        for line in f:
            if line.startswith(b">"):
                if open_start is not None:
                    close(open_start, pos)
                name, pos, open_start = line[1:].split()[0].decode(), 0, None
                continue
            line = line.rstrip(b"\r\n")
            if open_start is not None and not line[:1] in (b"N", b"n"):
                close(open_start, pos)  # the open run ended with the previous line
                open_start = None
            for m in N_RUN.finditer(line):
                start = open_start if (m.start() == 0 and open_start is not None) else pos + m.start()
                open_start = None
                if m.end() == len(line):
                    open_start = start  # may continue on the next line
                else:
                    close(start, pos + m.end())
            pos += len(line)
        if open_start is not None:
            close(open_start, pos)


if __name__ == "__main__":
    main()
