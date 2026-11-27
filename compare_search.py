#!/usr/bin/env python3
"""Compare an output of els.c (bound 13) with exceptions_bound13.csv.

    ./els 2 K1 64 99 0 13 > search.txt
    python compare_search.py search.txt exceptions_bound13.csv K1

The pairs printed by the search must be exactly the pairs of the list with k < K1.
Python 3 standard library.
"""
import csv
import re
import sys


def main():
    out, listfile, k1 = sys.argv[1], sys.argv[2], int(sys.argv[3])
    found, done = set(), None
    for line in open(out):
        mo = re.match(r"COUNTEREXAMPLE N=(\d+) k=(\d+)", line)
        if mo:
            found.add((int(mo.group(1)), int(mo.group(2))))
        if line.startswith("DONE"):
            done = line.strip()
    listed = {(int(r["N"]), int(r["k"])) for r in csv.DictReader(open(listfile)) if int(r["k"]) < k1}
    print(done)
    print("search: %d pairs; list (k < %d): %d pairs" % (len(found), k1, len(listed)))
    for name, s in (("only in the search output", found - listed), ("only in the list", listed - found)):
        if s:
            print("%s: %s" % (name, sorted(s)))
    ok = done is not None and "bound max(N/k, 13)" in done and found == listed
    print("SEARCH AND LIST AGREE" if ok else "MISMATCH")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
