"""Puts the output of heights.py together: checks that the intervals leave no gap, compares the numbers with Theorem 2 (h > 2)
and prints where the list of loops changes.   usage: height_table.py file.jsonl ..."""

import json, math, sys
from fractions import Fraction
from heights import cmp

R = [json.loads(l) for f in sys.argv[1:] for l in open(f)]
R = [d for d in R if "cell" in d]
from functools import cmp_to_key

t = lambda x: tuple(x)
P = {t(d["cell"][0]): d for d in R if d["cell"][0] == d["cell"][1]}
O = {t(d["cell"][0]): d for d in R if d["cell"][0] != d["cell"][1]}
pts = sorted(P, key=cmp_to_key(cmp))
seq = []
for i, p in enumerate(pts):
    seq.append(P[p])
    if i + 1 < len(pts):
        assert t(O[p]["cell"][1]) == pts[i + 1], (p, pts[i + 1])
        seq.append(O[p])
assert len(O) == len(pts) - 1
two = (2, 0, 1, 0)
for d in seq:  # Theorem 2: 18 + floor(h) + 4 ceil(h); no whole number lies inside an interval
    a, b = map(tuple, d["cell"])
    if cmp(a, two) > 0 or (a == two and a != b):
        x = Fraction(*d["h"][::2]) if not d["h"][1] else None
        if x is None:
            p, q, r, D = d["h"]
            f = math.floor((p + q * D**0.5) / r)
            c = f + 1
        else:
            f, c = math.floor(x), math.ceil(x)
        if a != b:
            n = math.floor((a[0] + a[1] * a[3] ** 0.5) / a[2] + 1e-9)
            assert cmp(b, (n + 1, 0, 1, 0)) <= 0 and cmp(a, (n, 0, 1, 0)) >= 0 and f == n
        assert d["count"] == 18 + f + 4 * c, d["h"]
print("all heights above 2 agree with 18 + floor(h) + 4 ceil(h)")
print("covered without gap from", pts[0], "to", pts[-1], "(p,q,r,D) = (p+q sqrt D)/r;", len(O), "cells")


def show(x):
    p, q, r, D = x
    return "%s%s = %.5f" % (
        ("(%d%+d sqrt%d)/%d" % (p, q, D, r)) if q else ("%d/%d" % (p, r)),
        "",
        (p + q * D**0.5) / r,
    )


i = 0
while i < len(seq):
    j = i
    while j + 1 < len(seq) and seq[j + 1]["names"] == seq[i]["names"]:
        j += 1
    a, b = seq[i]["cell"][0], seq[j]["cell"][1]
    pa, pb = seq[i]["cell"][0] == seq[i]["cell"][1], seq[j]["cell"][0] == seq[j]["cell"][1]
    print(
        "%-46s"
        % (("h = " + show(a)) if a == b else ("[" if pa else "(") + show(a) + ", " + show(b) + ("]" if pb else ")")),
        "count",
        seq[i]["count"],
        "with one corner",
        seq[i]["one"],
        "copies",
        seq[i]["loops"],
    )
    i = j + 1
