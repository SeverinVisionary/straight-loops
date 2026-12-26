"""Gives every interval and every end point of heights.py to check.py: open intervals at two heights each.
The certificates are made here by the first program (search/certificate.py); check.py, which judges them, shares no code with it.
usage: check_heights.py PART PARTS file.jsonl ..."""

import sys, json, os, tempfile, io, contextlib

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "search"))
import certificate, check
from heights import between, rat

i, n = map(int, sys.argv[1:3])
R = [d for f in sys.argv[3:] for d in map(json.loads, open(f)) if "cell" in d]
seen = {}
[seen.setdefault(json.dumps(d["cell"]), d) for d in R]
R = list(seen.values())
T = tempfile.mkdtemp()
m = 0
worst = 1.0
for d in R[i::n]:
    c = certificate.cert("box:%d,%d,%d,%d" % tuple(d["h"]))
    assert len(c["loops"]) == d["count"] and sum(c["copies"]) == d["loops"]
    l, u = map(tuple, d["cell"])
    hs = [tuple(d["h"])] + ([rat(between(l, tuple(d["h"])))] if l != u else [])
    for h in hs:
        c["h"] = h
        p = os.path.join(T, "c.json")
        json.dump(c, open(p, "w"))
        with contextlib.redirect_stdout(io.StringIO()):
            q = check.main(p)
        m += 1
        worst = min(worst, q)
print(
    "part",
    i,
    "cells",
    len(R[i::n]),
    "of",
    len(R),
    "heights checked",
    m,
    "OK; smallest bound %.1e" % worst,
    flush=True,
)
