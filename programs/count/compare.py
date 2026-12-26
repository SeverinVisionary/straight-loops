"""Third count of the loops on the boxes 1 x 1 x h: every entry of Table 2 and 21 heights above 2, with two length limits each;
also the number of loops through a single vertex, up to symmetry.
usage: compare.py PROGRAM      PROGRAM is count.cpp, compiled"""

import math, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

r2, r3, g = 2**0.5, 3**0.5, (5**0.5 - 1) / 2
table = {
    81: [1 / 8],
    78: [0.13, 0.14],
    70: [1 / 7],
    68: [0.15, 0.16],
    56: [1 / 6],
    53: [0.17, 0.19],
    49: [1 / 5],
    48: [0.21, 0.24],
}
table |= {40: [1 / 4], 38: [0.26, 0.32], 34: [1 / 3, r2 - 1], 33: [0.34, 0.41, 1.01, 1.2, 1.41], 35: [0.42, 0.49]}
table |= {
    31: [1 / 2, g, 1.42, 1.5, 1.73],
    30: [0.51, 0.61, 1, r3],
    32: [0.62, 0.8, 0.99, r2],
    29: [1.74, 1.9, 1.99, 2],
}
want = [(h, n) for n, hs in table.items() for h in hs]
for h in (2.01, 2.3, 2.5, 2.99, 3, 3.01, 3.5, 4, 4.2, 5, 5.7, 6, 6.5, 7, 7.9, 8, 8.5, 9, 10.3, 12, 15.5):
    want.append((h, 18 + math.floor(h) + 4 * math.ceil(h)))


def single(h):  # loops through one vertex: from sqrt 2 - 1 to 1 one, from 1 to sqrt 3 two, from sqrt 3 (included) to 2 one, no other
    e = 1e-9
    return 2 if 1 + e < h < r3 - e else 1 if r2 - 1 + e < h < 1 - e or r3 - e < h < 2 - e else 0


def run(row):
    h, n = row
    out = []
    for length in (max(20, 3 * h + 8), max(28, 4 * h + 12)):
        text = subprocess.run([sys.argv[1], "box:%.17g" % h, str(length)], capture_output=True, text=True).stdout
        one = re.search(r"by corners:.*?\b1:(\d+)", text)
        out.append((int(re.search(r"up to symmetry (\d+)", text)[1]), int(one[1]) if one else 0))
    return h, n, out


bad = 0
with ThreadPoolExecutor(4) as pool:
    for h, n, out in pool.map(run, want):
        if out != [(n, single(h))] * 2:
            bad += 1
            print("DIFFERENT at h =", h, "expected", (n, single(h)), "counted", out)
print(len(want), "boxes counted, different from the paper:", bad)
sys.exit(bad > 0)
