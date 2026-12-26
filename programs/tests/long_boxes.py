"""Builds every loop of Section 3 of the complete proof (the hand proof for boxes 1 x 1 x h with h > 2) from the slopes given there and compares them, one by
one, with the list of the search.   usage: long_boxes.py H ...      (fractions above 2)
Corners 0, 1, 2, 3 lie on the lower rim and 4, 5, 6, 7 above them. A point of a rim is given by its distance from corner 0 or 4.
"""

import math, os, sys
from fractions import Fraction as Q

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "search"))
import loops


def rows(h):
    """(row, top end 1, top end 2, slope 1, slope 2, corners passed on the top rim, corners passed on the lower rim); the corners passed
    on a rim run from traverse 1 to traverse 2"""
    out = []
    down, up = math.floor(h), math.ceil(h)
    for j in (1, 2, 3):  # E and E
        out.append(("E E", 0, j, Q(0), Q(0), list(range(1, j)), list(range(1, j))))
    for j, k, x1, x2 in ((1, 1, 2, 0), (1, 1, 1, -1), (1, 2, 1, 0), (1, 3, 0, 0), (2, 2, 0, 0)):
        b2 = j - x2  # the lower rim is followed from b2 to the right, up to b1
        out.append(("E E", 0, j, Q(x1) / h, Q(x2) / h, list(range(1, j)), list(range(b2 + 1, b2 + k))[::-1]))
    out.append(("E G", 0, 1, 1 / h, Q(0), [], []))
    out.append(("E G", 0, 2, Q(0), Q(0), [1], []))
    for j, x2 in ((1, 0), (1, -1), (2, 0)):
        out.append(("E M", 0, j, Q(3 - j + x2) / (h + 1), Q(x2) / h, list(range(1, j)), []))
    for k in range(0, down + 1):
        out.append(("G G", 0, 2, k / h, k / h, [], []))
    for k in range(0, up):
        t = Q(2 * k + 1) / (2 * h + 1)
        out.append(("G N", 0, 2, t, t, [], []))
    for x in range(0, up):
        out.append(("G M", 0, 2, Q(x + 1) / (h + 1), x / h, [], []))
    for x in range(-1, up):
        t = Q(x + 2) / (h + 2)
        out.append(("M M", 0, -1 - t, x / h, t, [], []))
    for k in range(1, up + 1):
        t = Q(k) / (h + 1)
        out.append(("M M'", 0, -1 - t, t, t, [], []))
    t = 1 / (h + 1)
    out.append(("M M'", 0, -1 - t, -t, t, [], []))
    return out


def cycle(h, row):
    """corners and crossed sides of the loop, in order"""
    _, a1, a2, t1, t2, top, low = row

    def rim(x, base):
        k = math.floor(x)
        c = [base + k % 4, base + (k + 1) % 4]
        return (c[0],) if x == k else tuple(sorted(c))

    def traverse(a, t):  # from the top rim to the lower one
        b = a - h * t
        cut = [k for k in range(math.floor(min(a, b)) + 1, math.ceil(max(a, b)))]
        return [rim(a, 4)] + [(k % 4, 4 + k % 4) for k in (cut if b > a else cut[::-1])] + [rim(b, 0)]

    return traverse(a1, t1) + [rim(k, 0) for k in low] + traverse(a2, t2)[::-1] + [rim(k, 4) for k in top[::-1]]


def name(marks):
    """the loop as a set of segments, written as loops.key does"""
    start = next(i for i, m in enumerate(marks) if len(m) == 1)
    marks = marks[start:] + marks[:start] + [marks[start]]
    out = []
    part = [marks[0]]
    for m in marks[1:]:
        part.append(m)
        if len(m) == 1:
            out.append(part)
            part = [m]
    return out


def canonical(S, segments):
    def one(s, g):
        w = [m if len(m) == 1 else tuple(sorted(g[x] for x in m)) for m in s]
        a = (g[s[0][0]], *w[1:-1], g[s[-1][0]])
        return min(repr(a), repr(a[::-1]))

    return min(tuple(sorted(one(s, g) for s in segments)) for g in S.auts)


def main():
    for text in sys.argv[1:]:
        h = Q(text)
        assert h > 2
        S, _, _, _, _, reps = loops.run("box:" + text)
        search = {min(tuple(sorted(loops.key(S, s, g) for s in p)) for g in S.auts) for p, _ in reps}
        hand = [
            canonical(S, name([(4,), (5,), (6,), (7,)])),
            canonical(S, name([(c,) for c in (4, 5, 1, 2, 6, 7, 3, 0)])),
        ]
        hand += [canonical(S, name(cycle(h, r))) for r in rows(h)]
        assert (
            len(hand) == len(set(hand)) == len(search) == 18 + math.floor(h) + 4 * math.ceil(h)
            and set(hand) == search
        ), text
        print("h =", text, ":", len(hand), "loops built from the table, the same as those found by the search")


if __name__ == "__main__":
    main()
