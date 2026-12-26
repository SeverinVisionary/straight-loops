"""Boxes 1 x 1 x h for all heights h from LO to HI.   usage: heights.py LO HI out.jsonl     (LO, HI fractions)
Each run of loops.py notes every polynomial in h whose sign it used; its list holds up to the nearest root of one of them.
The gaps between such intervals are filled in the same way, and every end point is run on its own."""

import sys, json, time
from fractions import Fraction as Q
from math import isqrt, gcd
import loops


def norm(p, q, w, D):  # (p + q sqrt D)/w in a unique form
    if q and D:
        f = 2
        while f * f <= D:
            while D % (f * f) == 0:
                D //= f * f
                q *= f
            f += 1
        if D == 1:
            p += q
            q = 0
    if not q or not D:
        q = 0
        D = 0
    if w < 0:
        p, q, w = -p, -q, -w
    g = gcd(p, q, w)
    return (p // g, q // g, w // g, D)


def roots(k):
    c, b, a = k
    if a == 0:
        return [norm(-c, 0, b, 0)] if b else []
    D = b * b - 4 * a * c
    if D < 0:
        return []
    return [norm(-b, e, 2 * a, D) for e in ((1, -1) if D else (0,))]


def approx(x, n):  # floor(x * 10^n) up to an error of 2
    p, q, w, D = x
    r = isqrt(q * q * D * 100**n)
    return (p * 10**n + (r if q > 0 else -r)) // w


def cmp(x, y):
    if x == y:
        return 0
    n = 20
    while abs(approx(x, n) - approx(y, n)) < 6:
        n *= 2
    return 1 if approx(x, n) > approx(y, n) else -1


def rat(x):
    return (x.numerator, 0, x.denominator, 0)


def between(x, y):  # simplest rational strictly between
    n = 20
    while approx(y, n) - approx(x, n) < 100:
        n *= 2
    a, b = Q(approx(x, n) + 4, 10**n), Q(approx(y, n) - 4, 10**n)

    def simple(a, b):
        f = a.numerator // a.denominator
        if f == a:
            return Q(f)
        if f + 1 <= b:
            return Q(f + 1)
        return f + 1 / simple(1 / (b - f), 1 / (a - f))

    m = (a + b) / 2
    e = (b - a) / 4
    return simple(m - e, m + e)


def solve(h):
    S, L, certs, cnt, res, reps = loops.run("box:%d,%d,%d,%d" % h)
    names = sorted("|".join(sorted(min((sorted(loops.key(S, s, m) for s in p) for m in S.auts)))) for p, n in reps)
    return dict(
        h=h,
        val=approx(h, 9) / 1e9,
        count=len(reps),
        loops=len(res),
        one=sum(len(p) == 1 for p, _ in reps),
        names=names,
    ), list(S.K.log)


def main(lo, hi, path):
    out = open(path, "a")
    t = time.time()
    n = 0

    def emit(d):
        nonlocal n
        n += 1
        out.write(json.dumps(d) + "\n")
        out.flush()

    def point(x):
        d, _ = solve(x)
        d["cell"] = [x, x]
        emit(d)

    st = [(lo, hi)]
    pts = {lo, hi}
    while st:
        a, b = st.pop()
        h = rat(between(a, b))
        d, log = solve(h)
        l, u = a, b
        if any(r == h for k in log for r in roots(k)):  # the sample is itself an end point: split there
            pts.add(h)
            st += [(a, h), (h, b)]
            continue
        for k in log:
            for r in roots(k):
                c = cmp(r, h)
                assert c
                if c < 0 and cmp(r, l) > 0:
                    l = r
                if c > 0 and cmp(r, u) < 0:
                    u = r
        d["cell"] = [l, u]
        emit(d)
        for x, y in ((a, l), (u, b)):
            if x != y:
                st.append((x, y))
        pts |= {l, u}
    for x in sorted(pts):
        point(x)
    out.write(json.dumps(dict(done=[lo, hi], lines=n, seconds=round(time.time() - t))) + "\n")


if __name__ == "__main__":
    main(rat(Q(sys.argv[1])), rat(Q(sys.argv[2])), sys.argv[3])
