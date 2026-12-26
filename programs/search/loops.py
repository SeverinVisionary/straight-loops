"""First program: the list of all loops on a solid (Section 4 of the complete proof). Whole numbers only; no decimals are used.
usage: loops.py cube|octa|icosa|dodeca|box:H [all]
H = 5/4, or p,q,r,D for the height (p + q sqrt D)/r; the box is 1 x 1 x H. With "all", every corner is searched on its own,
instead of one corner of each kind."""

import sys, json, time
from fractions import Fraction as Q
from math import isqrt, gcd

sys.setrecursionlimit(100000)


# ---- numbers: vectors are integer tuples, rot(v,k) turns by k*360/n degrees, cross/dot return signs
def sgn(x):
    return (x > 0) - (x < 0)


def sgn_sqrt(p, q, D):  # sign of p + q*sqrt(D)
    a, b = sgn(p), sgn(q)
    if D == 0 or b == 0:
        return a
    if a == b or a == 0:
        return b
    return a * sgn(p * p - q * q * D)


class Hex:  # x + y*w, w = 60 degrees
    n = 6
    zero = (0, 0)
    one = (1, 0)

    def rot1(s, v):
        return (-v[1], v[0] + v[1])

    def cross(s, a, b):
        return sgn(a[0] * b[1] - a[1] * b[0])

    def dot(s, a, b):
        return sgn(2 * a[0] * b[0] + 2 * a[1] * b[1] + a[0] * b[1] + a[1] * b[0])


class Dec:  # sum v[i] z^i, z = 72 degrees; rot1 = 36 degrees = -z^3
    n = 10
    zero = (0, 0, 0, 0)
    one = (1, 0, 0, 0)

    def z(s, v):
        a, b, c, d = v
        return (-d, a - d, b - d, c - d)

    def rot1(s, v):
        return tuple(-x for x in s.z(s.z(s.z(v))))

    def cross(s, a, b):  # sin72 : sin144 = phi : 1
        A = B = 0
        for i in range(4):
            for j in range(4):
                t = a[i] * b[j]
                d = (j - i) % 5
                if d == 1:
                    A += t
                elif d == 4:
                    A -= t
                elif d == 2:
                    B += t
                elif d == 3:
                    B -= t
        return sgn_sqrt(2 * B + A, A, 5)

    def dot(s, a, b):  # 2cos72 = phi-1, 2cos144 = -phi
        A = [0, 0, 0]
        for i in range(4):
            for j in range(4):
                d = (j - i) % 5
                A[min(d, 5 - d)] += a[i] * b[j]
        p, q = 2 * A[0] - A[1], A[1] - A[2]
        return sgn_sqrt(2 * p + q, q, 5)


class Sq:  # (x0+x1 h, y0+y1 h); every polynomial in h whose sign is used is logged
    n = 4
    zero = (0, 0, 0, 0)
    one = (1, 0, 0, 0)

    def __init__(s, h):
        s.h = h
        s.log = {}

    def rot1(s, v):
        return (-v[2], -v[3], v[0], v[1])

    def sign(s, c0, c1, c2):
        if c1 == 0 and c2 == 0:
            return sgn(c0)
        g = gcd(c0, c1, c2)
        k = (c0 // g, c1 // g, c2 // g)
        r = s.log.get(k)
        if r is None:
            p, q, w, D = s.h  # h=(p+q sqrtD)/w, w>0
            r = sgn_sqrt(k[0] * w * w + k[1] * w * p + k[2] * (p * p + q * q * D), k[1] * w * q + 2 * k[2] * p * q, D)
            s.log[k] = r
        return r

    def cross(s, a, b):
        return s.sign(
            a[0] * b[2] - a[2] * b[0],
            a[0] * b[3] + a[1] * b[2] - a[2] * b[1] - a[3] * b[0],
            a[1] * b[3] - a[3] * b[1],
        )

    def dot(s, a, b):
        return s.sign(
            a[0] * b[0] + a[2] * b[2],
            a[0] * b[1] + a[1] * b[0] + a[2] * b[3] + a[3] * b[2],
            a[1] * b[1] + a[3] * b[3],
        )


def parse_h(t):
    if "," in t:
        return tuple(map(int, t.split(",")))
    f = Q(t)
    return (f.numerator, 0, f.denominator, 0)


# ---- solids
def combinatorial(name):
    """faces as ccw corner lists, edge lengths as function"""
    if name == "tetra":
        return [[0, 1, 2], [0, 2, 3], [0, 3, 1], [1, 3, 2]]
    if name == "octa":
        return [[0, 1, 2], [0, 2, 3], [0, 3, 4], [0, 4, 1], [5, 2, 1], [5, 3, 2], [5, 4, 3], [5, 1, 4]]
    if name == "icosa" or name == "dodeca":
        T = [[0, 1 + i, 1 + (i + 1) % 5] for i in range(5)] + [[11, 6 + (i + 1) % 5, 6 + i] for i in range(5)]
        for i in range(5):
            j = (i + 1) % 5
            T += [[1 + i, 6 + i, 1 + j], [1 + j, 6 + i, 6 + j]]
        if name == "icosa":
            return T
        F = []
        nxt = {}  # around corner v: face with v,a,b is followed by the face with v,b,c
        for t, f in enumerate(T):
            for i in range(3):
                nxt[f[i], f[(i + 1) % 3]] = (t, f[(i + 2) % 3])
        for v in range(12):
            a = next(y for (x, y) in nxt if x == v)
            f = []
            b = a
            while True:
                t, b = nxt[v, b]
                f.append(t)
                if b == a:
                    break
            F.append(f)
        return F
    return [
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
        [4, 5, 6, 7],
        [3, 2, 1, 0],
    ]  # box, 0123 bottom, 4567 top


class Solid:
    def __init__(s, spec):
        name = spec.split(":")[0]
        s.name = spec
        s.F = F = combinatorial(name)
        s.K = K = (
            {"tetra": Hex, "octa": Hex, "icosa": Hex, "dodeca": Dec}[name]()
            if name in ("tetra", "octa", "icosa", "dodeca")
            else Sq(parse_h(spec.split(":")[1]) if ":" in spec else (1, 0, 1, 0))
        )
        s.nv = 1 + max(map(max, F))
        n = K.n
        s.cubic = name == "cube"

        def length(x, y):
            if K.n == 4 and not s.cubic and abs(x - y) == 4:
                return (0, 1, 0, 0)
            return K.one

        s.length = length
        s.own = {(f[i], f[(i + 1) % len(f)]): (k, i) for k, f in enumerate(F) for i in range(len(f))}
        assert len(s.own) == sum(map(len, F)) and all((b, a) in s.own for a, b in s.own)
        s.loc = []
        for f in F:
            m = len(f)
            turn = n // m
            p = K.zero
            c = []
            for i in range(m):
                c.append(p)
                p = s.add(p, s.rot(length(f[i], f[(i + 1) % m]), i * turn))
            assert p == K.zero
            s.loc.append(c)
        s.sec = []
        s.R = []
        s.T = []
        s.where = {}
        for v in range(s.nv):
            k, i = next((k, f.index(v)) for k, f in enumerate(F) if v in f)
            k0 = k
            r = 0
            S = []
            R = []
            while True:
                s.where[v, k] = len(S)
                S.append((k, i))
                R.append(r)
                m = len(F[k])
                u = F[k][i - 1]
                e = s.rot(s.sub(s.loc[k][i - 1], s.loc[k][i]), r)
                k, i = s.own[v, u]
                r = s.glue(k, i, (i + 1) % len(F[k]), e)
                if k == k0:
                    break
            s.sec.append(S)
            s.R.append(R)
            s.T.append(sum((len(F[k]) - 2) * n // (2 * len(F[k])) for k, _ in S) % n)
            assert (R[0] + s.T[-1] - r) % n == 0
        s.auts = s.automorphisms()

    def add(s, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(s, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def rot(s, v, k):
        for _ in range(k % s.K.n):
            v = s.K.rot1(v)
        return v

    def glue(s, k, i, j, e):  # rotation that turns side i->j of face k into e
        d = s.sub(s.loc[k][j], s.loc[k][i])
        for r in range(s.K.n):
            if d == e:
                return r
            d = s.K.rot1(d)
        raise AssertionError

    def automorphisms(s):
        out = []
        fs = {tuple(f[(i + t) % len(f)] for t in range(len(f))) for f in s.F for i in range(len(f))}
        rev = {tuple(reversed(f)) for f in fs}
        f0 = s.F[0]
        for tgt, allf in ((fs, fs), (rev, rev)):
            for g in tgt:
                if len(g) != len(f0):
                    continue
                m = dict(zip(f0, g))
                st = [f0]
                seen = {0}
                ok = True
                while st and ok:
                    f = st.pop()
                    for i in range(len(f)):
                        a, b = f[i], f[(i + 1) % len(f)]
                        k, j = s.own[b, a]
                        h = s.F[k]
                        h = h[j:] + h[:j]
                        im = next((x for x in allf if x[0] == m[b] and x[1] == m[a] and len(x) == len(h)), None)
                        if im is None:
                            ok = False
                            break
                        for x, y in zip(h, im):
                            if m.setdefault(x, y) != y:
                                ok = False
                        if k not in seen:
                            seen.add(k)
                            st.append(s.F[k])
                if ok and all(s.length(a, b) == s.length(m[a], m[b]) for a, b in s.own):
                    out.append(m)
        return out

    # directions at a corner v: (sector, vector in the development of the corner that starts with sector 0)
    def norm(s, v, k, d):  # direction along the last side of a sector belongs to the next sector
        S = s.sec[v]
        f, i = S[k]
        e = s.rot(s.sub(s.loc[f][i - 1], s.loc[f][i]), s.R[v][k])
        if s.K.cross(e, d) == 0:
            return (k + 1, d) if k + 1 < len(S) else (0, s.rot(d, -s.T[v]))
        return (k, d)

    def turn(s, v, d1, d2):  # sign(ccw angle from d1 to d2 minus 180), None if equal; total angle < 360
        c = s.K.cross(d1[1], d2[1]) if d1[0] == d2[0] else None
        if c == 0:
            return None
        after = d2[0] > d1[0] or (c is not None and c > 0)
        w = d2[1] if after else s.rot(d2[1], s.T[v])
        x = s.K.cross(d1[1], w)
        return -x if x else (0 if s.K.dot(d1[1], w) < 0 else (_ for _ in ()).throw(AssertionError()))

    def okpp(s, v, a, b):
        x, y = s.turn(v, a, b), s.turn(v, b, a)
        return x is not None and x <= 0 and y <= 0

    def okrange(s, v, A, B):  # A, B: (sector, lo, hi) with lo==hi for one direction; can the angles be right?
        pa, pb = A[1] == A[2], B[1] == B[2]
        if pa and pb:
            return s.okpp(v, A[1], B[1])
        if A[0] == B[0]:
            c = s.K.cross
            if (
                c(B[1][1], s.raw(v, A)) > 0 and c(A[1][1], s.raw(v, B)) > 0
            ):  # overlap: the angle is below the sector angle
                m = len(s.F[s.sec[v][A[0]][0]])
                n = s.K.n
                return s.T[v] - n // 2 < (m - 2) * n // (2 * m)
        x, y = s.turn(v, A[2], B[1]), s.turn(v, B[2], A[1])
        return (x is None or x < 0) and (y is None or y < 0)

    def raw(s, v, A):  # upper end of a range as a vector in the frame of its own sector
        return A[2][1] if A[2][0] == A[0] else (A[2][1] if A[2][0] else s.rot(A[2][1], s.T[v]))


# ---- strands: list of chords (face, in, out); positions on the face boundary: corner i -> 2i, side i -> 2i+1
def crossing(S, A, B, i, j):
    """must A and B meet (Lemma 5), where i, j are the last chords of a common stretch?"""
    f, a0, a1 = A[i]
    g, b0, b1 = B[j]
    if f != g:
        return False
    m = 2 * len(S.F[f])
    for x in (0, 1):
        for y in (0, 1):
            if A[i][1 + x] == B[j][1 + y]:
                e = A[i][1 + x]
                p, q = A[i][2 - x], B[j][2 - y]
                if e % 2 == 0 or p == q:
                    return False
                start = (p - e) % m < (q - e) % m
                di, dj = (1 if x else -1), (1 if y else -1)
                while True:
                    i += di
                    j += dj
                    if not (0 <= i < len(A) and 0 <= j < len(B)):
                        return False
                    f = A[i][0]
                    m = 2 * len(S.F[f])
                    assert f == B[j][0]
                    e = A[i][2 - x]
                    assert e == B[j][2 - y]
                    p, q = A[i][1 + x], B[j][1 + y]
                    if p != q:
                        return ((p - e) % m < (q - e) % m) == start
                    if p % 2 == 0:
                        return False
    lo, hi = (a0, a1) if a0 < a1 else (a1, a0)
    return (lo < b0 < hi) != (lo < b1 < hi)


def crossall(S, A, B):
    return any(crossing(S, A, B, i, j) for i in range(len(A)) for j in range(len(B)))


def crosslast(S, A, B):  # only stretches ending at the last chord of A
    i = len(A) - 1
    return any(crossing(S, A, B, i, j) for j in range(len(B) - (A is B)))


class Seg:
    pass


def starts(S, v):
    """edges and face diagonals from v as segments, and the open direction ranges between them"""
    segs = []
    cones = []
    for k, (f, i) in enumerate(S.sec[v]):
        m = len(S.F[f])
        r = S.R[v][k]
        z = [S.rot(S.sub(c, S.loc[f][i]), r) for c in S.loc[f]]
        for d in range(1, m - 1):
            j = (i + d) % m
            segs.append(finish(S, v, k, z[j], f, r, j, [(f, 2 * i, 2 * j)]))
            a, b = z[j], z[(j + 1) % m]
            cones.append((k, a, b, a, b, [(f, 2 * i, 2 * j + 1)], f, j))
    return segs, cones


def finish(S, v, k, z, f, r, j, ch):
    s = Seg()
    w = S.F[f][j]
    s.v, s.w, s.ch = v, w, ch
    s.d0 = S.norm(v, k, z)
    kk = S.where[w, f]
    s.d1 = S.norm(w, kk, S.rot(tuple(-x for x in z), S.R[w][kk] - r))
    s.z = z
    if len(ch) == 1 and (ch[0][1] - ch[0][2]) % (2 * len(S.F[f])) in (
        2,
        2 * len(S.F[f]) - 2,
    ):  # an edge: chord in both faces
        a, b = v, w
        g, i = S.own[b, a] if S.own.get((a, b), (None,))[0] == f else S.own[a, b]
        n = len(S.F[g])
        s.alt = [(g, 2 * i, 2 * ((i + 1) % n))]
    else:
        s.alt = None
    return s


def rng(S, v, c):
    return (c[0], S.norm(v, c[0], c[1]), S.norm(v, c[0], c[2]))


def extend(S, v, c):
    """cross the side reached by range c; returns the segments that end in the next face and the new ranges"""
    k, lo, hi, a, b, ch, f, i = c
    F = S.F[f]
    x, y = F[i], F[(i + 1) % len(F)]
    g, j = S.own[y, x]
    G = S.F[g]
    m = len(G)
    r = S.glue(g, j, (j + 1) % m, S.sub(a, b))
    o = S.sub(b, S.rot(S.loc[g][j], r))
    z = [S.add(S.rot(q, r), o) for q in S.loc[g]]
    X = S.K.cross
    segs = []
    cones = []
    L = [X(lo, p) for p in z]
    H = [X(p, hi) for p in z]
    for d in range(1, m):
        t = (j + d) % m
        if d > 1 and L[t] > 0 and H[t] > 0:
            segs.append(finish(S, v, k, z[t], g, r, t, ch + [(g, 2 * j + 1, 2 * t)]))
        u = (t + 1) % m  # side t: from z[t] (right) to z[u] (left)
        l = z[t] if L[t] > 0 else lo
        h = z[u] if H[u] > 0 else hi
        if X(l, h) > 0 and X(l, z[u]) > 0 and X(z[t], h) > 0:
            cones.append((k, l, h, z[t], z[u], ch + [(g, 2 * j + 1, 2 * t + 1)], g, t))
    return segs, cones


def segcross(S, s, B):  # segment s (complete) against strand B
    return crossall(S, s.ch, B) or (s.alt is not None and crossall(S, s.alt, B))


class Alive(Exception):
    pass


def back(S, v, C, strands, used, u, con, budget, cnt):
    """follow a loop backwards from corner u; con = range of the known direction at u. Raises Alive if the range C stays open."""
    segs, cones = starts(S, u)
    st = list(cones)

    def seg(s):
        cnt[0] += 1
        if not S.okrange(u, con, (s.d0[0], s.d0, s.d0)):
            return
        if s.w == v:
            if (
                len(s.ch) >= 1
                and s.d1[0] == C[0]
                and S.K.cross(C[1][1], s.d1[1]) > 0
                and S.K.cross(s.d1[1], S.raw(v, C)) > 0
            ):
                raise Alive
            return
        if s.w in used:
            return
        if any(segcross(S, s, B) for B in strands):
            return
        if crossall(S, s.ch, s.ch):
            return
        back(
            S,
            v,
            C,
            strands + [s.ch] + ([s.alt] if s.alt else []),
            used | {s.w},
            s.w,
            (s.d1[0], s.d1, s.d1),
            budget,
            cnt,
        )

    for s in segs:
        seg(s)
    while st:
        c = st.pop()
        cnt[0] += 1
        if not S.okrange(u, con, rng(S, u, c)):
            continue
        ch = c[5]
        if crosslast(S, ch, ch) or any(crosslast(S, ch, B) for B in strands):
            continue
        if len(ch) > budget:
            raise Alive
        a, b = extend(S, u, c)
        for s in a:
            seg(s)
        st += b


def segments(S, v, cap=400, extra=3, log=None):
    """all segments from v that can belong to a simple closed quasigeodesic (and possibly more)"""
    out, st = starts(S, v)
    cert = []
    cnt = [0]
    while st:
        c = st.pop()
        ch = c[5]
        cnt[0] += 1
        if crosslast(S, ch, ch):
            cert.append(("self", ch))
            continue
        if len(ch) >= 2:
            try:
                C = rng(S, v, c)
                back(S, v, C, [ch], {v}, v, C, len(ch) + extra, cnt)
                cert.append(("back", ch))
                continue
            except Alive:
                pass
        if len(ch) > cap:
            raise SystemExit("the search does not stop at corner %d: %s" % (v, ch[:12]))
        a, b = extend(S, v, c)
        out += [s for s in a if not any(crossing(S, s.ch, s.ch, i, j) for i in range(len(s.ch)) for j in range(i))]
        st += b
    return out, cert, cnt[0]


def key(S, s, m=None):
    F = S.F
    g = (lambda x: x) if m is None else m.__getitem__
    w = [tuple(sorted((g(F[f][p // 2]), g(F[f][(p // 2 + 1) % len(F[f])])))) for f, _, p in s.ch[:-1]]
    a = (g(s.v), *w, g(s.w))
    b = (g(s.w), *reversed(w), g(s.v))
    return min(repr(a), repr(b))


def loops(S, L):
    out = [[] for _ in range(S.nv)]
    for s in L:
        out[s.v].append(s)
    memo = {}
    res = {}

    def bad(x, y):
        k = (id(x), id(y))
        if k not in memo:
            memo[k] = segcross(S, x, y.ch) or (y.alt is not None and crossall(S, x.ch, y.alt))
        return memo[k]

    def dfs(p, used):
        x = p[-1]
        w = x.w
        if w == p[0].v:
            if S.okpp(w, x.d1, p[0].d0):
                res.setdefault(frozenset(key(S, s) for s in p), list(p))
            return
        if w in used or w < p[0].v:
            return
        for y in out[w]:
            if S.okpp(w, x.d1, y.d0) and not any(bad(q, y) for q in p):
                dfs(p + [y], used | {w})

    for v in range(S.nv):
        for x in out[v]:
            dfs([x], {v})
    return res


def classes(S, res):
    seen = {}
    reps = []
    for k, p in res.items():
        if k in seen:
            continue
        orb = {frozenset(key(S, s, m) for s in p) for m in S.auts}
        assert all(o in res for o in orb)
        for o in orb:
            seen[o] = 1
        reps.append((p, len(orb)))
    return reps


def norm2(S, z):  # squared length as readable text
    n = S.K.n
    if n == 6:
        return str(z[0] ** 2 + z[0] * z[1] + z[1] ** 2)
    if n == 4:
        c = (z[0] ** 2 + z[2] ** 2, 2 * (z[0] * z[1] + z[2] * z[3]), z[1] ** 2 + z[3] ** 2)
        return str(sum(c)) if S.cubic else "%d%+dh%+dhh" % c
    A = [0, 0, 0]
    for i in range(4):
        for j in range(4):
            d = (j - i) % 5
            A[min(d, 5 - d)] += z[i] * z[j]
    return "%d%+dphi" % (A[0] - A[1] // 2, (A[1] - A[2]) // 2)  # A[1], A[2] are even


def mapchords(S, ch, m):
    out = []
    for f, p, q in ch:
        F = S.F[f]
        n = len(F)
        im = [m[x] for x in F]
        g = next(k for k, G in enumerate(S.F) if set(G) == set(im))
        G = S.F[g]

        def pos(p):
            i = G.index(im[p // 2])
            if p % 2 == 0:
                return 2 * i
            j = G.index(im[(p // 2 + 1) % n])
            return 2 * i + 1 if j == (i + 1) % n else 2 * j + 1

        out.append((g, pos(p), pos(q)))
    return out


def replay(S, v, ch):
    """the segment from v with these chords"""
    segs, cones = starts(S, v)
    n = 1
    while n < len(ch):
        c = next(c for c in cones if c[5] == ch[:n])
        segs, cones = extend(S, v, c)
        n += 1
    return next(s for s in segs if s.ch == ch or s.alt == ch)


def run(spec, cap=400, allcorners=False):
    """one corner per symmetry class, then images; allcorners: every corner on its own (a redundancy check)"""
    S = Solid(spec)
    L = []
    certs = []
    cnt = 0
    done = {}
    for v in range(S.nv):
        if v in done and not allcorners:
            u, m = done[v]
            L += [replay(S, v, mapchords(S, s.ch, m)) for s in list(L) if s.v == u]
            continue
        a, b, c = segments(S, v, cap)
        L += a
        certs += [(v, *x) for x in b]
        cnt += c
        for m in S.auts:
            done.setdefault(m[v], (v, m))
    res = loops(S, L)
    return S, L, certs, cnt, res, classes(S, res)


if __name__ == "__main__":
    t = time.time()
    S, L, certs, cnt, res, reps = run(sys.argv[1], allcorners="all" in sys.argv[2:])
    print(
        S.name,
        "symmetries",
        len(S.auts),
        "candidate segments",
        len(L),
        "longest crosses",
        max(len(s.ch) for s in L),
        "faces; excluded ranges",
        len(certs),
        "deepest",
        max(len(c[2]) for c in certs),
        "steps",
        cnt,
    )
    print("loops", len(res), "up to symmetry", len(reps), "time %.1f" % (time.time() - t))
    for p, n in sorted(reps, key=lambda x: (max(len(s.ch) for s in x[0]), len(x[0]))):
        print("  %3d copies" % n, "corners", [s.v for s in p], "squared lengths", [norm2(S, s.z) for s in p])
