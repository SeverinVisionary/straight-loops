"""Second program. It shares no code with the search; it judges the certificates that search/certificate.py writes.   usage: check.py certificate.json ...
It uses floating-point numbers. Every number whose sign matters is 0 or at least as large as the bound of separation(), and each run checks that
this bound is above GAP; a value between ZERO and GAP stops the run.
1. The surface is that of the solid named. 2. Closed ranges and segments together cover all directions at a corner of each kind.
3. Every closed range is rightly closed. 4. The loops are built again from the segments and compared with the list, also the number of
copies of each loop."""

import sys, json, math, cmath

sys.setrecursionlimit(100000)
ZERO, GAP = 1e-12, 5e-11


def sg(x):
    if abs(x) < ZERO:
        return 0
    if abs(x) < GAP:
        raise SystemExit("FAIL ambiguous number %r" % x)
    return 1 if x > 0 else -1


def det(a, b):
    return a.real * b.imag - a.imag * b.real


LEN = [1.0, 1]  # longest vector and most faces met by a direction that was measured


def note(z, n=1):
    LEN[0] = max(LEN[0], abs(z))
    LEN[1] = max(LEN[1], n)


def separation(c):
    """lower bound for the difference of two directions, or for its distance from 180 degrees, if it is not 0"""
    name = c["solid"].split(":")[0]
    if name in ("octa", "icosa", "tetra"):
        d = math.sin(math.pi / 3)  # determinants: whole multiples of sin 60
    elif name == "cube":
        d = 1.0
    elif name == "dodeca":
        d = (
            math.sin(0.4 * math.pi) * math.sin(0.8 * math.pi) / (3 * LEN[1] + 3) ** 2
        )  # norm at least 1, conjugate at most N^2
    elif c["h"][1] == 0 or c["h"][3] == 0:
        d = 1.0 / c["h"][2] ** 2  # h = p/w: whole numbers over w^2
    else:  # h = (p + q sqrt D)/w: w^2 det times its conjugate is a nonzero whole number over w^2
        p, q, w, D = c["h"]
        g = abs(p - q * math.sqrt(D)) / w
        d = 1.0 / (w**4 * ((LEN[1] + 2) * max(1.0, g)) ** 2)
    return d / LEN[0] ** 2


class Surface:
    def __init__(s, c):
        s.F = F = c["faces"]
        s.c = c
        name = c["solid"].split(":")[0]
        want = dict(
            tetra=(3, 3, 4), octa=(3, 4, 6), icosa=(3, 5, 12), dodeca=(5, 3, 20), cube=(4, 3, 8), box=(4, 3, 8)
        )[name]
        s.side = {(f[i], f[(i + 1) % len(f)]): (k, i) for k, f in enumerate(F) for i in range(len(f))}
        s.V = sorted({v for f in F for v in f})
        E = len(s.side) // 2
        assert (
            all(len(set(f)) == len(f) == want[0] for f in F)
            and all((b, a) in s.side for a, b in s.side)
            and len(s.side) == sum(map(len, F))
        )
        assert (
            len(s.V) == want[2] and len(s.V) - E + len(F) == 2 and all(sum(v in f for f in F) == want[1] for v in s.V)
        )
        lg = {e: 1.0 for e in s.side}
        if name == "box":  # one class of four parallel sides has length h: those joining the faces 0123 and 4567
            p, q, w, D = c["h"]
            h = (p + q * math.sqrt(D)) / w
            for a, b in lg:
                if (a < 4) != (b < 4):
                    lg[a, b] = h
            assert sorted(map(sorted, (f for f in F if max(f) < 4 or min(f) > 3))) == [[0, 1, 2, 3], [4, 5, 6, 7]]
        s.lg = lg
        s.P = []
        for f in F:
            z = 0
            P = []
            n = len(f)
            for i in range(n):
                P.append(z)
                z += lg[f[i], f[(i + 1) % n]] * cmath.exp(2j * math.pi * i / n)
            assert abs(z) < 1e-12
            s.P.append(P)
        s.ang = math.pi * (1 - 2 / want[0])
        s.total = s.ang * want[1]
        s.fan = {}  # corner -> faces in ccw order with the angle at which each begins
        for v in s.V:
            k = min(k for k, f in enumerate(F) if v in f)
            order = []
            a = 0.0
            while k not in dict(order):
                order.append((k, a))
                a += s.ang
                f = F[k]
                k = s.side[v, f[f.index(v) - 1]][0]
            assert len(order) == want[1]
            s.fan[v] = dict(order)
        s.maps = s.symmetries()

    def symmetries(s):
        nb = {v: [b for a, b in s.side if a == v] for v in s.V}
        faces = {frozenset(f) for f in s.F}
        out = []
        order = [s.V[0]]
        for v in order:
            order += [w for w in nb[v] if w not in order]

        def go(m):
            if len(m) == len(order):
                out.append(dict(m))
                return
            v = order[len(m)]
            for w in s.V:
                if w in m.values():
                    continue
                if all(
                    (w in nb[m[u]]) == (u in nb[v]) and (u not in nb[v] or s.lg[v, u] == s.lg[w, m[u]]) for u in m
                ):
                    m[v] = w
                    go(m)
                    del m[v]

        go({})
        out = [m for m in out if all(frozenset(m[x] for x in f) in faces for f in s.F)]
        # for boxes 1 x 1 x h a symmetry must keep the pair of faces 0123, 4567, also at h = 1 (the solid 'cube' uses all 48)
        return [
            m
            for m in out
            if s.c["solid"][:3] != "box" or max(m[x] for x in range(4)) < 4 or min(m[x] for x in range(4)) > 3
        ]

    def lay(s, k, i, a, b):  # plane positions of face k when its side i runs from a to b
        P = s.P[k]
        n = len(P)
        r = (b - a) / (P[(i + 1) % n] - P[i])
        return [a + r * (p - P[i]) for p in P]

    def angle(s, v, k, d, Z):  # angle around v of direction d; face k is laid out as Z
        f = s.F[k]
        i = f.index(v)
        x = cmath.phase(d / (Z[(i + 1) % len(f)] - Z[i]))
        x = 0.0 if sg(x) == 0 else x
        assert x >= 0 and sg(s.ang - x) >= 0
        a = s.fan[v][k] + x
        return a - s.total if sg(a - s.total) >= 0 else a


class Strand:
    """faces visited; ends/marks: per face the pair of boundary marks, ('v',corner) or ('e',{a,b})"""

    __slots__ = "faces marks v w a0 a1 lo hi Z".split()


def begin(S, v):
    full = []
    part = []
    for k in S.fan[v]:
        f = S.F[k]
        n = len(f)
        i = f.index(v)
        Z = [z - S.P[k][i] for z in S.P[k]]
        for d in range(1, n):
            j = (i + d) % n
            full.append(close(S, v, [k], [(("v", v), ("v", f[j]))], Z, j, k, Z))
            if d < n - 1:
                part.append((v, [k], [(("v", v), edge(f[j], f[(j + 1) % n]))], Z[j], Z[(j + 1) % n], Z, k, Z))
    return full, part


def edge(a, b):
    return ("e", (min(a, b), max(a, b)))


def close(S, v, faces, marks, Z, j, k0, Z0):
    s = Strand()
    s.v = v
    s.w = S.F[faces[-1]][j]
    s.faces = faces
    s.marks = marks
    note(Z[j], len(faces))
    s.a0 = S.angle(v, k0, Z[j], Z0)
    s.a1 = S.angle(s.w, faces[-1], -Z[j], Z)
    return s


def step(S, c):
    v, faces, marks, lo, hi, Z, k0, Z0 = c
    k = faces[-1]
    a, b = marks[-1][1][1]
    f = S.F[k]
    if (a, b) not in S.side or S.side[a, b][0] != k:
        a, b = b, a
    g, j = S.side[b, a]
    Y = S.lay(g, j, Z[f.index(b)], Z[f.index(a)])
    G = S.F[g]
    n = len(G)
    full = []
    part = []
    e = marks[-1][1]
    for t in range(n):
        x, y = Y[t], Y[(t + 1) % n]
        if t not in (j, (j + 1) % n) and sg(det(lo, x)) > 0 and sg(det(x, hi)) > 0:
            full.append(close(S, v, faces + [g], marks + [(e, ("v", G[t]))], Y, t, k0, Z0))
        if t == j:
            continue
        # directions through side t (seen from the origin x is right of y)
        l = x if sg(det(lo, x)) > 0 else lo
        h = y if sg(det(y, hi)) > 0 else hi
        if sg(det(l, h)) > 0:
            part.append((v, faces + [g], marks + [(e, edge(G[t], G[(t + 1) % n]))], l, h, Y, k0, Z0))
    return full, part


# --- crossing test: glue the faces two strands share in a row into one disc; the strands must cross in it exactly if
#     their four end marks alternate on its boundary
def rim(S, seq, gates):
    """boundary marks of the disc made of faces seq glued along the sides gates, in cyclic order"""

    def ring(k):
        f = S.F[k]
        n = len(f)
        return [m for i in range(n) for m in (("v", f[i]), edge(f[i], f[(i + 1) % n]))]

    def cut(k, e):
        r = ring(k)
        i = r.index(e)
        return r[i + 1 :] + r[:i]

    left = []
    right = []
    if len(seq) == 1:
        return [(0, m) for m in ring(seq[0])]
    out = [(0, m) for m in cut(seq[0], gates[0])]
    back_ = []
    for q in range(1, len(seq)):
        r = cut(seq[q], gates[q - 1])
        if q == len(seq) - 1:
            out += [(q, m) for m in r]
        else:
            i = r.index(gates[q])
            out += [(q, m) for m in r[:i]]
            back_ = [(q, m) for m in r[i + 1 :]] + back_
    return out + back_


def forced(S, A, B, same=False):
    """must A and B (marks lists with faces) cross? A pair is judged only if both ends of the shared stretch are known"""
    fa, ma = A
    fb, mb = B
    for i in range(len(fa)):
        for j in range(i if same else len(fb)):
            if fa[i] != fb[j]:
                continue
            for d in (1, -1):  # stretch starts at (i,j); B is read in direction d
                bi, bo = (0, 1) if d == 1 else (1, 0)
                if ma[i][0] == mb[j][bi] and ma[i][0][0] == "e":
                    continue  # not the start of the stretch
                n = 0
                gates = []
                while ma[i + n][1] == mb[j + d * n][bo] and ma[i + n][1][0] == "e":
                    gates.append(ma[i + n][1])
                    n += 1
                    if i + n >= len(fa) or not 0 <= j + d * n < len(fb):
                        n = None
                        break
                if n is None:
                    continue
                if n == 0 and d == -1 and ma[i][1][0] == "e" and ma[i][1] == mb[j][bi]:
                    continue
                if n == 0 and ma[i][0] == mb[j][bo] and ma[i][0][0] == "e":
                    continue  # stretch runs the other way
                if n == 0 and ma[i][1] == mb[j][bi] and ma[i][1][0] == "e":
                    continue
                p = [(0, ma[i][0]), (n, ma[i + n][1]), (0, mb[j][bi]), (n, mb[j + d * n][bo])]
                if len(set(p)) < 4:
                    continue  # common corner
                R = rim(S, fa[i : i + n + 1], gates)
                x = [R.index(q) for q in p]
                lo, hi = min(x[0], x[1]), max(x[0], x[1])
                if (lo < x[2] < hi) != (lo < x[3] < hi):
                    return True
    return False


def twins(S, s):  # a side of the solid is a segment in both its faces
    m = s.marks[0]
    if len(s.faces) == 1 and (s.v, s.w) in S.side:
        return [([S.side[s.v, s.w][0]], [m]), ([S.side[s.w, s.v][0]], [m])]
    return [(s.faces, s.marks)]


def meets(S, X, Y):
    return any(forced(S, a, b) for a in X for b in Y)


class Open(Exception):
    pass


def anglefits(S, A, B):
    """A, B: angle ranges (lo, hi, open?) at one corner; can both sides be at most 180 degrees?"""
    T = S.total
    a, b, oa = A
    c, d, ob = B
    # difference x = (angle in B) - (angle in A) mod T fills [c-b, d-a]; we need x mod T in [T-pi, pi]
    lo, hi = c - b, d - a
    op = oa or ob
    for sh in (-T, 0, T):
        u, v = T - math.pi + sh, math.pi + sh
        if op:
            if sg(v - lo) > 0 and sg(hi - u) > 0:
                return True
        elif sg(v - lo) >= 0 and sg(hi - u) >= 0:
            return True
    return False


def arc(S, c):
    v, faces, marks, lo, hi, Z, k0, Z0 = c
    note(lo, len(faces))
    note(hi, len(faces))
    f = S.F[k0]
    i = f.index(v)
    e = Z0[(i + 1) % len(f)] - Z0[i]
    x = cmath.phase(lo / e)
    assert sg(x) >= 0
    return S.fan[v][k0] + max(0.0, x), S.fan[v][k0] + cmath.phase(hi / e), True


def refute(S, g, room):
    """no quasigeodesic can contain a segment that starts as range g does: follow it backwards"""
    v = g[0]
    R = arc(S, g)

    def follow(u, known, strands, used):
        full, part = begin(S, u)

        def whole(s):
            if not anglefits(S, known, (s.a0, s.a0, False)):
                return
            if s.w == v:
                if sg(s.a1 - R[0]) > 0 and sg(R[1] - s.a1) > 0:
                    raise Open
                return
            if s.w in used:
                return
            t = twins(S, s)
            if meets(S, t, strands) or forced(S, t[0], t[0], True):
                return
            follow(s.w, (s.a1, s.a1, False), strands + t, used | {s.w})

        for s in full:
            whole(s)
        while part:
            c = part.pop(0)
            t = (c[1], c[2])
            if not anglefits(S, known, arc(S, c)):
                continue
            if meets(S, [t], strands) or forced(S, t, t, True):
                continue
            if len(c[1]) > room:
                raise Open
            a, b = step(S, c)
            for s in a:
                whole(s)
            part += b

    try:
        follow(v, R, [(g[1], g[2])], {v})
    except Open:
        return False
    return True


def main(path):
    LEN[:] = [1.0, 1]
    c = json.load(open(path))
    S = Surface(c)
    print(c["solid"], "solid ok, symmetries", len(S.maps), end="; ")
    orb = {v: {m[v] for m in S.maps} for v in c["corners"]}
    assert set().union(*orb.values()) == set(S.V), "corner class missing"
    excl = {(v, tuple(w), tuple(e)): k for v, k, w, e in c["excluded"]}
    assert len(excl) == len(c["excluded"])
    seg = {(v, tuple(w), e) for v, w, e in c["segments"]}
    met = set()
    good = []
    used = set()
    for v in c["corners"]:
        full, part = begin(S, v)
        while part:
            g = part.pop()
            t = (g[1], g[2])
            q = (v, tuple(g[1]), g[2][-1][1][1])  # faces visited and the side by which it leaves
            if q in excl and (excl[q] == "self") == forced(S, t, t, True):
                if excl[q] == "self":
                    used.add(q)
                    continue
                if refute(S, g, len(g[1]) + 3):
                    used.add(q)
                    continue
            if len(g[1]) > 60:
                raise SystemExit("FAIL range not closed: %s" % (q,))
            a, b = step(S, g)
            full += a
            part += b
        for s in full:
            t = (s.faces, s.marks)
            if (s.v, s.w) in S.side and len(s.faces) == 1 and S.side[s.v, s.w][0] != s.faces[0]:
                continue
            if forced(S, t, t, True):
                continue
            met.add((s.v, tuple(s.faces), s.w))
            good.append(s)
    assert met >= seg, ("listed segment not found", seg - met)
    assert met <= seg, ("segment missing in the list", met - seg)
    assert used == set(excl), "excluded range not confirmed"
    print("ranges excluded", len(used), "segments", len(met), end="; ")

    # loops: walk from the listed corners, moving every segment to the other corners by symmetry
    def image(m, s):
        fs = [next(k for k, f in enumerate(S.F) if set(f) == {m[x] for x in S.F[q]}) for q in s.faces]
        mk = lambda t: ("v", m[t[1]]) if t[0] == "v" else edge(m[t[1][0]], m[t[1][1]])
        return retrace(S, m[s.v], fs, [(mk(a), mk(b)) for a, b in s.marks])

    L = {v: [] for v in S.V}
    have = set()
    for s in good:
        for m in S.maps:
            k = (
                m[s.v],
                m[s.w],
                (
                    tuple(tuple(sorted(m[x] for x in S.F[q])) for q in s.faces)
                    if not ((s.v, s.w) in S.side and len(s.faces) == 1)
                    else 0
                ),
            )
            if k not in have:
                have.add(k)
                r = image(m, s)
                L[r.v].append((r, twins(S, r)))
    name = lambda m, p: frozenset(sid(m, s) for s in p)

    def sid(m, s):
        x = [(m[s.v],)] + [tuple(sorted(m[q] for q in y[1])) for _, y in s.marks[:-1]] + [(m[s.w],)]
        return min(tuple(x), tuple(x[::-1]))

    one = {v: v for v in S.V}
    found = {}
    mm = {}

    def bad(x, y):
        k = (id(x), id(y))
        if k not in mm:
            mm[k] = meets(S, x[1], y[1])
        return mm[k]

    def fit(a, b):
        return anglefits(S, (a, a, False), (b, b, False))

    def walk(p, seen):
        s = p[-1][0]
        if s.w == p[0][0].v:
            if fit(s.a1, p[0][0].a0):
                found.setdefault(name(one, [x[0] for x in p]), [x[0] for x in p])
            return
        if s.w in seen or s.w < p[0][0].v:
            return
        for y in L[s.w]:
            if fit(s.a1, y[0].a0) and not any(bad(x, y) for x in p):
                walk(p + [y], seen | {s.w})

    for v in S.V:
        for x in L[v]:
            walk([x], {v})
    cls = {}
    for n, p in found.items():
        cls.setdefault(min(tuple(sorted(sid(m, s) for s in p)) for m in S.maps), []).append(n)
    mine = set()
    assert len(c["copies"]) == len(c["loops"])
    for p, copies in zip(c["loops"], c["copies"]):
        ss = []
        for v, w, e in p:
            ss.append(
                next(
                    x[0]
                    for x in L[v]
                    if x[0].w == e and (x[0].faces == w or (len(w) == 1 == len(x[0].faces) and (v, e) in S.side))
                )
            )
        k = min(tuple(sorted(sid(m, s) for s in ss)) for m in S.maps)
        assert len(cls.get(k, ())) in (0, copies), ("copies differ", copies)
        mine.add(k)
    assert len(mine) == len(c["loops"]) and mine == set(cls), ("loop lists differ", len(mine), len(cls))
    q = separation(c)
    assert q > 1.01 * GAP, "the bound is too small"
    print(
        "loops",
        len(found),
        "up to symmetry",
        len(cls),
        "OK; longest vector %.1f, nonzero angles above %.1e" % (LEN[0], q),
        flush=True,
    )
    return q


def retrace(S, v, faces, marks):
    full, part = begin(S, v)
    for n in range(1, len(faces)):
        c = next(c for c in part if c[1] == faces[:n] and c[2] == marks[:n])
        full, part = step(S, c)
    return next(s for s in full if s.faces == faces and s.marks == marks)


if __name__ == "__main__":
    for p in sys.argv[1:]:
        main(p)
