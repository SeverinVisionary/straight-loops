"""Compares the thirteen loops on the icosahedron with the eleven of C. Nara and J. O'Rourke, "Quasigeodesics on the Regular
Icosahedron" (2025), Figures 13 to 16. Their labels: corner 11 is joined to 1..5, corner 12 to 6..10, and the other sides are
1-6, 2-6, 2-7, 3-7, ... A loop is compared by its corners in order and the squared lengths between them, up to all symmetries.
"""

import cmath, os, sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "search"))
import loops

S, L, _, _, res, reps = loops.run("icosa")
E = {frozenset(e) for e in S.own}
T = {frozenset((11, i)) for i in range(1, 6)} | {frozenset((12, i)) for i in range(6, 11)}
for i in range(1, 6):
    T |= {
        frozenset((i, i % 5 + 1)),
        frozenset((i + 5, i % 5 + 6)),
        frozenset((i, i + 5)),
        frozenset((i % 5 + 1, i + 5)),
    }
assert len(T) == 30


def iso(m, order):  # one isomorphism their labels -> ours
    if len(m) == 12:
        return dict(m)
    v = order[len(m)]
    for w in range(12):
        if w not in m.values() and all((frozenset((v, u)) in T) == (frozenset((w, m[u])) in E) for u in m):
            m[v] = w
            r = iso(m, order)
            if r:
                return r
            del m[v]


M = iso({}, [11, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12])


def canon(cs, ls):  # cycle of corners with lengths, under symmetries, rotation, reversal
    n = len(cs)
    out = []
    for m in S.auts:
        c = [m[x] for x in cs]
        for a, b in ((c, ls), (c[::-1], ls[-2::-1] + ls[-1:])):
            out += [tuple(a[i:] + a[:i]) + tuple(b[i:] + b[:i]) for i in range(n)]
    return min(out)


def deg(z):
    w = complex(0.5, 3**0.5 / 2)
    return z[0] + z[1] * w


def angles(p):  # degrees on one side at each corner (display only)
    r = []
    for s, t in zip(p, p[1:] + p[:1]):
        k, i = S.sec[s.w][0]
        z0 = deg(S.sub(S.loc[k][(i + 1) % 3], S.loc[k][i]))  # first side at this corner
        f = lambda d: round(cmath.phase(deg(d[1]) / z0) * 180 / cmath.pi, 6) % 360
        r.append(round((f(t.d0) - f(s.d1)) % 300, 2))
    return r


ours = {}
for p, n in reps:
    ours.setdefault(canon([s.v for s in p], [int(loops.norm2(S, s.z)) for s in p]), []).append((n, p))
Q = {
    "Q1": ([6, 10], [1, 19]),
    "Q2": ([11, 1, 6, 7, 3], [1] * 5),
    "Q3": ([11, 1, 6, 12, 8, 4], [1] * 6),
    "Q4": ([1, 4, 7], [3, 3, 3]),
    "Q5": ([1, 6, 7, 4], [1, 1, 3, 3]),
    "Q6": ([1, 6, 8, 4], [1, 3, 1, 3]),
    "Q7": ([1, 6, 12, 8, 4], [1, 1, 1, 1, 3]),
    "Q8, Q9": ([1, 8], [7, 7]),
    "Q10": ([1, 6, 8], [1, 3, 7]),
    "Q11": ([1, 6, 12, 8], [1, 1, 1, 7]),
}
hit = set()
for q, (c, l) in Q.items():
    k = canon([M[x] for x in c], l)
    assert k in ours, q
    hit.add(k)
    for n, p in ours[k]:
        print(
            "%-6s = our loop with corners %s squared lengths %s, %d copies, angles %s"
            % (q, [s.v for s in p], [int(loops.norm2(S, s.z)) for s in p], n, angles(p))
        )
print("found again", sum(len(ours[k]) for k in hit), "of", len(reps))
print("Not in their list:")
for k in ours:
    if k in hit:
        continue
    for n, p in ours[k]:
        print(
            "  corners",
            [s.v for s in p],
            "squared lengths",
            [int(loops.norm2(S, s.z)) for s in p],
            n,
            "copies, angles",
            angles(p),
        )
        for s in p:
            print("    segment", s.v, "-", s.w, "faces", [sorted(S.F[c[0]]) for c in s.ch])
        # corners on the two sides, for loops made of edges
        if all(len(s.ch) == 1 for s in p):
            on = {s.v for s in p}
            rest = set(range(12)) - on
            comp = []
            while rest:
                st = [rest.pop()]
                c = set(st)
                while st:
                    x = st.pop()
                    for y in list(rest):
                        if frozenset((x, y)) in E:
                            rest.discard(y)
                            c.add(y)
                            st.append(y)
                comp.append(sorted(c))
            print("    corners on the two sides:", comp)
