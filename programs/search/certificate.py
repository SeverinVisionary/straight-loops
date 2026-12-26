"""usage: certificate.py SOLID out.json     Writes what second/check.py needs: at one corner of each kind the segments and the
closed ranges, and the loops. The solid is named as in loops.py."""

import sys, json, loops


def side(S, c):
    f = S.F[c[0]]
    i = c[2] // 2
    return sorted((f[i], f[(i + 1) % len(f)]))


def cert(spec):
    S, L, certs, cnt, res, reps = loops.run(spec)
    fw = lambda ch: [c[0] for c in ch]
    vs = sorted({c[0] for c in certs})
    return dict(
        solid=spec,
        faces=S.F,
        h=getattr(S.K, "h", None),
        corners=vs,
        excluded=[[v, k, fw(ch), side(S, ch[-1])] for v, k, ch in certs],
        segments=[[s.v, fw(s.ch), s.w] for s in L if s.v in vs],
        loops=[[[s.v, fw(s.ch), s.w] for s in p] for p, n in reps],
        copies=[n for p, n in reps],
    )


if __name__ == "__main__":
    json.dump(cert(sys.argv[1]), open(sys.argv[2], "w"), separators=(",", ":"))
