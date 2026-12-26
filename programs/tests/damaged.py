"""Planted errors: check.py must accept the certificate of a solid and refuse nine damaged ones.   usage: damaged.py certificate.json"""

import copy, json, os, subprocess, sys, tempfile

C = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "second", "check.py")
c = json.load(open(sys.argv[1]))
T = tempfile.mkdtemp()
bad = 0


def t(n, f, want=1):
    global bad
    d = copy.deepcopy(c)
    f(d)
    p = os.path.join(T, "x.json")
    json.dump(d, open(p, "w"))
    r = subprocess.run([sys.executable, C, p], capture_output=True, text=True)
    ok = (r.returncode != 0) == bool(want)
    bad += not ok
    print(
        "%-24s %s | %s"
        % (n, "as it should be" if ok else "WRONG", (r.stderr or r.stdout).strip().split("\n")[-1][:100]),
        flush=True,
    )


t("unchanged", lambda d: None, 0)
t("loop dropped", lambda d: (d["loops"].pop(), d["copies"].pop()))
t("loop twice", lambda d: (d["loops"].append(d["loops"][0]), d["copies"].append(d["copies"][0])))
t("copies changed", lambda d: d["copies"].__setitem__(0, d["copies"][0] + 1))
t("segment dropped", lambda d: d["segments"].pop())
t("excluded range dropped", lambda d: d["excluded"].pop(7))


def good(d):
    v, f, e = d["segments"][-1]
    F = d["faces"]
    s = sorted(set(F[f[2]]) & set(F[f[3]]))
    d["excluded"].append([v, "back", f[:3], s])


t("good range excluded", good)
t("kind changed", lambda d: d["excluded"][3].__setitem__(1, "self" if d["excluded"][3][1] == "back" else "back"))
t("false loop", lambda d: d["loops"][0].pop())
t("face list broken", lambda d: d["faces"][0].reverse())
sys.exit(bad > 0)
