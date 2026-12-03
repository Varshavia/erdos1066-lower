"""2f: coupled break-region model WITH shared neighbours and s3 ~ r4 (extends breakregion.py).
A common neighbour of s3 and r4 is one of the two intersections of their unit circles (needs |s3-r4| < 2).
Options: s3~t2 (exact 60 deg), r4~t4 (exact 60 deg), s3~r4 (r4 = apex of q4 and s3), shared in {none, apex+,
apex-, both}. Remaining required neighbours are free points s3 + u(alpha), r4 + u(beta).
Penny: > 1 to closed-list strip points (p_i, q1..q5) unless designated; >= 1 to open-list points and among
s3, r4 and free/shared points (pairs may touch: touching never hurts the requirements).
Objective: maximise the minimum slack; slack > 0 => feasible configuration (then interval-verified)."""
import cmath, itertools, json, math, sys
import numpy as np
from scipy.optimize import differential_evolution
from breakregion import geometry, OPEN

CLOSED = ["p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7", "q1", "q2", "q3", "q4", "q5"]


def u(d):
    return cmath.exp(1j * math.radians(d))


def apexes(a, b):
    d = abs(b - a)
    if d >= 2 or d == 0:
        return None
    m = (a + b) / 2
    h = math.sqrt(1 - d * d / 4)
    n = (b - a) / d * 1j
    return m + h * n, m - h * n


def layout(theta, opt, x):
    t2o, t4o, sro, sh = opt
    P = geometry(theta)
    k = 0
    a_t2 = math.degrees(cmath.phase(P["t2"] - P["q3"]))
    if t2o:
        phi = a_t2 - 60
    else:
        phi = x[k]; k += 1
    s3 = P["q3"] + u(phi)
    if sro:
        ap = apexes(P["q4"], s3)
        if ap is None:
            return None
        r4 = ap[0] if x[k] > 0 else ap[1]; k += 1
    elif t4o:
        r4 = P["q4"] + u(math.degrees(cmath.phase(P["t4"] - P["q4"])) + 60)
    else:
        r4 = P["q4"] + u(x[k]); k += 1
    shared = []
    if sh:
        ap = apexes(s3, r4)
        if ap is None:
            return None
        shared = [ap[0]] if sh == 1 else [ap[1]] if sh == 2 else list(ap)
    t4adj = abs(abs(r4 - P["t4"]) - 1) < 1e-9
    na = max(0, 3 - t2o - sro - len(shared))
    nb = max(0, 3 - t4adj - len(shared))
    A = [s3 + u(x[k + i]) for i in range(na)]
    B = [r4 + u(x[k + na + i]) for i in range(nb)]
    return P, s3, r4, shared, A, B


def nvars(opt):
    t2o, t4o, sro, sh = opt
    nsh = {0: 0, 1: 1, 2: 1, 3: 2}[sh]
    return (0 if t2o else 1) + (1 if sro else (0 if t4o else 1)) + max(0, 3 - t2o - sro - nsh) + max(0, 3 - (t4o and not sro) - nsh)


def slack(x, theta, opt):
    L = layout(theta, opt, x)
    if L is None:
        return -5.0
    P, s3, r4, shared, A, B = L
    t2o, t4o, sro, sh = opt
    pts = {"s3": s3, "r4": r4}
    for i, y in enumerate(shared): pts[f"c{i}"] = y
    for i, y in enumerate(A): pts[f"a{i}"] = y
    for i, y in enumerate(B): pts[f"b{i}"] = y
    adj = {("q3", "s3"), ("q4", "r4")} | {("s3", n) for n in pts if n[0] in "ac"} | {("r4", n) for n in pts if n[0] in "bc"}
    if t2o: adj.add(("t2", "s3"))
    if sro: adj.add(("s3", "r4"))
    if abs(abs(r4 - P["t4"]) - 1) < 1e-9: adj.add(("t4", "r4"))
    m = 10.0
    new = list(pts)
    for i, n1 in enumerate(new):
        for n2, q in list(P.items()) + [(nn, pts[nn]) for nn in new[i + 1:]]:
            if (n1, n2) in adj or (n2, n1) in adj:
                continue
            d = abs(pts[n1] - q) - 1
            if n2 in CLOSED:
                m = min(m, d)            # must be > 0
            else:
                m = min(m, d + 1e-3)     # >= 0 suffices (touching allowed): tiny bonus so touching counts as ok
    return m


OPTS = [(a, b, c, d) for a in (1, 0) for b in (1, 0) for c in (0, 1) for d in (0, 1, 2, 3) if not (b and c)]


def search(theta, seed=0):
    best = None
    for opt in OPTS:
        n = nvars(opt)
        if n == 0:
            val = slack([], theta, opt); x = []
        else:
            res = differential_evolution(lambda x: -slack(x, theta, opt), [(-180, 180)] * n, seed=seed,
                                         maxiter=120, popsize=15, tol=1e-10, polish=True)
            val, x = -res.fun, list(res.x)
        if best is None or val > best[0]:
            best = (val, opt, x)
    return best


if __name__ == "__main__":
    for th in [float(t) for t in sys.argv[1:]]:
        val, opt, x = search(th)
        print(f"theta4={th:5.2f}: best min slack {val:+.4f} opt(t2,t4,s3~r4,shared)={opt}", flush=True)
        with open("../results/2f_breakshare_scan.jsonl", "a") as f:
            f.write(json.dumps({"theta4": th, "slack": val, "opt": opt, "x": x}) + "\n")
