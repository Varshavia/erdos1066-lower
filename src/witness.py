"""2e: interval-verified configuration for h3 zzzpzz, theta4 = 50.5 deg = 101*pi/360, in which the lattice
fault vertices x126 (= r4) and x56 have degree >= 4, with all case facts, penny, min degree >= 3 inside
and the upfront pair cuts (the lazy deletion cuts are NOT imposed).
Exactness: every point is p_start(c) + (a + b w) E_c with integers a, b (E_0 = 1, E_1 = exp(-i theta4),
p_start(1) = p4 = 4); a designated edge is a pair in one lattice at lattice distance 1 (exact). All other
pairs are proved to be at distance > 1 with mpmath interval arithmetic (cross-lattice pairs included).
"""
import json
import math
import numpy as np
from mpmath import iv, mpf

import adversary as A
from case_check import ROOT

iv.prec = 120
TH = 50.5
case = A.load_case("m5-h3-zzzpzz")
th = [0, 0, 0, TH, 0, 0]
names, pos, dist, adj, conf, nfix, pts = A.build(case, th, 6)
tags = A.build.extra["tags"]
M = A.Master(case, names, pos, dist, adj, conf, nfix, 6)
I = M.idx
for v in ("x126", "x56"):
    M.lb[I[v]] = 1
    M.rows.append(({w: 1 for w in adj[I[v]]}, 4, np.inf))
st, pres = M.solve(120)
assert st == "ok", st
# exact lattice coordinates
W = complex(0.5, math.sqrt(3) / 2)
E = {0: 1 + 0j, 1: complex(math.cos(math.radians(-TH)), math.sin(math.radians(-TH)))}
O = {0: 0j, 1: 4 + 0j}
coords = {}
for i in pres:
    p = pos[i]
    c = tags[i]
    if names[i] == "p4":
        c = 0
    z = (p - O[c]) / E[c]
    b = round(z.imag / (math.sqrt(3) / 2)); a = round(z.real - b / 2)
    assert abs(O[c] + (a + b * W) * E[c] - p) < 1e-9, names[i]
    coords[i] = (c, a, b)
th_iv = iv.mpf(101) * iv.pi / 360
cE = {0: (iv.mpf(1), iv.mpf(0)), 1: (iv.cos(th_iv), -iv.sin(th_iv))}
s3h = iv.sqrt(3) / 2


def ivpos(i):
    c, a, b = coords[i]
    x, y = iv.mpf(a) + iv.mpf(b) / 2, iv.mpf(b) * s3h
    ex, ey = cE[c]
    return (iv.mpf(4 if c else 0) + x * ex - y * ey, x * ey + y * ex)


def lattice_adj(i, j):
    ci, ai, bi = coords[i]; cj, aj, bj = coords[j]
    if ci != cj:
        return False
    da, db = aj - ai, bj - bi
    return (da, db) in {(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)}


P = {i: ivpos(i) for i in pres}
edges = {i: [] for i in pres}
fail = []
L = sorted(pres)
for k, i in enumerate(L):
    for j in L[k + 1:]:
        if lattice_adj(i, j):
            edges[i].append(j); edges[j].append(i)
            continue
        # p4 belongs to both lattices: check its class-1 adjacency exactly via the float graph
        dx, dy = P[i][0] - P[j][0], P[i][1] - P[j][1]
        d2 = dx * dx + dy * dy
        if d2.a > 1:
            continue
        # touching across lattices: only allowed if it is an exact identity -> report
        fail.append((names[i], names[j], str(d2)))
# p4's class-1 neighbours (p5, q4) are lattice neighbours of p4 = O_1 in frame 1
for nm in ("p5", "q4"):
    j = I[nm]
    c, a, b = coords[j]
    assert c == 1 and (a, b) in {(1, 0), (0, 1)}
    edges[I["p4"]].append(j); edges[j].append(I["p4"])
fail = [f for f in fail if set(f[:2]) not in ({"p4", "p5"}, {"p4", "q4"})]
deg = {names[i]: len(edges[i]) for i in pres}
print("pairs not proved > 1 and not designated:", fail or "none")
print("deg x126 =", deg["x126"], " deg x56 =", deg["x56"], " deg p0..p7 =", [deg[f"p{i}"] for i in range(8)],
      " q-extras:", {f"q{i}": len([j for j in edges[I[f'q{i}']] if names[j] not in {f'p{i}', f'p{i+1}', f'q{i-1}', f'q{i+1}'}]) for i in range(1, 6)})
inner_low = [names[i] for i in pres if i in set(M.inner) and deg[names[i]] < 3]
print("inner vertices with degree < 3:", inner_low or "none")
found, best = A.separate(adj, M.inner, pres, k=1)
print("deletable set in this fill (expected: yes, lazy cuts not imposed):", [names[v] for v in found[0]] if found else None)
out = {"theta4_deg": TH, "theta4_exact": "101*pi/360", "R": 6,
       "points": [[names[i], *coords[i], round(pos[i].real, 6), round(pos[i].imag, 6), deg[names[i]]] for i in pres],
       "unproved_pairs": fail, "deg_x126": deg["x126"], "deg_x56": deg["x56"],
       "deletable_example": [names[v] for v in found[0]] if found else None}
(ROOT / "results" / "2e_witness_th50p5.json").write_text(json.dumps(out, indent=0))
A.svg(M, pres, ROOT / "results" / "2e_witness_th50p5.svg",
      "h3 zzzpzz, theta4 = 50.5 deg: x126 (= r4) and x56 with degree >= 4 (interval-verified)")
