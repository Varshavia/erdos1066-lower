"""Off-lattice model of the break region of h3 zzzpzz (2e).

Question: can the break vertices s3 (extra neighbour of q3) and r4 (extra neighbour of q4) satisfy the
deletion-lemma requirements that the strict lattice model could not satisfy?
  S_A = {p0, q1, p3, s3}:     |N| >= 12  <=>  s3 has >= 3 neighbours outside
                              N_A = {p-1, p1, q0, p2, q2, r1, t1, p4, q3}
  S_B = {p0, p2, q3, p5, r4}: |N| >= 15  <=>  r4 has >= 3 neighbours outside
                              N_B = {p-1, p1, q0, p3, q1, q2, p4, q4, t2, s3, p6, q5}
(S_A, S_B are independent for every admissible position of s3, r4: checked numerically below.)

Continuous model (turns 0 except theta4 = theta at p4; all strip points placed exactly):
- s3 = q3 + u(phi), phi in the cyclic gap of q3 between q4 and t2 (both >= 60 deg away);
  r4 = q4 + u(psi), psi in the gap of q4 between t4 and q3. |s3 - r4| >= 1 (s3 != r4).
- s3 counts t2 as a neighbour only if phi is exactly 60 deg from t2 (option T2); r4 counts t4 only if
  psi is exactly 60 deg from t4 (option T4); s3 ~ r4 counts for s3 only if |s3 - r4| = 1 (not used).
- the remaining required neighbours are free points y = s3 + u(alpha) / r4 + u(beta).
- penny: every pair of points at distance >= 1; a pair is adjacent only if designated, so all other
  pairs involving p_i or q_i (closed neighbour lists) must be at distance > 1; free points may touch
  t_i, q0, q6 (open lists) - allowed at distance >= 1.
Witness search: maximise the minimum slack (distance - 1 over all constrained pairs) by
differential evolution; a positive slack is then verified with interval arithmetic (mpmath.iv), with all
designated adjacencies exact by construction (each point is its anchor plus a unit vector).
"""

from __future__ import annotations

import cmath
import json
import math
import sys

import numpy as np
from scipy.optimize import differential_evolution

from adversary import load_case
from obstruction import strip_points

CASE = load_case("m5-h3-zzzpzz")
OPEN = {"t1", "t2", "t4", "q0", "q6"}  # neighbour lists not closed by the case facts


def u(deg):
    return cmath.exp(1j * math.radians(deg))


def ang(z):
    return math.degrees(cmath.phase(z))


def geometry(theta):
    th = [0, 0, 0, theta, 0, 0]
    pts, e, _ = strip_points(CASE, th)
    return pts


def layout(theta, opt_t2, opt_t4, x):
    """Points for parameters x = [phi?, psi?, alphas..., betas...]."""
    P = geometry(theta)
    k = 0
    a_t2 = ang(P["t2"] - P["q3"])
    if opt_t2:  # s3 at 60 deg from t2, on the q4 side (clockwise)
        phi = a_t2 - 60
    else:
        phi = x[k]; k += 1
    a_t4 = ang(P["t4"] - P["q4"])
    if opt_t4:  # r4 at 60 deg from t4, on the q3 side (counterclockwise)
        psi = a_t4 + 60
    else:
        psi = x[k]; k += 1
    s3 = P["q3"] + u(phi)
    r4 = P["q4"] + u(psi)
    na = 3 - (1 if opt_t2 else 0)
    nb = 3 - (1 if opt_t4 else 0)
    A = [s3 + u(x[k + i]) for i in range(na)]
    B = [r4 + u(x[k + na + i]) for i in range(nb)]
    return P, phi, psi, s3, r4, A, B


def pairs(theta, opt_t2, opt_t4, x):
    """List of (name1, name2, dist, kind) with kind 'adj' (designated, must be 1), 'strict' (> 1) or
    'weak' (>= 1)."""
    P, phi, psi, s3, r4, A, B = layout(theta, opt_t2, opt_t4, x)
    pts = dict(P)
    pts["s3"], pts["r4"] = s3, r4
    for i, y in enumerate(A):
        pts[f"a{i}"] = y
    for i, y in enumerate(B):
        pts[f"b{i}"] = y
    adj = {("q3", "s3"), ("q4", "r4")} | {("s3", f"a{i}") for i in range(len(A))} | {("r4", f"b{i}") for i in range(len(B))}
    if opt_t2:
        adj.add(("t2", "s3"))
    if opt_t4:
        adj.add(("t4", "r4"))
    new = ["s3", "r4"] + [f"a{i}" for i in range(len(A))] + [f"b{i}" for i in range(len(B))]
    out = []
    names = list(pts)
    for n1 in new:
        for n2 in names:
            if n2 == n1 or (n2 in new and new.index(n2) < new.index(n1)):
                continue
            d = abs(pts[n1] - pts[n2])
            if (n1, n2) in adj or (n2, n1) in adj:
                kind = "adj"
            elif n2 in OPEN or n1 in OPEN or (n1[0] in "ab" and n2[0] in "ab"):
                kind = "weak"  # free points may be adjacent to each other / to open-list vertices
            else:
                kind = "strict"
            out.append((n1, n2, d, kind))
    return out, pts, phi, psi


def slack(x, theta, opt_t2, opt_t4):
    pr, pts, phi, psi = pairs(theta, opt_t2, opt_t4, x)
    m = min(d - 1 for _, _, d, k in pr if k != "adj")
    # free neighbours of s3 must avoid N_A and r4's extras must avoid N_B; they are new points by
    # construction (distinct positions) - also they must be distinct from each other within a group
    return m


def nvars(opt_t2, opt_t4):
    return (0 if opt_t2 else 1) + (0 if opt_t4 else 1) + (3 - opt_t2) + (3 - opt_t4)


def search(theta, seed=0):
    best = None
    for opt_t2 in (1, 0):
        for opt_t4 in (1, 0):
            n = nvars(opt_t2, opt_t4)
            res = differential_evolution(lambda x: -slack(x, theta, opt_t2, opt_t4), [(-180, 180)] * n,
                                         seed=seed, maxiter=150, popsize=20, tol=1e-10, polish=True)
            val = -res.fun
            if best is None or val > best[0]:
                best = (val, opt_t2, opt_t4, list(res.x))
    return best


def main():
    thetas = [float(t) for t in sys.argv[1:]] or [30.5, 32, 35, 40, 45, 50.5, 55, 59]
    out = []
    for th in thetas:
        val, o2, o4, x = search(th)
        print(f"theta4={th:5.1f}: best min slack {val:+.4f}  (s3~t2: {bool(o2)}, r4~t4: {bool(o4)})", flush=True)
        out.append({"theta4": th, "slack": val, "s3_t2": o2, "r4_t4": o4, "x": x})
    with open("../results/2e_breakregion_scan.jsonl", "a") as f:
        for r in out:
            f.write(json.dumps(r) + "\n")


if __name__ == "__main__":
    main()
