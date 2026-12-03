"""Capacity relaxation for the break of h3 zzzpzz (2e). Sound for "no" up to floating point and grid.

For theta4 and positions s3 = q3 + u(phi), r4 = q4 + u(psi):
  need_A: s3 has >= 3 neighbours outside N_A  (deletion lemma on S_A = {p0, q1, p3, s3})
  need_B: r4 has >= 3 neighbours outside N_B  (deletion lemma on S_B = {p0, p2, q3, p5, r4})
Neighbours that count: s3: t2 (iff |s3 - t2| = 1), r4 (iff |s3 - r4| = 1), free points; r4: t4 (iff
|r4 - t4| = 1), free points (s3 and t2 are in N_B). Free neighbours of a centre c are c + u(alpha) with:
  |y - o| > 1 for o in the strip points with closed neighbour lists (p_i, q_1..q_5) and the centre's
  anchor; |y - o| >= 1 for open-list points (t_i, q0, q6) and for the other break vertex; pairwise >= 1
  among themselves (>= 60 deg apart). Constraints between s3's and r4's free neighbours are DROPPED
  (relaxation), so capacity(s3) and capacity(r4) are computed independently: if even the relaxation fails
  for every (phi, psi), no configuration exists.
Positions: s3 and r4 at distance > 1 from closed-list strip points (except their anchor), >= 1 from
open ones and from each other.
Max number of directions >= 60 deg apart in an allowed set of the circle: greedy from every arc start.
"""

from __future__ import annotations

import json
import math
import sys

import numpy as np

from breakregion import geometry

CLOSED = ["p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7", "q1", "q2", "q3", "q4", "q5"]
OPENL = ["q0", "q6", "t1", "t2", "t4"]
EPS = 1e-9


def forbidden(c, obstacles):
    """List of (centre angle, half width, strict) arcs of directions alpha with |c + u(alpha) - o| < 1
    (or <= 1 if strict)."""
    arcs = []
    for o, strict in obstacles:
        D = abs(o - c)
        if D >= 2 + 1e-12:
            continue
        hw = math.degrees(math.acos(min(1.0, D / 2)))
        arcs.append((math.degrees(math.atan2((o - c).imag, (o - c).real)), hw, strict))
    return arcs


RES = 0.05
NG = int(round(360 / RES))
GRID = np.arange(NG) * RES
STEP60 = int(round(60 / RES))


def capacity(c, obstacles):
    """Max number of directions pairwise >= 60 deg apart in the allowed set (grid RES, greedy from
    every arc start; exact for unions of arcs up to the grid)."""
    ok = np.ones(NG, bool)
    for a, hw, strict in forbidden(c, obstacles):
        d = np.abs((GRID - a + 180) % 360 - 180)
        ok &= (d > hw + EPS) if strict else (d >= hw - EPS)
    if not ok.any():
        return 0, []
    if ok.all():
        return 6, [0, 60, 120, 180, 240, 300]
    ok2 = np.concatenate([ok, ok])
    idx = np.nonzero(ok2)[0]
    nxt = np.full(2 * NG + 1, -1)
    nxt[idx] = idx
    for k in range(2 * NG - 1, -1, -1):
        if nxt[k] < 0:
            nxt[k] = nxt[k + 1]
    starts = [i for i in range(NG) if ok[i] and not ok[i - 1]]
    best, bestset = 0, []
    for s0 in starts:
        chosen = [s0]
        cur = s0
        while True:
            t = cur + STEP60
            if t >= 2 * NG:
                break
            j = nxt[t]
            if j < 0 or j > s0 + NG - STEP60:
                break
            chosen.append(j)
            cur = j
        if len(chosen) > best:
            best, bestset = len(chosen), [float(GRID[k % NG]) for k in chosen]
    return best, bestset


def evaluate(theta, phi, psi, P):
    s3 = P["q3"] + complex(math.cos(math.radians(phi)), math.sin(math.radians(phi)))
    r4 = P["q4"] + complex(math.cos(math.radians(psi)), math.sin(math.radians(psi)))
    # positions valid?
    for nm in CLOSED:
        if nm != "q3" and abs(s3 - P[nm]) <= 1 + EPS:
            return None
        if nm != "q4" and abs(r4 - P[nm]) <= 1 + EPS:
            return None
    for nm in OPENL:
        if abs(s3 - P[nm]) < 1 - EPS or abs(r4 - P[nm]) < 1 - EPS:
            return None
    dsr = abs(s3 - r4)
    if dsr < 1 - EPS:
        return None
    t2adj = abs(abs(s3 - P["t2"]) - 1) < 1e-7
    t4adj = abs(abs(r4 - P["t4"]) - 1) < 1e-7
    sradj = abs(dsr - 1) < 1e-7
    obsA = [(P[n], True) for n in CLOSED] + [(P[n], False) for n in OPENL] + [(r4, False)]
    obsB = [(P[n], True) for n in CLOSED] + [(P[n], False) for n in OPENL] + [(s3, False)]
    capA, _ = capacity(s3, obsA)
    capB, _ = capacity(r4, obsB)
    # t2 / r4 / t4 adjacency already occupies a direction counted as an obstacle at distance 1: the
    # capacity counts free points only; adjacent named vertices are added
    gotA = capA + t2adj + sradj
    gotB = capB + t4adj
    return gotA, gotB, t2adj, t4adj, sradj


def scan(theta, step=1.0):
    P = geometry(theta)
    a_t2 = math.degrees(math.atan2((P["t2"] - P["q3"]).imag, (P["t2"] - P["q3"]).real))
    a_t4 = math.degrees(math.atan2((P["t4"] - P["q4"]).imag, (P["t4"] - P["q4"]).real))
    phis = list(np.arange(-90, 180, step)) + [a_t2 - 60, a_t2 + 60]
    psis = list(np.arange(-90, 180, step)) + [a_t4 + 60, a_t4 - 60]
    # r4 as apex of q4 and s3 (s3 ~ r4)
    best = None
    feasible = []
    for phi in phis:
        s3 = P["q3"] + complex(math.cos(math.radians(phi)), math.sin(math.radians(phi)))
        extra = []
        d = abs(s3 - P["q4"])
        if d < 2:
            base = math.degrees(math.atan2((s3 - P["q4"]).imag, (s3 - P["q4"]).real))
            hw = math.degrees(math.acos(d / 2))
            extra = [base + hw, base - hw]
        for psi in psis + extra:
            r = evaluate(theta, phi, psi, P)
            if r is None:
                continue
            gA, gB = r[0], r[1]
            score = min(gA - 3, gB - 3)
            if best is None or score > best[0]:
                best = (score, phi, psi, r)
            if gA >= 3 and gB >= 3:
                feasible.append((phi, psi, r))
    return best, feasible


def main():
    thetas = [float(t) for t in sys.argv[1:]]
    for th in thetas:
        best, feas = scan(th)
        print(f"theta4={th:5.2f}: {'FEASIBLE' if feas else 'infeasible'} ({len(feas)} grid points); best "
              f"min(gotA-3, gotB-3) = {best[0]} at phi={best[1]:.2f} psi={best[2]:.2f} "
              f"(s3 count {best[3][0]}, r4 count {best[3][1]}, s3~t2 {best[3][2]}, r4~t4 {best[3][3]}, s3~r4 {best[3][4]})",
              flush=True)
        with open("../results/2e_breakcap.jsonl", "a") as f:
            f.write(json.dumps({"theta4": th, "feasible_points": len(feas), "best": [best[0], best[1], best[2], list(best[3])],
                                "examples": [[p, q, list(r)] for p, q, r in feas[:5]]}) + "\n")


if __name__ == "__main__":
    main()
