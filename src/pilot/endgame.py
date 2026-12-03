"""End-game data for the Csizmadia-Swanepoel-de Groot lower-bound method.

For c = m/(4m-1), a minimal counterexample cannot contain a nonempty independent set S with
    m * |N(S)| <= (3m - 1) * |S|          (deletion lemma; de Groot Lemma 2.1, m = 6).
The proofs force a near-lattice patch next to the outer boundary and then exhibit such an S.

Here the forced patch is a piece of the triangular-lattice half-plane: rows 0..D-1 (row 0 is
the outer boundary, whose vertices have degree 4), Cartesian width W. Neighbours of S outside
the patch are unknown, so each vertex v of S is charged its free slots: the lattice directions
of v (inside the half-plane) whose position is not in the patch. Slots are not shared between
vertices of S (pessimistic, as in the proofs). Boundary-row vertices have no outward slots.

For each m we maximise (3m-1)|S| - m * UB(N(S)) by MaxSAT and report the smallest patches with
value >= 0, i.e. the patches whose forcing would finish the proof.

Usage: python endgame.py MAXW MAXD
"""

from __future__ import annotations

import sys

from pysat.examples.rc2 import RC2
from pysat.formula import WCNF

DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]  # a + b*omega, omega = e^{i pi/3}


def patch(W, D):
    """Lattice points a + b*omega with 0 <= b < D and 0 <= a + b/2 <= W - 1."""
    pts = set()
    for b in range(D):
        for a in range(-b, W):
            if 0 <= 2 * a + b <= 2 * (W - 1):
                pts.add((a, b))
    return pts


def best_set(pts, m):
    idx = {p: i + 1 for i, p in enumerate(sorted(pts))}
    nv = len(idx)
    y = {p: nv + i for p, i in idx.items()}  # y_p: p is a neighbour of S
    w = WCNF()
    free = {}
    for p in pts:
        nbrs = [(p[0] + da, p[1] + db) for da, db in DIRS]
        nbrs = [q for q in nbrs if q[1] >= 0]  # half-plane: nothing below the boundary row
        free[p] = sum(q not in pts for q in nbrs)
        for q in nbrs:
            if q in pts:
                w.append([-idx[p], -idx[q]])      # S independent
                w.append([-idx[p], y[q]])         # q in N(S)
        gain = (3 * m - 1) - m * free[p]
        if gain > 0:
            w.append([idx[p]], weight=gain)
        elif gain < 0:
            w.append([-idx[p]], weight=-gain)
        w.append([-y[p]], weight=m)
    with RC2(w) as rc2:
        model = rc2.compute()
    S = [p for p in pts if model[idx[p] - 1] > 0]
    N = {q for p in S for da, db in DIRS for q in [(p[0] + da, p[1] + db)] if q in pts}
    ub = len(N) + sum(free[p] for p in S)
    return (3 * m - 1) * len(S) - m * ub, S, ub


if __name__ == "__main__":
    maxw, maxd = int(sys.argv[1]), int(sys.argv[2])
    for m in (9, 8, 7, 6, 5, 4, 3):
        found = []
        for D in range(1, maxd + 1):
            for W in range(1, maxw + 1):
                pts = patch(W, D)
                val, S, ub = best_set(pts, m)
                if val >= 0 and S:
                    found.append((len(pts), W, D, len(S), ub))
                    break
        c = f"{m}/{4 * m - 1}"
        if found:
            n, W, D, s, ub = min(found)
            per_depth = ", ".join(f"D={d}:W={w}" for _, w, d, _, _ in found)
            print(f"m={m} c={c}: smallest patch {n} pts (W={W}, D={D}), |S|={s}, |N(S)|<={ub}; "
                  f"min width per depth: {per_depth}", flush=True)
        else:
            print(f"m={m} c={c}: no patch up to W={maxw}, D={maxd}", flush=True)
