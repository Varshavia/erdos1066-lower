"""Penny-graph utilities: separation check, unit-distance edges, exact independence number."""

from __future__ import annotations

import math

from pysat.examples.rc2 import RC2
from pysat.formula import WCNF

TOL = 1e-9


def check_and_edges(pts: dict, tol: float = TOL):
    """Return (edges, min_gap). Raise if two points are closer than 1 - tol.

    min_gap is the smallest |dist - 1| among non-unit pairs: a margin for the numerics.
    """
    keys = list(pts)
    edges, min_gap = [], math.inf
    for a in range(len(keys)):
        xa, ya = pts[keys[a]]
        for b in range(a + 1, len(keys)):
            xb, yb = pts[keys[b]]
            d = math.hypot(xa - xb, ya - yb)
            if d < 1 - tol:
                raise ValueError(f"points {keys[a]} {keys[b]} at distance {d}")
            if abs(d - 1) <= tol:
                edges.append((keys[a], keys[b]))
            else:
                min_gap = min(min_gap, d - 1)
    return edges, min_gap


def independence(vertices, edges, weights=None):
    """Exact maximum (weight) independent set by MaxSAT. Returns (alpha, set)."""
    idx = {v: i + 1 for i, v in enumerate(vertices)}
    w = WCNF()
    for u, v in edges:
        w.append([-idx[u], -idx[v]])
    for v in vertices:
        w.append([idx[v]], weight=1 if weights is None else weights[v])
    with RC2(w) as rc2:
        model = rc2.compute()
    chosen = [v for v in vertices if model[idx[v] - 1] > 0]
    total = len(chosen) if weights is None else sum(weights[v] for v in chosen)
    return total, chosen
