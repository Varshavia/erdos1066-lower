"""Random rigid penny graphs: start from a unit triangle, repeatedly add a point at distance 1
from two existing points (chosen at random among valid ones, weighted towards many contacts),
then compute alpha/n exactly.

Usage: python grow.py N SAMPLES BIAS SEED
BIAS > 0 prefers candidates with more contacts (weight contacts**BIAS).
"""

from __future__ import annotations

import math
import random
import sys

from graph import TOL, check_and_edges, independence


def candidates(pts):
    out = []
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            (xa, ya), (xb, yb) = pts[i], pts[j]
            d = math.hypot(xb - xa, yb - ya)
            if not (1 - TOL < d < 2 - TOL):
                continue
            mx, my = (xa + xb) / 2, (ya + yb) / 2
            h = math.sqrt(1 - (d / 2) ** 2)
            ux, uy = -(yb - ya) / d, (xb - xa) / d
            for s in (1, -1):
                c = (mx + s * h * ux, my + s * h * uy)
                ds = [math.hypot(c[0] - x, c[1] - y) for x, y in pts]
                if min(ds) >= 1 - TOL:
                    out.append((c, sum(abs(e - 1) <= TOL for e in ds)))
    return out


def grow(n, bias, rng):
    pts = [(0.0, 0.0), (1.0, 0.0), (0.5, math.sqrt(3) / 2)]
    while len(pts) < n:
        cs = candidates(pts)
        if not cs:
            break
        ws = [k ** bias for _, k in cs]
        pts.append(rng.choices([c for c, _ in cs], weights=ws)[0])
    return pts


if __name__ == "__main__":
    n, samples, bias, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    rng = random.Random(seed)
    best = None
    for s in range(samples):
        pts = dict(enumerate(grow(n, bias, rng)))
        edges, _ = check_and_edges(pts)
        a, _ = independence(list(pts), edges)
        r = a / len(pts)
        best = r if best is None else min(best, r)
        print(f"sample {s}: n={len(pts)} edges={len(edges)} alpha={a} ratio={r:.4f}", flush=True)
    print(f"min ratio {best:.4f} (5/16 = 0.3125)")
