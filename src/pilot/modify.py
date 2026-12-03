"""Small modifications of the Pach-Toth chain, measured by the independence number per
period (2 blocks = 32 points, alpha slope 10 for the original: ratio 10/32 = 5/16).

  delete  : remove point i of every block of one phase (or both phases).
  attach  : add a point at distance exactly 1 from two chain points, >= 1 from all others,
            repeated in every period.
  attach2 : add two compatible attachment points per period (greedy over the best singles).
  stack   : translated copies chain + j*v whose points touch the chain at >= 2 contacts.

Slope = alpha(B2 blocks) - alpha(B1 blocks), divided by the number of periods added, compared
with 5/16 of the points added.

Usage: python modify.py delete|attach|attach2|stack
"""

from __future__ import annotations

import itertools
import math
import sys
import time

from graph import TOL, check_and_edges, independence
from pt import FIRST, OFFSET, SECOND, chain

B1, B2 = 8, 16  # blocks; slope over (B2 - B1) / 2 periods


def alpha_of(pts):
    edges, gap = check_and_edges(pts)
    a, _ = independence(list(pts), edges)
    return a, gap


def slope(build):
    p1, p2 = build(B1), build(B2)
    a1, g1 = alpha_of(p1)
    a2, g2 = alpha_of(p2)
    periods = (B2 - B1) / 2
    return (a2 - a1) / periods, (len(p2) - len(p1)) / periods, a2, len(p2), min(g1, g2)


def report(label, build):
    try:
        da, dn, a, n, gap = slope(build)
    except ValueError as e:
        print(f"{label}: invalid ({e})")
        return None
    flag = " <-- below 5/16" if da / dn < 5 / 16 - 1e-12 else ""
    print(f"{label}: per period alpha {da:g} / {dn:g} = {da / dn:.4f}; "
          f"whole n={n} alpha={a} ratio={a / n:.4f} gap={gap:.4f}{flag}", flush=True)
    return da / dn


def delete():
    for phase, i in itertools.product((0, 1, "both"), range(16)):
        def build(B, phase=phase, i=i):
            return {k: v for k, v in chain(B).items()
                    if not (k[1] == i and (phase == "both" or k[0] % 2 == phase))}
        report(f"delete phase={phase} i={i:2d}", build)


def attachment_candidates():
    """Points at distance 1 from two points of a 4-block window, >= 1 from all of it.

    Only candidates near the middle period (blocks 2, 3) are kept, one per orbit.
    """
    pts = chain(6)
    keys = list(pts)
    cands = []
    for a, b in itertools.combinations(keys, 2):
        (xa, ya), (xb, yb) = pts[a], pts[b]
        d = math.hypot(xb - xa, yb - ya)
        if not (1 - TOL < d < 2 - TOL) or {a[0], b[0]} - {2, 3}:
            continue
        mx, my = (xa + xb) / 2, (ya + yb) / 2
        h = math.sqrt(1 - (d / 2) ** 2)
        ux, uy = -(yb - ya) / d, (xb - xa) / d
        for sgn in (1, -1):
            c = (mx + sgn * h * ux, my + sgn * h * uy)
            if all(math.hypot(c[0] - x, c[1] - y) >= 1 - TOL for x, y in pts.values()):
                if all(math.hypot(c[0] - e[0], c[1] - e[1]) > 1e-6 for e, _ in cands):
                    contacts = sum(abs(math.hypot(c[0] - x, c[1] - y) - 1) <= TOL
                                   for x, y in pts.values())
                    cands.append((c, contacts))
    return cands


def with_extra(extra):
    """Chain with extra points, given relative to period 1 (blocks 2, 3), repeated."""
    def build(B):
        pts = chain(B)
        for k in range(B // 2):
            for j, (x, y) in enumerate(extra):
                pts[("x", k, j)] = (x + (k - 1) * OFFSET[0], y + (k - 1) * OFFSET[1])
        return pts
    return build


def attach():
    cands = attachment_candidates()
    print(f"{len(cands)} attachment points (contacts: "
          f"{sorted({c for _, c in cands})})", flush=True)
    good = []
    for idx, (c, contacts) in enumerate(cands):
        r = report(f"attach #{idx:3d} contacts={contacts}", with_extra([c]))
        if r is not None:
            good.append((r, idx))
    return cands, sorted(good)


def attach2():
    cands, good = attach()
    best = [cands[i][0] for _, i in good[:25]]
    print(f"pairs among the {len(best)} best singles", flush=True)
    for c1, c2 in itertools.combinations(best, 2):
        if math.hypot(c1[0] - c2[0], c1[1] - c2[1]) < 1 - TOL:
            continue
        report(f"attach2 ({c1[0]:.3f},{c1[1]:.3f}) ({c2[0]:.3f},{c2[1]:.3f})",
               with_extra([c1, c2]))


def stack():
    """Translations v with >= 2 unit contacts between chain and chain + v, no overlaps."""
    base = chain(6)
    mid = {k: p for k, p in base.items() if k[0] in (2, 3)}
    seen = []
    pairs = [(a, b) for a in mid.values() for b in base.values()]
    diffs = [(a[0] - b[0], a[1] - b[1]) for a, b in pairs]
    diffs = [d for d in diffs if 0.5 < math.hypot(*d) < 9]
    print(f"{len(diffs)} difference vectors", flush=True)
    t0 = time.time()
    for d1, d2 in itertools.combinations(diffs, 2):
        if time.time() - t0 > 240:
            print("stack: time cap", flush=True)
            break
        dd = math.hypot(d2[0] - d1[0], d2[1] - d1[1])
        if not (TOL < dd < 2 - TOL):
            continue
        mx, my = (d1[0] + d2[0]) / 2, (d1[1] + d2[1]) / 2
        h = math.sqrt(1 - (dd / 2) ** 2)
        ux, uy = -(d2[1] - d1[1]) / dd, (d2[0] - d1[0]) / dd
        for sgn in (1, -1):
            v = (mx + sgn * h * ux, my + sgn * h * uy)
            # v is a translation with contacts; reduce modulo OFFSET and skip duplicates
            if abs(v[0] * OFFSET[1] - v[1] * OFFSET[0]) / math.hypot(*OFFSET) < 1:
                continue  # copies along the strip itself overlap
            key = v
            if any(math.hypot(key[0] - s[0], key[1] - s[1]) < 1e-6 for s in seen):
                continue
            ok, contacts = True, 0
            for (x, y) in mid.values():
                for (p, q) in base.values():
                    e = math.hypot(x + v[0] - p, y + v[1] - q)
                    if e < 1 - TOL:
                        ok = False
                        break
                    contacts += abs(e - 1) <= TOL
                if not ok:
                    break
            if ok:
                seen.append(key)
    print(f"{len(seen)} valid stacking vectors", flush=True)
    for v in seen:
        def build(B, v=v):
            pts = {}
            for j in range(3):
                for k, (x, y) in chain(B).items():
                    pts[(j,) + k] = (x + j * v[0], y + j * v[1])
            return pts
        report(f"stack v=({v[0]:.4f},{v[1]:.4f}) 3 strips", build)


if __name__ == "__main__":
    {"delete": delete, "attach": attach, "attach2": attach2, "stack": stack}[sys.argv[1]]()
