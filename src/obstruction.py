"""Obstruction test for the open m = 5 cases: fill the region above the strip with lattice points and
look for a deletable set (5|N(S)| <= 14|S|) near the strip.

Fill. The strip p0..p7, q0..q6 and the t_i of the case are placed for a concrete admissible turn
vector. Every edge class c (straight piece of the strip) carries its own triangular lattice
p_start(c) + (a + b w) E_c. A lattice point is offered to the class of its nearest strip edge, on
the interior side (b >= 0 in that frame; class 0 also a + b >= 0, the anchoring at p0: p_{-1} is the
apex left of q0). Points are kept greedily in order of distance to the strip (strip points first) if
they are at distance >= 1 from all kept points. For the reference "full lattice" all turns are 0.

Counting (conservative, so a found set is deletable for EVERY way of completing the fill): N(S) is
the union of the kept neighbours of S plus, for each v in S, free(v) = the number of further unit
neighbours that fit in the angular gaps between v's kept neighbours (a gap of angle g holds at most
ceil(g/60 deg) - 1 more), capped by the degree facts (deg p0 = 3, deg p1..p7 = 4, else 6).
S ranges over vertices at graph distance <= R - 2 from the strip inside the fill of radius R
(graph distance from {p0..p7}), so every kept neighbour of S lies in the fill.

Usage: python obstruction.py CASE_ID [R ...]
"""

from __future__ import annotations

import cmath
import json
import math
import random
import sys
import time
from collections import deque

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from case_check import ROOT

W = cmath.exp(1j * math.pi / 3)
TOL = 1e-7
TIME_LIMIT = 120


def strip_points(case, th):
    """Positions of the case's positioned vertices for turns th (degrees), plus the class frames."""
    L = case["L"]
    e, d = [], 0.0
    for j in range(L):
        if j > 0:
            d += th[j - 1]
        e.append(cmath.exp(-1j * math.radians(d)))
    pts = {}
    P = 0j
    for i in range(L + 1):
        pts[f"p{i}"] = P
        if i < L:
            pts[f"q{i}"] = P + W * e[i]
            P += e[i]
    for n in case["vertices"]:
        if n[0] == "t":
            i = int(n[1:])
            pts[n] = pts[f"p{i}"] + W * (e[i] + e[i + 1])
    cls = case["edge_class"]
    frames = {}
    for j in range(L):
        frames.setdefault(cls[j], (pts[f"p{j}"], e[j], []))[2].append(j)
    return pts, e, frames


def seg_dist(x, a, b):
    ab = b - a
    t = max(0.0, min(1.0, ((x - a) * ab.conjugate()).real / abs(ab) ** 2))
    return abs(x - (a + t * ab))


def build_fill(case, th, R):
    pts, e, frames = strip_points(case, th)
    L = case["L"]
    edges = [(pts[f"p{j}"], pts[f"p{j + 1}"], case["edge_class"][j]) for j in range(L)]
    reach = R + 2.0
    cands = []
    for c, (o, E, js) in frames.items():
        for a in range(-3 * R - L - 4, 3 * R + L + 5):
            for b in range(0, 2 * R + 3):
                if c == 0 and a + b < 0:
                    continue
                x = o + (a + b * W) * E
                dmin = min(seg_dist(x, p, q) for p, q, _ in edges)
                if dmin > reach:
                    continue
                near = min(edges, key=lambda ed: seg_dist(x, ed[0], ed[1]) - 1e-9 * (ed[2] == c))
                if near[2] != c:
                    continue
                cands.append((dmin, x))
    kept = dict(pts)
    order = sorted(cands, key=lambda t: (t[0], t[1].real, t[1].imag))
    k = 0
    for dmin, x in order:
        if all(abs(x - y) >= 1 - TOL for y in kept.values()):
            kept[f"x{k}"] = x
            k += 1
    names = list(kept)
    adj = {n: [] for n in names}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            if abs(abs(kept[a] - kept[b]) - 1) < TOL:
                adj[a].append(b)
                adj[b].append(a)
    # graph distance from the strip p0..pL
    dist = {f"p{i}": 0 for i in range(L + 1)}
    dq = deque(dist)
    while dq:
        u = dq.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                dq.append(v)
    return kept, adj, dist


def free_slots(v, kept, adj, L):
    cap = 3 if v == "p0" else 4 if v[0] == "p" and v[1:].isdigit() and 1 <= int(v[1:]) <= L else 6
    nb = adj[v]
    if not nb:
        return cap
    angs = sorted(math.degrees(cmath.phase(kept[u] - kept[v])) % 360 for u in nb)
    room = 0
    for i, a in enumerate(angs):
        g = (angs[(i + 1) % len(angs)] - a) % 360 or 360
        room += max(math.ceil(g / 60 - 1e-6) - 1, 0)
    return max(min(room, cap - len(nb)), 0)


def deletion(kept, adj, dist, R, L, m=5):
    region = {v for v, d in dist.items() if d <= R}
    inner = sorted(v for v in region if dist[v] <= R - 2)
    U = sorted({u for v in inner for u in adj[v]} | set(inner))
    x = {v: i + 1 for i, v in enumerate(inner)}
    y = {u: len(inner) + i + 1 for i, u in enumerate(U)}
    free = {v: free_slots(v, kept, adj, L) for v in inner}
    # ILP (HiGHS): maximise sum_v (14 - 5 free_v) x_v - 5 sum_u y_u, x independent, y_u >= x_v (u ~ v)
    nx, ny = len(inner), len(U)
    cost = np.zeros(nx + ny)
    for v in inner:
        cost[x[v] - 1] = -((3 * m - 1) - m * free[v])
    cost[nx:] = m
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = 0
    for v in inner:
        for u in adj[v]:
            if u in x and v < u:
                rows += [r, r]; cols += [x[v] - 1, x[u] - 1]; vals += [1, 1]; lo.append(-np.inf); hi.append(1); r += 1
            rows += [r, r]; cols += [x[v] - 1, y[u] - 1]; vals += [1, -1]; lo.append(-np.inf); hi.append(0); r += 1
    for v in inner:
        rows.append(r); cols.append(x[v] - 1); vals.append(1)
    lo.append(1); hi.append(np.inf); r += 1
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, nx + ny))
    res = milp(cost, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nx + ny),
               bounds=Bounds(0, 1), options={"time_limit": TIME_LIMIT, "mip_rel_gap": 0})
    model = [1 if res.x[i] > 0.5 else -1 for i in range(nx)]
    status = "optimal" if res.status == 0 else f"limit({res.status})"
    S = [v for v in inner if model[x[v] - 1] > 0]
    N = {u for v in S for u in adj[v]}
    ub = len(N) + sum(free[v] for v in S)
    val = (3 * m - 1) * len(S) - m * ub
    return val, S, ub, {v: free[v] for v in S if free[v]}, len(region), len(inner), status


def check_facts(case, kept, adj, h):
    """Degree facts of the strip in the fill (violations are reported)."""
    L, bad = case["L"], []
    if len(adj["p0"]) > 3:
        bad.append(f"deg p0 = {len(adj['p0'])}")
    for i in range(1, L):
        if len(adj[f"p{i}"]) != 4:
            bad.append(f"deg p{i} = {len(adj[f'p{i}'])}")
    for i in range(1, L - 1):
        ref = {f"p{i}", f"p{i + 1}", f"q{i - 1}", f"q{i + 1}"}
        extra = [u for u in adj[f"q{i}"] if u not in ref]
        if len(extra) != 2:
            bad.append(f"q{i} has {len(extra)} further neighbours")
    if h is not None:
        ns = [u for u in adj[f"q{h}"] if u in adj.get(f"q{h + 1}", [])]
        common = [u for u in ns if u not in (f"p{h + 1}",)]
        if common:
            bad.append(f"s{h} = r{h + 1} (break not respected)")
    return bad


def run(case, th, Rs, label):
    out = []
    for R in Rs:
        t0 = time.time()
        kept, adj, dist = build_fill(case, th, R)
        val, S, ub, fr, nreg, ninner, status = deletion(kept, adj, dist, R, case["L"])
        found = val >= 0
        reach = max(dist[v] for v in S)
        out.append({"label": label, "theta_deg": [round(t, 2) for t in th], "R": R, "region": nreg,
                    "inner": ninner, "found": found, "value": val, "size": len(S), "ub": ub,
                    "S_strip": sorted(v for v in S if v[0] != "x"),
                    "S_pos": [[v, round(kept[v].real, 4), round(kept[v].imag, 4), dist[v]] for v in S], "S_lattice": sum(v[0] == "x" for v in S),
                    "free_in_S": sum(fr.values()), "reach": reach, "facts": check_facts(case, kept, adj, case["h"]),
                    "secs": round(time.time() - t0, 1), "solver": status})
        r = out[-1]
        print(f"  {label:28s} R={R} region={nreg:4d} inner={ninner:4d} {'FOUND' if found else 'not found':9s} "
              f"value={val:4d} |S|={len(S):3d} UB={ub:4d} strip-part={r['S_strip']} reach={reach} "
              f"facts={r['facts'] or 'ok'} {r['secs']}s {status}", flush=True)
    return out


def admissible_thetas(case, n, rng):
    """Turn vectors (degrees) for the case: p-turns > 0, total < 60, (3.6), and the penny condition
    |s_h - r_{h+1}| >= 1 (checked on the filled points by the greedy anyway)."""
    L, h, st = case["L"], case["h"], case["turns"]
    out = []
    tries = 0
    while len(out) < n and tries < 100000:
        tries += 1
        th = [rng.uniform(0.5, 59.5) if s == "p" else 0.0 for s in st]
        if sum(th) >= 59.5:
            continue
        if h is not None and th[h - 1] + 2 * th[h] + th[h + 1] < 60:
            continue
        if h is not None:
            # |s_h - r_{h+1}| = 2*sqrt(3)*sin(theta_{h+1}/2) when theta_h = theta_{h+2} = 0; check directly
            pts, e, _ = strip_points(case, th)
            sh = pts[f"q{h}"] + W * e[h]          # s_h: direction 60 deg from q_h in frame of e_h
            rh = pts[f"q{h + 1}"] + W * W * e[h + 1]  # r_{h+1}: direction 120 deg from q_{h+1}
            if abs(sh - rh) < 1:
                continue
        out.append(th)
    return out


def main():
    cid = sys.argv[1]
    Rs = [int(x) for x in sys.argv[2:]] or [4, 5, 6]
    t = cid.split("-")[1]
    case = [json.loads(l) for l in (ROOT / "cases" / "m5" / f"{t}.jsonl").read_text().splitlines()
            if json.loads(l)["id"] == cid][0]
    rng = random.Random(1)
    res = {"id": cid, "runs": []}
    print(cid)
    res["runs"] += run(case, [0.0] * (case["L"] - 1), Rs, "full lattice (all turns 0)")
    ths = admissible_thetas(case, 4, rng)
    # also a deterministic sweep of the break turn for single-turn cases
    for th in ths:
        res["runs"] += run(case, th, Rs, "break respected")
    with open(ROOT / "results" / "2c_obstruction.jsonl", "a") as f:
        f.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main()
