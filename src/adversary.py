"""Adversarial sub-fill search (2d): is there a lattice-only configuration around the strip of a case in
which no independent set S near the strip is deletable (5|N(S)| <= 14|S|)?

Model (LATTICE-ONLY: every vertex other than the strip lies on the triangular lattice of one edge class;
off-lattice points at the break are NOT modelled).
- Strip p0..p7, q0..q6 and the case's t_i placed for one admissible turn vector; all present.
- Candidates: points p_start(c) + (a + b w) E_c of every class lattice, on the interior side of the strip
  polyline (left of the nearest strip edge; the lines are extended beyond p0 and p7), at Euclidean
  distance <= R from the strip, and offered to class c if dist(x, class-c edges) <= dist(x, other
  edges) + BAND, so both lattices compete near the break. Coinciding candidates are merged.
- Variables z_x in {0,1}. Points at distance < 1 exclude each other; edges = unit distances.
- Case facts: deg p0 = 3 (p0 has exactly one neighbour p-1 besides p1, q0); p-1: deg <= 4, deg 4 only if
  p-1 ~ q0, at most 2 neighbours besides p0, q0, not adjacent to p_j, q_j, t_j (j >= 1); deg p1..p6 = 4
  (exactly the strip neighbours); deg p7 = 4 (two neighbours U7a, U7b besides p6, q6); q1..q5 have exactly
  two neighbours outside {p_i, p_{i+1}, q_{i-1}, q_{i+1}} (Lemma 8); no common neighbour of q_h, q_{h+1}
  other than p_{h+1} (s_h != r_{h+1}); min degree >= 3 for points at distance <= R - 2.
- Deletion cuts, generated lazily. For an independent position set S inside (distance <= R - 2):
  all of S present  =>  sum_{u in Gamma(S)} z_u >= floor(14|S|/5) + 1, written linearly as
  sum z_u >= need * (sum_{v in S} z_v - |S| + 1). (The bare cut "not all of S present" would be unsound:
  more neighbours can make S non-deletable.) Independent pairs at distance < 2 are added upfront.
- Separation: exact ILP (HiGHS) maximising 14|S| - 5|N(S)| over independent S among the present points
  at distance <= R - 2 (strip vertices included); up to K sets per round (no-good between them).
- Stop: master infeasible (no lattice-only fill survives at this R), or separation value < 0 (a survivor,
  saved to results/2d_survivor_R*.json/.svg and re-checked).

Usage: python adversary.py CASE_ID THETA_DEG_AT_BREAK R [R ...] [--time T]
"""

from __future__ import annotations

import cmath
import json
import math
import sys
import time

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from case_check import ROOT
from obstruction import W, seg_dist, strip_points

TOL = 1e-7
BAND = 1.0
K = 10
M5, NUM = 5, 14


def load_case(cid):
    t = cid.split("-")[1]
    for ln in (ROOT / "cases" / "m5" / f"{t}.jsonl").read_text().splitlines():
        c = json.loads(ln)
        if c["id"] == cid:
            return c
    raise KeyError(cid)


def cross(u, v):
    return u.real * v.imag - u.imag * v.real


def build(case, th, R):
    pts, e, frames = strip_points(case, th)
    L = case["L"]
    cls = case["edge_class"]
    segs = [(pts[f"p{j}"], pts[f"p{j + 1}"], e[j], cls[j]) for j in range(L)]

    def interior(x):
        ds = [seg_dist(x, a, b) for a, b, _, _ in segs]
        dm = min(ds)
        return any(cross(segs[j][2], x - segs[j][0]) >= -1e-9 for j in range(L) if ds[j] <= dm + 1e-9), dm

    fixed = dict(pts)
    cand = []
    for c, (o, E, js) in frames.items():
        mine = [s for s in segs if s[3] == c]
        other = [s for s in segs if s[3] != c]
        for a in range(-3 * R - L - 6, 3 * R + L + 7):
            for b in range(0, 2 * R + 4):
                x = o + (a + b * W) * E
                ok, dm = interior(x)
                if not ok or dm > R + 1e-9:
                    continue
                dmine = min(seg_dist(x, s[0], s[1]) for s in mine)
                dother = min((seg_dist(x, s[0], s[1]) for s in other), default=math.inf)
                if dmine > dother + BAND:
                    continue
                if any(abs(x - y) < TOL for y in fixed.values()):
                    continue
                if any(abs(x - y) < TOL for _, y, _ in cand):
                    continue
                cand.append((dm, x, c))
    names = list(fixed) + [f"x{i}" for i in range(len(cand))]
    pos = [fixed[n] for n in fixed] + [x for _, x, _ in cand]
    dist = [min(seg_dist(p, a, b) for a, b, _, _ in segs) for p in pos]
    n = len(names)
    P = np.array(pos)
    adj = [[] for _ in range(n)]
    conf = []
    for i in range(n):
        d = np.abs(P[i + 1:] - P[i])
        for k in np.nonzero(np.abs(d - 1) < TOL)[0]:
            j = i + 1 + k
            adj[i].append(j)
            adj[j].append(i)
        for k in np.nonzero(d < 1 - TOL)[0]:
            conf.append((i, i + 1 + k))
    tags = []
    for nm in fixed:
        rep = case["vertices"].get(nm, [])
        tags.append(rep[-1][0] if rep else 0)
    tags += [c for _, _, c in cand]
    build.extra = {"tags": tags, "frames": frames, "segs": segs}
    return names, pos, dist, adj, conf, len(fixed), pts


def clean_set(case, names, pos, adj, nfix, extra):
    """Vertices whose whole unit neighbourhood is modelled: strip p_i (exact degree facts), and any other
    vertex v such that (a) each of the six positions of v's own lattice at unit distance is a modelled
    position, or truly excluded (closer than 1 to a strip point, or strictly below an actual strip edge),
    and (b) no position of another lattice lies within distance 2 of v (away from the break fault)."""
    tags, frames, segs = extra["tags"], extra["frames"], extra["segs"]
    P = np.array(pos[:len(tags)])
    fixedP = P[:nfix]
    L = case["L"]
    C = set(i for i, nm in enumerate(names[:len(tags)]) if nm[0] == "p" and nm[1:].isdigit())

    def excluded(y):
        if np.min(np.abs(fixedP - y)) < 1 - TOL:
            return True
        for a, b, e, _ in segs:
            t = ((y - a) * e.conjugate()).real
            if 1e-9 < t < 1 - 1e-9 and cross(e, y - a) < -1e-9:
                return True
        return False

    for i in range(len(tags)):
        if i in C:
            continue
        x, c = P[i], tags[i]
        E = frames[c][1]
        ok = True
        for k in range(6):
            y = x + E * W ** k
            d = np.abs(P - y)
            j = int(np.argmin(d))
            if d[j] < TOL and (tags[j] == c or names[j][0] != "x"):
                continue
            if excluded(y):
                continue
            ok = False
            break
        if not ok:
            continue
        near = np.nonzero(np.abs(P - x) <= 2 + TOL)[0]
        if any(tags[j] != c and not (names[j][0] == "p" and names[j][1:].isdigit()) for j in near):
            continue
        C.add(i)
    return C


class Master:
    def __init__(self, case, names, pos, dist, adj, conf, nfix, R, clean=False):
        self.n = n = len(names)
        self.names, self.pos, self.dist, self.adj = names, pos, dist, adj
        self.idx = {nm: i for i, nm in enumerate(names)}
        self.lb = np.zeros(n)
        self.ub = np.ones(n)
        self.lb[:nfix] = 1
        self.rows = []  # (dict coef, lo, hi)
        self.ncuts = 0
        self.R = R
        I = self.idx
        for i, j in conf:
            self.rows.append(({i: 1, j: 1}, -np.inf, 1))
        L, h = case["L"], case["h"]
        strip = {f"p{i}" for i in range(L + 1)} | {f"q{i}" for i in range(L)} | {n_ for n_ in case["vertices"] if n_[0] == "t"}

        def nb(v):
            return adj[I[v]]

        # clean variant: virtual stand-ins for vertices that may be off-lattice (p-1, U7a, U7b, s_h, r_{h+1});
        # each is adjacent only to its anchor, never in S, no min-degree. Counting with them can only
        # overcount N(S), so a cut stays valid and infeasibility stays meaningful.
        self.virt = {}
        if clean:
            anchors = {"vP": "p0", "vU7a": f"p{L}", "vU7b": f"p{L}"}
            if h is not None:
                anchors.update({f"vS{h}": f"q{h}", f"vR{h + 1}": f"q{h + 1}"})
            for vn, an in anchors.items():
                k = len(self.names)
                self.names.append(vn); self.pos.append(complex("nan")); self.dist.append(0.0)
                adj.append([I[an]]); adj[I[an]].append(k)
                self.idx[vn] = k
                self.virt[vn] = k
            self.n = n = len(self.names)
            self.lb = np.concatenate([self.lb, np.zeros(len(anchors))])
            self.ub = np.concatenate([self.ub, np.ones(len(anchors))])
        V = self.virt
        # p0: exactly one neighbour besides p1, q0 (= p-1)
        pm = [u for u in nb("p0") if names[u] not in ("p1", "q0")]
        self.rows.append(({u: 1 for u in pm}, 1, 1))
        pm = [u for u in pm if u not in V.values()]
        far = {I[v] for v in strip if v[0] in "pqt" and v not in ("p0", "q0", "p-1")}
        for u in pm:
            if any(w in far for w in adj[u]):
                self.ub[u] = 0
                continue
            Mbig = len(adj[u])
            others = [w for w in adj[u] if names[w] not in ("p0", "q0")]
            capd = 4 if I["q0"] in adj[u] else 3
            # deg(u) <= capd if present
            co = {w: 1 for w in adj[u]}
            co[u] = co.get(u, 0) + Mbig
            self.rows.append((co, -np.inf, capd + Mbig))
            co = {w: 1 for w in others}
            co[u] = co.get(u, 0) + Mbig
            self.rows.append((co, -np.inf, 2 + Mbig))
        # p1..p6: exactly the strip neighbours
        for i in range(1, L):
            keep = {f"p{i - 1}", f"p{i + 1}", f"q{i - 1}", f"q{i}"}
            for u in nb(f"p{i}"):
                if names[u] not in keep:
                    self.ub[u] = 0
        # p7: exactly two neighbours besides p6, q6
        ex = [u for u in nb(f"p{L}") if names[u] not in (f"p{L - 1}", f"q{L - 1}")]
        self.rows.append(({u: 1 for u in ex}, 2, 2))
        if clean:  # at most one virtual U per real lattice gap: order them
            self.rows.append(({V["vU7a"]: 1, V["vU7b"]: -1}, 0, np.inf))
        # q1..q5: exactly two further neighbours
        for i in range(1, L - 1):
            ref = {f"p{i}", f"p{i + 1}", f"q{i - 1}", f"q{i + 1}"}
            ex = [u for u in nb(f"q{i}") if names[u] not in ref]
            self.rows.append(({u: 1 for u in ex}, 2, 2))
        # s_h != r_{h+1}
        if h is not None:
            for u in set(nb(f"q{h}")) & set(nb(f"q{h + 1}")):
                if names[u] != f"p{h + 1}" and u not in V.values():
                    self.ub[u] = 0
        # min degree >= 3 inside
        self.inner = [i for i in range(n) if dist[i] <= R - 2 + 1e-9 and i not in V.values()]
        if clean:
            C = clean_set(case, names, pos, adj, nfix, build.extra)
            self.inner = [i for i in self.inner if i in C]
            self.nclean = len(self.inner)
        for i in self.inner:
            co = {w: 1 for w in adj[i]}
            co[i] = co.get(i, 0) - 3
            self.rows.append((co, 0, np.inf))
        # upfront pair cuts: independent pairs inside at distance < 2
        P = np.array(pos)
        inner = set(self.inner)
        npair = 0
        for i in self.inner:
            for j in self.inner:
                if j <= i:
                    continue
                d = abs(P[i] - P[j])
                if d < 1 + TOL or d > 2 + TOL:
                    continue
                self.add_cut([i, j])
                npair += 1
        self.npair = npair
        self.ncuts = 0

    def add_cut(self, S):
        need = (NUM * len(S)) // M5 + 1
        G = set()
        for v in S:
            G.update(self.adj[v])
        G -= set(S)
        co = {u: 1 for u in G}
        for v in S:
            co[v] = co.get(v, 0) - need
        self.rows.append((co, need * (1 - len(S)), np.inf))
        self.ncuts += 1

    def solve(self, tl):
        r, cols, vals, lo, hi = [], [], [], [], []
        for k, (co, l, h) in enumerate(self.rows):
            for c, v in co.items():
                r.append(k); cols.append(c); vals.append(v)
            lo.append(l); hi.append(h)
        A = sparse.csr_matrix((vals, (r, cols)), shape=(len(self.rows), self.n))
        obj = -np.ones(self.n)  # prefer dense fills
        res = milp(obj, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(self.n),
                   bounds=Bounds(self.lb, self.ub), options={"time_limit": tl, "mip_rel_gap": 0.05})
        if res.status == 2:
            return "infeasible", None
        if res.x is None:
            return f"limit({res.status})", None
        return "ok", [i for i in range(self.n) if res.x[i] > 0.5]


def separate(adj, inner, present, k=K, tl=120):
    """Exact max of 14|S| - 5|N(S)| over independent S in inner ∩ present; up to k sets with value >= 0."""
    pres = set(present)
    X = [v for v in inner if v in pres]
    xi = {v: i for i, v in enumerate(X)}
    U = sorted({u for v in X for u in adj[v] if u in pres})
    yi = {u: len(X) + i for i, u in enumerate(U)}
    nv = len(X) + len(U)
    # find SMALLEST deletable sets: min |S| s.t. 14|S| - 5|N(S)| >= 0 (smaller S gives a stronger cut)
    cost = np.zeros(nv)
    cost[:len(X)] = 1
    rows, cols, vals, lo, hi = [], [], [], [], []
    r = 0
    rows += [r] * nv; cols += list(range(nv)); vals += [NUM] * len(X) + [-M5] * len(U); lo.append(0); hi.append(np.inf)
    r += 1
    for v in X:
        for u in adj[v]:
            if u not in pres:
                continue
            if u in xi and v < u:
                rows += [r, r]; cols += [xi[v], xi[u]]; vals += [1, 1]; lo.append(-np.inf); hi.append(1); r += 1
            rows += [r, r]; cols += [xi[v], yi[u]]; vals += [1, -1]; lo.append(-np.inf); hi.append(0); r += 1
    rows += [r] * len(X); cols += list(range(len(X))); vals += [1] * len(X); lo.append(1); hi.append(np.inf); r += 1
    found, best = [], None
    for _ in range(k):
        A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, nv))
        res = milp(cost, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nv), bounds=Bounds(0, 1),
                   options={"time_limit": tl, "mip_rel_gap": 0})
        if res.x is None:
            if best is None:
                best = (-1, [], 0, res.status == 2)  # no deletable set at all (infeasible = proven)
            break
        S = [X[i] for i in range(len(X)) if res.x[i] > 0.5]
        N = {u for v in S for u in adj[v] if u in pres}
        val = NUM * len(S) - M5 * len(N)
        if best is None:
            best = (val, S, len(N), res.status == 0)
        if val < 0:
            break
        found.append(S)
        rows += [r] * len(S); cols += [xi[v] for v in S]; vals += [1] * len(S)
        lo.append(-np.inf); hi.append(len(S) - 1); r += 1
    return found, best


def max_value(adj, inner, present, tl=600):
    """Second, independent formulation: exact max of 14|S| - 5|N(S)| over nonempty independent S."""
    pres = set(present)
    X = [v for v in inner if v in pres]
    xi = {v: i for i, v in enumerate(X)}
    U = sorted({u for v in X for u in adj[v] if u in pres})
    yi = {u: len(X) + i for i, u in enumerate(U)}
    nv = len(X) + len(U)
    cost = np.concatenate([-NUM * np.ones(len(X)), M5 * np.ones(len(U))])
    rows, cols, vals, lo, hi, r = [], [], [], [], [], 0
    for v in X:
        for u in adj[v]:
            if u not in pres:
                continue
            if u in xi and v < u:
                rows += [r, r]; cols += [xi[v], xi[u]]; vals += [1, 1]; lo.append(-np.inf); hi.append(1); r += 1
            rows += [r, r]; cols += [xi[v], yi[u]]; vals += [1, -1]; lo.append(-np.inf); hi.append(0); r += 1
    rows += [r] * len(X); cols += list(range(len(X))); vals += [1] * len(X); lo.append(1); hi.append(np.inf); r += 1
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, nv))
    res = milp(cost, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(nv), bounds=Bounds(0, 1),
               options={"time_limit": tl, "mip_rel_gap": 0})
    S = [X[i] for i in range(len(X)) if res.x[i] > 0.5]
    N = {u for v in S for u in adj[v] if u in pres}
    return NUM * len(S) - M5 * len(N), S, len(N), res.status == 0


def verify(case, M, present):
    """Independent re-check of a survivor: distances, facts, min degree, exact deletion ILP."""
    pres = set(present)
    P = M.pos
    bad = []
    real = [i for i in pres if M.names[i][0] != "v"]
    for i in real:
        for j in real:
            if i < j and abs(P[i] - P[j]) < 1 - TOL:
                bad.append(f"close {M.names[i]} {M.names[j]}")
    deg = {i: sum(1 for j in M.adj[i] if j in pres) for i in pres}
    I = M.idx
    if deg[I["p0"]] != 3:
        bad.append("deg p0")
    for i in range(1, case["L"] + 1):
        if deg[I[f"p{i}"]] != 4:
            bad.append(f"deg p{i}={deg[I[f'p{i}']]}")
    for i in M.inner:
        if i in pres and deg[i] < 3:
            bad.append(f"mindeg {M.names[i]}")
    return bad, max_value(M.adj, M.inner, present)


def svg(M, present, path, title):
    pres = {i for i in present if M.names[i][0] != "v"}
    xs = [M.pos[i].real for i in pres]
    ys = [M.pos[i].imag for i in pres]
    s, pad = 40, 1
    x0, y1 = min(xs) - pad, max(ys) + pad
    wdt, hgt = (max(xs) - x0 + pad) * s, (y1 - min(ys) + pad) * s
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{wdt:.0f}" height="{hgt + 30:.0f}">',
           f'<text x="5" y="20" font-size="14">{title}</text><g transform="translate(0,30)">']
    T = lambda p: ((p.real - x0) * s, (y1 - p.imag) * s)
    for i in pres:
        for j in M.adj[i]:
            if j in pres and i < j:
                a, b = T(M.pos[i]), T(M.pos[j])
                out.append(f'<line x1="{a[0]:.1f}" y1="{a[1]:.1f}" x2="{b[0]:.1f}" y2="{b[1]:.1f}" stroke="#999"/>')
    for i in pres:
        a = T(M.pos[i])
        nm = M.names[i]
        col = "#c00" if nm[0] != "x" else ("#06c" if M.dist[i] <= M.R - 2 + 1e-9 else "#aaa")
        out.append(f'<circle cx="{a[0]:.1f}" cy="{a[1]:.1f}" r="5" fill="{col}"/>')
        if nm[0] != "x":
            out.append(f'<text x="{a[0] + 6:.1f}" y="{a[1] + 12:.1f}" font-size="10">{nm}</text>')
    out.append("</g></svg>")
    path.write_text("\n".join(out))


def run(cid, th_break, R, budget, clean=False):
    case = load_case(cid)
    th = [0.0] * (case["L"] - 1)
    th[case["turns"].index("p")] = th_break
    t0 = time.time()
    names, pos, dist, adj, conf, nfix, pts = build(case, th, R)
    M = Master(case, names, pos, dist, adj, conf, nfix, R, clean=clean)
    adj = M.adj
    print(f"R={R} theta={th} clean={clean}: {len(names)} positions, {len(M.inner)} inside, {len(conf)} conflicts, "
          f"{M.npair} pair cuts, build {time.time() - t0:.1f}s", flush=True)
    it = 0
    hist = []
    while True:
        it += 1
        left = budget - (time.time() - t0)
        if left <= 5:
            return {"R": R, "theta": th, "status": "timeout", "iterations": it - 1, "cuts": M.ncuts, "hist": hist}
        ts = time.time()
        st, present = M.solve(min(left, 600))
        tm = time.time() - ts
        if st != "ok":
            print(f"  it {it}: master {st} ({tm:.1f}s), cuts {M.ncuts}", flush=True)
            return {"R": R, "theta": th, "status": "infeasible" if st == "infeasible" else st,
                    "iterations": it, "cuts": M.ncuts, "secs": round(time.time() - t0, 1), "hist": hist}
        ts = time.time()
        found, best = separate(adj, M.inner, present)
        tsp = time.time() - ts
        hist.append([it, round(tm, 2), round(tsp, 2), len(present), len(found), best[0] if best else None,
                     len(best[1]) if best else None])
        if it <= 5 or it % 10 == 0 or not found:
            print(f"  it {it}: master {tm:.1f}s |V|={len(present)}  sep {tsp:.1f}s  min deletable |S|={len(best[1])} value {best[0]}"
                  f"  new cuts {len(found)}  total cuts {M.ncuts}", flush=True)
        if not found:
            bad, chk = verify(case, M, present)
            stem = ROOT / "results" / f"2d_survivor_{cid}_R{R}_th{str(th_break).replace('.', 'p')}{'_clean' if clean else ''}"
            stem.with_suffix(".json").write_text(json.dumps({
                "id": cid, "theta": th, "R": R, "iterations": it,
                "present": [[names[i], round(pos[i].real, 6), round(pos[i].imag, 6), round(dist[i], 3)]
                            for i in present],
                "recheck_violations": bad, "recheck_best": [chk[0], [names[v] for v in chk[1]], chk[2], chk[3]]}))
            svg(M, present, stem.with_suffix(".svg"),
                f"{cid} theta={th_break:g} R={R}: survivor after {it} iterations; best value {chk[0]}")
            print(f"  SURVIVOR at R={R} after {it} iterations; recheck violations={bad or 'none'}, "
                  f"exact best value {chk[0]} (optimal={chk[3]}); saved {stem.name}.json/.svg", flush=True)
            return {"R": R, "theta": th, "status": "survivor", "iterations": it, "cuts": M.ncuts,
                    "secs": round(time.time() - t0, 1), "recheck": bad, "best": chk[0], "hist": hist}
        for S in found:
            M.add_cut(S)


def main():
    args = sys.argv[1:]
    budget = 900.0
    if "--time" in args:
        k = args.index("--time")
        budget = float(args[k + 1])
        args = args[:k] + args[k + 2:]
    clean = "--clean" in args
    args = [a for a in args if a != "--clean"]
    cid, thb, Rs = args[0], float(args[1]), [int(a) for a in args[2:]]
    for R in Rs:
        res = run(cid, thb, R, budget, clean)
        res["id"] = cid
        res["clean"] = clean
        print(f"R={R}: {res['status']} after {res['iterations']} iterations, {res['cuts']} cuts", flush=True)
        with open(ROOT / "results" / "2d_adversary.jsonl", "a") as f:
            f.write(json.dumps(res) + "\n")


if __name__ == "__main__":
    main()
