"""Sub-step 1a validation: forcing.py's flat-case loop, rerun on the strip model with geom.py's oracle.

Every adjacency, coincidence and separation between points is decided by geom.classify on the
strip model's points (strip.build_case); nothing uses lattice arithmetic except
  - the slot rule (candidate neighbours = unit vectors of class 0, not on the outer side), and
  - the window (forcing.py's column range), both flat-case modelling choices of forcing.py.
At every step the oracle adjacency is compared with lattice adjacency, and the final outcome
(message, patch, set) with forcing.run.

Usage: python oracle_forcing.py [M] [L ...]
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.examples.rc2 import RC2
from pysat.formula import WCNF

sys.path.insert(0, str(Path(__file__).resolve().parent / "pilot"))
import forcing  # noqa: E402
from geom import classify, key, p_add, p_sub  # noqa: E402
from strip import build_case  # noqa: E402


class Patch:
    def __init__(self, pts, T):
        self.T = T
        self.K = {key(P): P for P in pts}

    def lat(self, P):  # flat coordinates, for ordering, the window and the cross-check only
        assert set(P) <= {0}
        return P.get(0, (0, 0))

    def find(self, X):
        hits = [k for k, Y in self.K.items() if classify(p_sub(X, Y), self.T)[0] == "same"]
        assert len(hits) <= 1
        return hits[0] if hits else None

    def slots(self, k):
        """Candidate neighbour positions of K[k] in unit order, on the inner side (s >= 0)."""
        P = self.K[k]
        out = []
        for a in range(6):
            X = p_add(P, {0: forcing.DIRS[a]})
            if self.lat(X)[1] >= 0:
                out.append(X)
        return out

    def adjacency(self):
        adj = {k: [] for k in self.K}
        for k1, P in self.K.items():
            for k2, Q in self.K.items():
                if k1 == k2:
                    continue
                v, info = classify(p_sub(Q, P), self.T)
                assert v in ("adj", "sep"), (v, P, Q)
                if v == "adj":
                    adj[k1].append((info[0], k2))
        return {k: [k2 for _, k2 in sorted(l)] for k, l in adj.items()}


def solve(order, adj, gain_s, m_card=None, need_forcible=None, weight_y=1, exact=False):
    """forcing.solve with adjacency given explicitly (same clause order)."""
    idx = {p: i + 1 for i, p in enumerate(order)}
    y = {p: len(order) + i for p, i in idx.items()}
    top = 2 * len(order)
    w = WCNF()
    for p in order:
        for q in adj[p]:
            w.append([-idx[p], -idx[q]])
            w.append([-idx[p], y[q]])
        g = gain_s[p]
        if g > 0:
            w.append([idx[p]], weight=g)
        elif g < 0:
            w.append([-idx[p]], weight=-g)
        w.append([-y[p]], weight=weight_y)
    w.append([idx[p] for p in order])
    if need_forcible is not None:
        cl = [idx[p] for p in order if need_forcible(p)]
        if not cl:
            return None, []
        w.append(cl)
    if m_card is not None:
        card = CardEnc.equals if exact else CardEnc.atmost
        enc = card([idx[p] for p in order], bound=m_card, top_id=top, encoding=EncType.seqcounter)
        for c in enc.clauses:
            w.append(c)
    with RC2(w) as rc2:
        model = rc2.compute()
    if model is None:
        return None, []
    S = [p for p in order if model[idx[p] - 1] > 0]
    N = {q for p in S for q in adj[p]}
    return sum(gain_s[p] for p in S) - weight_y * len(N), S


def run(m, L, general=0):
    case, pos, T = build_case(L, "z" * (L - 1), None, m)
    pt = Patch(list(pos.values()), T)
    inwin = lambda X: forcing.in_window(pt.lat(X), L)
    checks = 0
    step = 0
    while True:
        order = sorted(pt.K, key=lambda k: pt.lat(pt.K[k]))
        adj = pt.adjacency()
        # cross-check against the lattice
        latK = {pt.lat(P) for P in pt.K.values()}
        for k in order:
            lat_n = sorted(q for q in forcing.lattice_nbrs(pt.lat(pt.K[k])) if q in latK)
            assert sorted(pt.lat(pt.K[q]) for q in adj[k]) == lat_n
            checks += 1
        free_slots = {k: [X for X in pt.slots(k) if pt.find(X) is None] for k in order}
        free = {k: len(v) for k, v in free_slots.items()}
        val, S = solve(order, adj, {k: (3 * m - 1) - m * free[k] for k in order}, weight_y=m)
        if val is not None and val >= 0:
            return f"contradiction by deletion: |K|={len(pt.K)}, |S|={len(S)}, steps={step}", pt, S, checks
        gains = {k: 3 - free[k] for k in order}
        val, Tset = solve(order, adj, gains, m_card=m)
        if val is not None and val >= 1:
            return f"contradiction by expansion: |K|={len(pt.K)}, |T|={len(Tset)}, steps={step}", pt, Tset, checks
        forcible = lambda k: any(inwin(X) for X in free_slots[k])
        val, Tset = solve(order, adj, gains, m_card=m, need_forcible=forcible)
        if (val is None or val < 0) and general:
            for size in range(m + 1, general + 1):
                v2, T2 = solve(order, adj, {k: -free[k] for k in order}, m_card=size,
                               need_forcible=forcible, exact=True)
                if v2 is None:
                    continue
                if -v2 < forcing.required(m, size):
                    return f"contradiction (deletion, size {size}): |K|={len(pt.K)}, steps={step}", pt, T2, checks
                if -v2 == forcing.required(m, size):
                    val, Tset = 0, T2
                    break
        if val is None or val < 0:
            return f"stuck: |K|={len(pt.K)}, steps={step}, best forcing value {val}", pt, [], checks
        for k in Tset:
            for X in free_slots[k]:
                if inwin(X) and pt.find(X) is None:
                    pt.K[key(X)] = X
        step += 1


def main():
    m = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    Ls = [int(x) for x in sys.argv[2:]] or [6, 7, 8, 9]
    allok = True
    for L in Ls:
        t0 = time.time()
        msg, pt, S, checks = run(m, L)
        msg0, K0, S0 = forcing.run(m, L - (2 * m - 3))
        K = {pt.lat(P) for P in pt.K.values()}
        Sl = {pt.lat(pt.K[k]) for k in S}
        same = msg == msg0 and K == set(K0) and Sl == set(S0)
        allok &= same
        print(f"m={m} L={L}: oracle: {msg}")
        print(f"         forcing.py: {msg0}")
        print(f"         identical outcome, patch and set: {same}; adjacency cross-checks: {checks}; "
              f"{time.time() - t0:.1f}s")
    print("VALIDATION", "PASSED" if allok else "FAILED")


if __name__ == "__main__":
    main()
