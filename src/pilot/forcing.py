"""Automated lattice forcing for the flat case of the boundary-strip argument.

Model (triangular lattice, a + b*omega, row 0 = outer boundary):
  - start: the boundary strip p_0..p_L (L = 2m - 3), the second layer q_0..q_{L-1} and the third
    layer t_1..t_{L-3}, all in flat lattice position (no break);
  - the window is the strip's column range; positions outside it are unknown territory;
  - a vertex's free slots are its lattice directions (not below row 0) whose position is not
    known occupied. p_0 is treated like the others (its outside neighbour p_{-1} is a slot).

Rules, for c = m/(4m-1):
  (D) deletion: a nonempty independent S with m*UB(N(S)) <= (3m-1)|S| is a contradiction;
  (E) expansion: an independent T with |T| <= m needs |N(T)| >= 3|T|. UB(T) <= 3|T| - 1 is a
      contradiction; UB(T) = 3|T| forces every free slot of T to be occupied, which adds the
      slots inside the window to the known patch (two unit neighbours in a closed sector of
      width 60 degrees sit at its ends, so forced neighbours are at lattice positions).
UB(N(S)) counts known neighbours once and every free slot of S separately.

The loop applies (D), then (E) until a contradiction or no forcing is left.
This is the optimistic flat case only: breaks, non-lattice continuations and the existence of
the strip are not modelled.

With GENERAL > 0, independent sets of size m+1..GENERAL are also used for forcing: such a set
needs |N(S)| >= floor((3m-1)|S|/m) + 1, and equality forces its free slots.

Usage: python forcing.py M [EXTRA_COLUMNS] [GENERAL]
"""

from __future__ import annotations

import sys
import time

from pysat.card import CardEnc, EncType
from pysat.examples.rc2 import RC2
from pysat.formula import WCNF

DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def in_window(p, L):
    a, b = p
    return b >= 0 and 0 <= 2 * a + b <= 2 * L


def lattice_nbrs(p):
    return [(p[0] + da, p[1] + db) for da, db in DIRS if p[1] + db >= 0]


def solve(K, gain_s, m_card=None, need_forcible=None, weight_y=1, exact=False):
    """Maximise sum gain_s[v] x_v - weight_y * |known N(S)| over nonempty independent S."""
    pts = sorted(K)
    idx = {p: i + 1 for i, p in enumerate(pts)}
    y = {p: len(pts) + i for p, i in idx.items()}
    top = 2 * len(pts)
    w = WCNF()
    for p in pts:
        for q in lattice_nbrs(p):
            if q in K:
                w.append([-idx[p], -idx[q]])
                w.append([-idx[p], y[q]])
        g = gain_s[p]
        if g > 0:
            w.append([idx[p]], weight=g)
        elif g < 0:
            w.append([-idx[p]], weight=-g)
        w.append([-y[p]], weight=weight_y)
    w.append([idx[p] for p in pts])  # nonempty
    if need_forcible is not None:
        cl = [idx[p] for p in pts if need_forcible(p)]
        if not cl:
            return None, []
        w.append(cl)
    if m_card is not None:
        card = CardEnc.equals if exact else CardEnc.atmost
        enc = card([idx[p] for p in pts], bound=m_card, top_id=top, encoding=EncType.seqcounter)
        for c in enc.clauses:
            w.append(c)
    with RC2(w) as rc2:
        model = rc2.compute()
    if model is None:
        return None, []
    S = [p for p in pts if model[idx[p] - 1] > 0]
    N = {q for p in S for q in lattice_nbrs(p) if q in K}
    val = sum(gain_s[p] for p in S) - weight_y * len(N)
    return val, S


def required(m, s):
    """Least |N(S)| for an independent s-set that is not deletable: m|N| > (3m-1)s."""
    return (3 * m - 1) * s // m + 1


def run(m, extra=0, general=0):
    L = 2 * m - 3 + extra
    K = {(a, 0) for a in range(0, L + 1)}
    K |= {(a, 1) for a in range(0, L)}
    K |= {(a, 2) for a in range(1, L - 2)}
    t0 = time.time()
    step = 0
    while True:
        free = {p: sum(q not in K for q in lattice_nbrs(p)) for p in K}
        # (D) deletion with any size
        val, S = solve(K, {p: (3 * m - 1) - m * free[p] for p in K}, weight_y=m)
        if val is not None and val >= 0:
            return f"contradiction by deletion: |K|={len(K)}, |S|={len(S)}, steps={step}", K, S
        # (E) small sets: value 3|T| - UB
        gains = {p: 3 - free[p] for p in K}
        val, T = solve(K, gains, m_card=m)
        if val is not None and val >= 1:
            return f"contradiction by expansion: |K|={len(K)}, |T|={len(T)}, steps={step}", K, T
        forcible = lambda p: any(q not in K and in_window(q, L) for q in lattice_nbrs(p))
        val, T = solve(K, gains, m_card=m, need_forcible=forcible)
        if (val is None or val < 0) and general:
            # tight sets of size m+1..general, against the deletion requirement
            for size in range(m + 1, general + 1):
                v2, T2 = solve(K, {p: -free[p] for p in K}, m_card=size, need_forcible=forcible, exact=True)
                if v2 is None:
                    continue
                ub = -v2
                if ub < required(m, size):
                    return f"contradiction (deletion, size {size}): |K|={len(K)}, steps={step}", K, T2
                if ub == required(m, size):
                    val, T = 0, T2
                    break
        if val is None or val < 0:
            return f"stuck: |K|={len(K)}, steps={step}, best forcing value {val}", K, []
        new = {q for p in T for q in lattice_nbrs(p) if q not in K and in_window(q, L)}
        K |= new
        step += 1
        if time.time() - t0 > 240:
            return f"time cap: |K|={len(K)}, steps={step}", K, []


def show(K, S, L):
    rows = max(b for _, b in K) + 1
    for b in reversed(range(rows)):
        line = " " * b
        for a in range(-b, L + 1):
            if not in_window((a, b), L):
                continue
            line += ("S " if (a, b) in S else "o ") if (a, b) in K else ". "
        print("   " + line)


if __name__ == "__main__":
    m = int(sys.argv[1])
    extra = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    general = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    msg, K, S = run(m, extra, general)
    print(f"m={m} c={m}/{4 * m - 1} strip length {2 * m - 3 + extra}: {msg}")
    show(K, set(S), 2 * m - 3 + extra)
