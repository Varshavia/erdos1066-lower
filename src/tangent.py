"""Rigorous sign proofs for tangent pairs (sub-step 1c).

A difference D = sum_c (r_c + s_c w) E_c of two strip points, with E_c = exp(-i pi/3 Psi_c), is
tangent when |D| = 1 at the corner where every turn between its classes is 0. There the float
branch-and-bound of geom.bnb can never decide, since the infimum of |D|^2 is exactly 1.

Variables: x_j (j = cmin+1..cmax) = the turn starting class j, in units of pi/3; every such turn is
'p' (strictly positive). Psi_c - Psi_c' is a partial sum of the x_j.

  F(x) = |D(x)|^2 - 1
       = sum_c |z_c|^2 - 1 + 2 sum_{c<c'} [Re(w) cos(d) - Im(w) sin(d)],   w = z_c conj(z_c'),
         d = (pi/3) (x_{c+1} + ... + x_{c'}),
built exactly in sympy (coefficients in Q(sqrt 3)); F(0) = 0 is checked symbolically.

Proof of F > 0 (or < 0) on the admissible set A = {x > 0, sum of all turns < 1, case constraints}:
  - near the corner, N = [0, eps]^k: F(x) = sum_j x_j g_j(x) with g_j(x) = int_0^1 dF/dx_j(t x) dt
    (exact, because F(0) = 0). Since N is convex and contains 0, g_j(x) >= min over N of dF/dx_j.
    If every dF/dx_j has a positive interval lower bound on N (boxes covering N), then F > 0 on
    N minus {0}, which contains A cap N.
  - on the rest, boxes covering [0,1]^k minus N: a box is discarded if it meets no admissible
    point (exact rational check: sum of lower ends >= 1, or a linear constraint unreachable),
    otherwise F is bounded below by interval arithmetic (mpmath.iv, outward rounding).
The sign '<' is handled symmetrically (verdict 'overlap').
Interval evaluation walks the sympy tree itself, so rationals, sqrt(3) and pi enter as intervals.
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache

import sympy as sp
from mpmath import iv

iv.prec = 80
SQ3 = sp.sqrt(3)
STATS = {"calls": 0, "proved": 0}


def build_F(D):
    """D: tuple of (class, (r, s)). Returns (F, symbols dict class -> x)."""
    cls = sorted(c for c, _ in D)
    cmin, cmax = cls[0], cls[-1]
    xs = {j: sp.Symbol(f"x{j}", nonnegative=True) for j in range(cmin + 1, cmax + 1)}
    z = {c: (sp.Integer(r) + sp.Rational(s, 2), sp.Rational(s, 2) * SQ3) for c, (r, s) in D}
    F = sum(a * a + b * b for a, b in z.values()) - 1
    for i, c in enumerate(cls):
        for c2 in cls[i + 1:]:
            a, b = z[c]
            a2, b2 = z[c2]
            wr, wi = a * a2 + b * b2, b * a2 - a * b2
            d = sp.pi / 3 * sum(xs[j] for j in range(c + 1, c2 + 1))
            F += 2 * (wr * sp.cos(d) - wi * sp.sin(d))
    return sp.expand(F), xs


def ival(expr, env):
    """Interval value of a sympy expression; env maps symbols to iv intervals."""
    if expr.is_Symbol:
        return env[expr]
    if expr.is_Integer:
        return iv.mpf(int(expr))
    if expr.is_Rational:
        return iv.mpf(int(expr.p)) / int(expr.q)
    if expr is sp.pi:
        return iv.pi
    if expr.is_Add:
        out = iv.mpf(0)
        for a in expr.args:
            out = out + ival(a, env)
        return out
    if expr.is_Mul:
        out = iv.mpf(1)
        for a in expr.args:
            out = out * ival(a, env)
        return out
    if expr.is_Pow:
        b, e = expr.args
        if e == sp.Rational(1, 2):
            return iv.sqrt(ival(b, env))
        if e.is_Integer and int(e) > 0:
            v = ival(b, env)
            out = iv.mpf(1)
            for _ in range(int(e)):
                out = out * v
            return out
    if isinstance(expr, sp.cos):
        return iv.cos(ival(expr.args[0], env))
    if isinstance(expr, sp.sin):
        return iv.sin(ival(expr.args[0], env))
    raise ValueError(f"cannot evaluate {expr!r}")


def box_infeasible(box, keys, ccons, nall):
    """Exact: does the closed box (class -> (lo, hi) Fractions) miss every admissible point?
    Class variables outside the box range over [0, 1]; admissible: x >= 0, sum <= 1, ccons."""
    lo = {c: box[c][0] if c in box else Fraction(0) for c in range(1, nall)}
    hi = {c: box[c][1] if c in box else Fraction(1) for c in range(1, nall)}
    if sum(lo.values()) > 1:
        return True
    for a, rhs in ccons:
        a = [Fraction(v).limit_denominator(1000) for v in a]
        budget = 1 - sum(lo.values())
        best = sum(a[c - 1] * lo[c] for c in range(1, nall))
        for c in sorted(range(1, nall), key=lambda c: -a[c - 1]):
            if a[c - 1] <= 0 or budget <= 0:
                break
            t = min(hi[c] - lo[c], budget)
            best += a[c - 1] * t
            budget -= t
        if best < Fraction(rhs).limit_denominator(1000):
            return True
    return False


def to_env(box, xs):
    return {xs[j]: iv.mpf([float(box[j][0]), float(box[j][1])]) for j in xs}


def lower_upper(expr, box, xs):
    v = ival(expr, to_env(box, xs))
    return v.a, v.b  # mpf end points (outward rounded); compared with 0 exactly


def split(box):
    j = max(box, key=lambda j: box[j][1] - box[j][0])
    lo, hi = box[j]
    mid = (lo + hi) / 2
    return {**box, j: (lo, mid)}, {**box, j: (mid, hi)}


def penny_exprs(penny, xs):
    """|P|^2 for penny constraints whose variables are among xs (others ignored: sound)."""
    out = []
    for P in penny:
        FP, xp = build_F(P)
        if xp and set(xp) <= set(xs):
            out.append(FP + 1)
    return out


def penny_infeasible(box, pens, xs):
    """Rigorous: some placed pair is surely closer than 1 on the whole box."""
    return any(lower_upper(e, box, xs)[1] < 1 for e in pens)


@lru_cache(maxsize=None)
def bounded_below(D, sig, ccons, penny=(), c=Fraction(1, 2), max_boxes=20000):
    """Prove |D|^2 >= c on the admissible set (interval arithmetic). Returns the proved bound or None."""
    nall = len(sig)
    F, xs = build_F(D)
    N2 = F + 1
    if not xs:
        v = sp.nsimplify(N2)
        return float(v) if v >= c else None
    pens = penny_exprs(penny, xs)
    assert c.denominator & (c.denominator - 1) == 0  # dyadic, so float(c) is exact
    cf = float(c)
    stack = [{j: (Fraction(0), Fraction(1)) for j in xs}]
    nb, low = 0, None
    while stack:
        box = stack.pop()
        if box_infeasible(box, xs, ccons, nall) or (pens and penny_infeasible(box, pens, xs)):
            continue
        nb += 1
        if nb > max_boxes:
            return None
        lo, hi = lower_upper(N2, box, xs)
        if lo >= cf:
            low = float(lo) if low is None else min(low, float(lo))
            continue
        if hi < cf or max(box[j][1] - box[j][0] for j in box) < Fraction(1, 4096):
            return None
        stack.extend(split(box))
    return low if low is not None else float(c)


@lru_cache(maxsize=None)
def prove(D, sig, ccons, penny=(), eps=Fraction(1, 16), max_boxes=20000):
    """Return ('sep' | 'overlap', proof) if the sign of F is proved on the admissible set, else None."""
    STATS["calls"] += 1
    nall = len(sig)
    F, xs = build_F(D)
    if not xs or any(sig[j] != "p" for j in xs):
        return None
    if sp.simplify(F.subs({x: 0 for x in xs.values()})) != 0:
        return None  # not tangent at the corner
    grads = {j: sp.diff(F, x) for j, x in xs.items()}
    pens = penny_exprs(penny, xs)
    # sign at the corner from the gradient
    g0 = {j: float(sp.N(g.subs({x: 0 for x in xs.values()}))) for j, g in grads.items()}
    sign = 1 if all(v > 0 for v in g0.values()) else -1 if all(v < 0 for v in g0.values()) else 0
    if sign == 0:
        return None
    nboxes = 0
    # (1) gradient bound on N
    gmin = {j: None for j in xs}
    stack = [{j: (Fraction(0), eps) for j in xs}]
    while stack:
        box = stack.pop()
        nboxes += 1
        if nboxes > max_boxes:
            return None
        ok = True
        for j, g in grads.items():
            lo, hi = lower_upper(g, box, xs)
            b = lo if sign > 0 else -hi
            if b <= 0:
                ok = False
                break
            gmin[j] = float(b) if gmin[j] is None else min(gmin[j], float(b))
        if not ok:
            if max(box[j][1] - box[j][0] for j in box) < Fraction(1, 4096):
                return None
            stack.extend(split(box))
    # (2) F on the rest of the admissible set
    fmin = None
    stack = [{j: (Fraction(0), Fraction(1)) for j in xs}]
    while stack:
        box = stack.pop()
        if all(box[j][1] <= eps for j in box):
            continue  # inside N, covered by (1)
        if box_infeasible(box, xs, ccons, nall):
            continue
        if pens and penny_infeasible(box, pens, xs):
            continue  # two placed vertices would be closer than 1
        nboxes += 1
        if nboxes > max_boxes:
            return None
        lo, hi = lower_upper(F, box, xs)
        b = lo if sign > 0 else -hi
        if b > 0:
            fmin = float(b) if fmin is None else min(fmin, float(b))
            continue
        if (sign > 0 and hi < 0) or (sign < 0 and lo > 0):
            return None  # F has the wrong sign somewhere admissible
        if max(box[j][1] - box[j][0] for j in box) < Fraction(1, 4096):
            return None
        stack.extend(split(box))
    STATS["proved"] += 1
    return ("sep" if sign > 0 else "overlap"), {
        "F": str(F), "vars": [str(x) for x in xs.values()], "eps": str(eps),
        "grad_lower_on_N": {str(xs[j]): round(v, 6) for j, v in gmin.items()},
        "F_lower_off_N": None if fmin is None else round(fmin, 6), "boxes": nboxes}
