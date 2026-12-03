"""Geometry of the boundary strip: exact Eisenstein arithmetic and a distance oracle.

Turns. The strip p_0..p_L has edge directions e_0..e_{L-1}; e_j = e_{j-1} * exp(-i*theta_j),
theta_j >= 0, and the total turn is < pi/3. Angles are measured in units of pi/3 (60 degrees).
A case fixes, for each turn, a state: 'z' (= 0), 'p' (> 0) or 'u' (>= 0, undecided).

Classes. Consecutive edges joined by a 'z' turn are parallel, so they form one class c with a
common direction E_c = exp(-i*pi/3*Psi_c), Psi_c = sum of the turns up to class c (strictly
increasing in c when the separating turn is 'p').

Points. A point is a dict {class: (r, s)} meaning sum_c (r + s*omega) * E_c, omega = e^{i pi/3}.
Points whose position is not determined are represented by None.

Oracle. dist_class(A, B) returns
  'same'    identical for every admissible choice of turns,
  'adj'     at distance exactly 1 (a single unit vector of one class),
  'sep'     at distance > 1 for every admissible choice,
  'overlap' at distance < 1 for every admissible choice (impossible in a penny graph),
  'unk'     not decided.
Exact rules decide differences made of at most two unit vectors. Longer differences use interval
branch-and-bound in floating point with margin EPS (flagged in the certificates as 'float').
"""

from __future__ import annotations

import math
from functools import lru_cache

EPS = 1e-9
UNITS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]  # omega^a, a = 0..5


def e_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def e_neg(x):
    return (-x[0], -x[1])


def e_mul_omega(x, k=1):
    r, s = x
    for _ in range(k % 6):
        r, s = -s, r + s  # (r + s w) w = r w + s (w - 1)
    return (r, s)


def e_norm(x):
    r, s = x
    return r * r + r * s + s * s


def hexdist(x):
    r, s = x
    return (abs(r) + abs(s) + abs(r + s)) // 2


def unit_decomp(x):
    """Minimal list of unit exponents a with sum omega^a = x."""
    out = []
    while x != (0, 0):
        for a, u in enumerate(UNITS):
            y = (x[0] - u[0], x[1] - u[1])
            if hexdist(y) == hexdist(x) - 1:
                out.append(a)
                x = y
                break
    return out


def unit_index(x):
    return UNITS.index(x)


# ---------------------------------------------------------------- points

def p_add(A, B):
    out = dict(A)
    for c, z in B.items():
        out[c] = e_add(out.get(c, (0, 0)), z)
        if out[c] == (0, 0):
            del out[c]
    return out


def p_sub(A, B):
    return p_add(A, {c: e_neg(z) for c, z in B.items()})


def p_unit(a, c):
    return {c: UNITS[a % 6]}


def key(P):
    return tuple(sorted(P.items()))


class Turns:
    """Turn states of one case and the derived classes."""

    def __init__(self, states, cons=()):
        # states[j] for j = 1..L-1 ('z', 'p', 'u'); states[0] unused
        # cons: linear constraints sum_j coef[j-1] * theta_j >= rhs (theta in units of pi/3)
        self.states = states
        self.cls = [0]
        for j in range(1, len(states)):
            self.cls.append(self.cls[-1] + (0 if states[j] == "z" else 1))
        self.nclasses = self.cls[-1] + 1
        # state of the turn that starts class c (c >= 1)
        self.cstate = {}
        for j in range(1, len(states)):
            if states[j] != "z":
                self.cstate[self.cls[j]] = states[j]
        # the same constraints over the class variables (turn starting class c, c = 1..n-1)
        cc = []
        for coef, rhs in cons:
            a = [0.0] * self.nclasses
            for j in range(1, len(states)):
                if states[j] != "z":
                    a[self.cls[j]] += coef[j - 1]
            cc.append((tuple(a[1:]), float(rhs)))
        self.ccons = tuple(cc)
        # penny constraints: differences D (keys) of placed vertex pairs that must have |D| >= 1
        self.penny = ()

    def edge(self, j):
        """Class of edge e_j."""
        return self.cls[j]

    def strict_between(self, c1, c2):
        """Is Psi_c2 - Psi_c1 > 0 surely (c1 < c2)?"""
        return any(self.cstate[c] == "p" for c in range(c1 + 1, c2 + 1))

    def signature(self):
        return tuple(self.cstate.get(c, "-") for c in range(self.nclasses))


# ---------------------------------------------------------------- oracle

def classify(D, T: Turns):
    """Classify the difference vector D (a point) under the turn states T."""
    D = {c: z for c, z in D.items() if z != (0, 0)}
    if not D:
        return "same", None
    if len(D) == 1:
        (c, z), = D.items()
        n = e_norm(z)
        if n == 1:
            return "adj", (unit_index(z), c)
        return ("sep" if n > 1 else "same"), None
    units = [(a, c) for c, z in D.items() for a in unit_decomp(z)]
    if len(units) == 2:
        (a1, c1), (a2, c2) = sorted(units, key=lambda u: u[1])
        base = (60 * (a2 - a1)) % 360
        if base > 180:
            base -= 360
        strict = T.strict_between(c1, c2)
        # angle between the two vectors is base - 60*delta, delta in (0 or [0), 1)
        if base in (-60, 0, 60):
            return "sep", None
        if base == 120:
            return ("sep", None) if strict else ("unk", None)
        if base == -120:
            return ("overlap", None) if strict else ("unk", None)
        return "overlap", None  # base == 180: angle in (120, 180]
    Dk = tuple(sorted(D.items()))
    pen = tuple(penny_used(Dk, T.penny))
    res = bnb(Dk, T.signature(), T.ccons, pen)
    if res[0] == "unk" and TANGENT is not None:
        t = TANGENT(Dk, T.signature(), T.ccons, pen)
        if t is not None:
            return t[0], "tangent"
    return res


TANGENT = None  # optional rigorous prover for tangent pairs, see tangent.py


def infeasible(box, ccons):
    """Can no admissible turn vector (sum < 1, constraints ccons) have its class variables in box?

    Variables outside box range over [0, 1]. For each constraint a.x >= rhs, the maximum of a.x
    subject to the box and sum(x) <= 1 is attained greedily (fractional knapsack)."""
    for a, rhs in ccons:
        n = len(a)
        lo = [box.get(c + 1, (0.0, 1.0))[0] for c in range(n)]
        hi = [box.get(c + 1, (0.0, 1.0))[1] for c in range(n)]
        budget = 1.0 - sum(lo)
        if budget < 0:
            return True
        best = sum(a[c] * lo[c] for c in range(n))
        for c in sorted(range(n), key=lambda c: -a[c]):
            if a[c] <= 0 or budget <= 0:
                break
            t = min(hi[c] - lo[c], budget)
            best += a[c] * t
            budget -= t
        if best < rhs - EPS:
            return True
    return False


def penny_used(D, penny):
    """Penny constraints whose turn variables all lie among those of D (others are ignored: sound)."""
    cmin, cmax = min(c for c, _ in D), max(c for c, _ in D)
    out = []
    for P in penny:
        pmin, pmax = min(c for c, _ in P), max(c for c, _ in P)
        if pmin < pmax and cmin <= pmin and pmax <= cmax:
            out.append(P)
    return out


@lru_cache(maxsize=None)
def bnb(D, sig, ccons=(), penny=(), budget=4000):
    """Interval branch-and-bound on |D|^2 over the turns between the classes of D.

    Boxes in which no admissible turn vector satisfies the case's constraints ccons are pruned,
    and so are boxes in which a penny constraint (|P| >= 1 for a pair of placed vertices) surely fails."""
    pen = [dict(P) for P in penny_used(D, penny)]
    D = dict(D)
    cmin, cmax = min(D), max(D)
    var = list(range(cmin + 1, cmax + 1))  # turn variables, in units of pi/3
    zc = {c: complex(r + s / 2, s * math.sqrt(3) / 2) for c, (r, s) in D.items()}
    pz = [({c: complex(r + s / 2, s * math.sqrt(3) / 2) for c, (r, s) in P.items()}, min(P)) for P in pen]

    def arc_box(z, lo, hi):
        # {z * exp(-i*pi/3*psi) : psi in [lo, hi]} -> bounding box (xmin, xmax, ymin, ymax)
        rad, ph = abs(z), math.atan2(z.imag, z.real)
        a1, a2 = ph - math.pi / 3 * hi, ph - math.pi / 3 * lo
        xs = [rad * math.cos(a1), rad * math.cos(a2)]
        ys = [rad * math.sin(a1), rad * math.sin(a2)]
        k0 = math.ceil(a1 / (math.pi / 2))
        k = k0
        while k * math.pi / 2 <= a2:
            t = k * math.pi / 2
            xs.append(rad * math.cos(t))
            ys.append(rad * math.sin(t))
            k += 1
        return min(xs), max(xs), min(ys), max(ys)

    def bounds(box, zc=zc, base=cmin):
        x0 = x1 = y0 = y1 = 0.0
        for c, z in zc.items():
            lo = sum(box[v][0] for v in range(base + 1, c + 1))
            hi = sum(box[v][1] for v in range(base + 1, c + 1))
            a, b, cc, d = arc_box(z, lo, hi)
            x0, x1, y0, y1 = x0 + a, x1 + b, y0 + cc, y1 + d
        mx = 0.0 if x0 <= 0 <= x1 else min(abs(x0), abs(x1))
        my = 0.0 if y0 <= 0 <= y1 else min(abs(y0), abs(y1))
        Mx, My = max(abs(x0), abs(x1)), max(abs(y0), abs(y1))
        return mx * mx + my * my, Mx * Mx + My * My

    stack = [{v: (0.0, 1.0) for v in var}]
    n = 0
    all_sep, all_overlap = True, True
    while stack:
        box = stack.pop()
        if sum(b[0] for b in box.values()) >= 1:
            continue  # total turn >= pi/3: outside the domain
        if ccons and infeasible(box, ccons):
            continue  # violates a linear constraint of the case, e.g. (3.6)
        if any(bounds(box, z, b)[1] < 1 - EPS for z, b in pz):
            continue  # two placed vertices would be closer than 1
        lo2, hi2 = bounds(box)
        if lo2 > 1 + EPS:
            all_overlap = False
            continue
        if hi2 < 1 - EPS:
            all_sep = False
            continue
        n += 1
        if n > budget:
            return "unk", None
        v = max(var, key=lambda v: box[v][1] - box[v][0])
        a, b = box[v]
        if b - a < 1e-4:
            return "unk", None
        mid = (a + b) / 2
        stack.append({**box, v: (a, mid)})
        stack.append({**box, v: (mid, b)})
    if all_sep:
        return "sep", "float"
    if all_overlap:
        return "overlap", "float"
    return "unk", None
