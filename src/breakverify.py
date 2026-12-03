"""2f: interval verification of break-region configurations over whole theta4-intervals.
Layout (option s3~t2, r4~t4, one shared neighbour): s3 = q3 + w (exact, independent of theta4),
r4 = q4 + w^2 E (E = exp(-i theta4)), c = apex of (s3, r4) on side `side`, a0 = s3 + u(alpha), b0 = r4 + u(beta)
with alpha, beta fixed rationals (degrees). Designated edges (exact by construction): q3-s3, t2-s3, q4-r4,
t4-r4, s3-c, r4-c, s3-a0, r4-b0. Every other pair among {s3, r4, c, a0, b0} and the strip points is proved
> 1 over the whole theta4-interval with mpmath interval arithmetic. Then s3 has t2, c, a0 outside N_A and r4
has t4, c, b0 outside N_B (all new points are > 1 from every placed point and lie at x > 2.5, so they are
not p-1 or r1, which are within distance 1 of p0 resp. q1)."""
import cmath, json, math, sys
from mpmath import iv
from scipy.optimize import differential_evolution
iv.prec = 100
W = (iv.mpf(1) / 2, iv.sqrt(3) / 2)


def cm(a, b): return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
def ad(a, b): return (a[0] + b[0], a[1] + b[1])
def sb(a, b): return (a[0] - b[0], a[1] - b[1])
def d2(a, b):
    x = sb(a, b); return x[0] ** 2 + x[1] ** 2
def U(deg):
    r = iv.mpf(deg) * iv.pi / 180; return (iv.cos(r), iv.sin(r))


def points(th_lo, th_hi, side, alpha, beta, iv_mode=True):
    th = iv.mpf([th_lo, th_hi]) * iv.pi / 180
    E = (iv.cos(th), -iv.sin(th))
    one = (iv.mpf(1), iv.mpf(0))
    e = [one] * 4 + [E] * 3
    P = {}
    p = (iv.mpf(0), iv.mpf(0))
    for i in range(8):
        P[f"p{i}"] = p
        if i < 7:
            P[f"q{i}"] = ad(p, cm(W, e[i]))
            p = ad(p, e[i])
    for i in (1, 2, 4):
        P[f"t{i}"] = ad(P[f"p{i}"], cm(W, ad(e[i], e[i + 1])))
    s3 = ad(P["q3"], W)
    r4 = ad(P["q4"], cm(cm(W, W), E))
    # apex of s3, r4: m +- h * i(b-a)/d
    v = sb(r4, s3); dd = v[0] ** 2 + v[1] ** 2
    if not (dd.b < 4):
        return None
    h = iv.sqrt(1 / dd - iv.mpf(1) / 4)       # h/d with |b-a| = d: apex = m +- (h_true/d) * i v
    m = ((s3[0] + r4[0]) / 2, (s3[1] + r4[1]) / 2)
    iv_ = (-v[1], v[0])
    sgn = 1 if side > 0 else -1
    c = (m[0] + sgn * h * iv_[0], m[1] + sgn * h * iv_[1])
    a0 = ad(s3, U(alpha)); b0 = ad(r4, U(beta))
    return P, {"s3": s3, "r4": r4, "c": c, "a0": a0, "b0": b0}


ADJ = {("q3", "s3"), ("t2", "s3"), ("q4", "r4"), ("t4", "r4"), ("s3", "c"), ("r4", "c"), ("s3", "a0"), ("r4", "b0")}


def check(th_lo, th_hi, side, alpha, beta):
    r = points(th_lo, th_hi, side, alpha, beta)
    if r is None:
        return False, "apex undefined"
    P, N = r
    names = list(N)
    allp = dict(P); allp.update(N)
    worst = None
    for i, n1 in enumerate(names):
        for n2 in list(P) + names[i + 1:]:
            if (n1, n2) in ADJ or (n2, n1) in ADJ:
                continue
            lo = d2(allp[n1], allp[n2]).a
            if worst is None or lo < worst[0]:
                worst = (lo, n1, n2)
            if not lo > 1:
                return False, f"{n1}-{n2} lower d^2 {float(lo):.5f}"
    for n in ("c", "a0", "b0"):
        if not N[n][0].a > 2.5:
            return False, f"{n} x not > 2.5"
    return True, f"min d^2 lower bound {float(worst[0]):.5f} ({worst[1]}-{worst[2]})"


def fslack(x, th, side):
    """float slack for (alpha, beta) at a point theta (to choose parameters)."""
    a, b = x
    r = points(th, th, side, round(a, 2), round(b, 2))
    if r is None:
        return -5
    P, N = r
    allp = dict(P); allp.update(N)
    names = list(N); m = 10
    for i, n1 in enumerate(names):
        for n2 in list(P) + names[i + 1:]:
            if (n1, n2) in ADJ or (n2, n1) in ADJ:
                continue
            m = min(m, float(d2(allp[n1], allp[n2]).mid) - 1)
    return m


def choose(th):
    best = None
    for side in (1, -1):
        res = differential_evolution(lambda x: -fslack(x, th, side), [(-180, 180)] * 2, seed=1, maxiter=60,
                                     popsize=12, tol=1e-9, polish=False)
        if best is None or -res.fun > best[0]:
            best = (-res.fun, side, round(res.x[0], 2), round(res.x[1], 2))
    return best


if __name__ == "__main__":
    lo, hi, step = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    out = []
    t = lo
    while t < hi - 1e-9:
        a, b = t, min(t + step, hi)
        s, side, al, be = choose((a + b) / 2)
        ok, msg = check(a, b, side, al, be)
        if not ok and b - a > 0.05:   # split once into quarters
            sub = []
            q = (b - a) / 4
            for k in range(4):
                s2, sd2, al2, be2 = choose(a + (k + 0.5) * q)
                ok2, msg2 = check(a + k * q, a + (k + 1) * q, sd2, al2, be2)
                sub.append((a + k * q, a + (k + 1) * q, ok2, sd2, al2, be2, msg2))
            for r_ in sub:
                print(f"  [{r_[0]:.3f},{r_[1]:.3f}] {'VERIFIED' if r_[2] else 'not verified'} side={r_[3]} alpha={r_[4]} beta={r_[5]} {r_[6]}", flush=True)
                out.append({"lo": r_[0], "hi": r_[1], "ok": r_[2], "side": r_[3], "alpha": r_[4], "beta": r_[5], "msg": r_[6]})
        else:
            print(f"[{a:.3f},{b:.3f}] {'VERIFIED' if ok else 'not verified'} side={side} alpha={al} beta={be} float slack {s:+.4f} {msg}", flush=True)
            out.append({"lo": a, "hi": b, "ok": ok, "side": side, "alpha": al, "beta": be, "msg": msg})
        t = b
    with open("../results/2f_breakverify.jsonl", "a") as f:
        for r_ in out:
            f.write(json.dumps(r_) + "\n")
