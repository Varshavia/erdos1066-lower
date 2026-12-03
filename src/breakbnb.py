"""2f: certified B&B. For h3 zzzpzz (turns 0 except theta4), s3 = q3 + u(phi) and r4 = q4 + u(psi) cannot
both exist when theta4 in [TH_LO, TH_HI] (TH_HI < theta* = 2 asin(1/(2 sqrt 3)) ~ 33.557 deg).
Facts used: s3 ~ q3, s3 != p3, p4, q2, q4, t2 and |s3 - x| > 1 for the closed-list vertices p3, p4, q2, q4
(their neighbour lists are fixed by the case and do not contain s3), |s3 - t2| >= 1 (penny);
symmetrically r4 ~ q4, |r4 - x| > 1 for p4, p5, q5, q3, |r4 - t4| >= 1; break: s3 != r4, so |s3 - r4| >= 1.
A box (theta, phi, psi) is discarded when interval arithmetic proves one of these fails on the whole box.
"""
import sys, time
from mpmath import iv
iv.prec = 60
S3 = iv.sqrt(3)


def pts(th):
    E = (iv.cos(th), -iv.sin(th))
    w = (iv.mpf(1) / 2, S3 / 2)
    cm = lambda a, b: (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])
    P = {"p3": (iv.mpf(3), iv.mpf(0)), "p4": (iv.mpf(4), iv.mpf(0)), "q2": (iv.mpf(2.5), S3 / 2),
         "q3": (iv.mpf(3.5), S3 / 2), "t2": (iv.mpf(3), S3)}
    wE = cm(w, E)
    P["p5"] = (4 + E[0], E[1])
    P["q4"] = (4 + wE[0], wE[1])
    P["q5"] = (P["p5"][0] + wE[0], P["p5"][1] + wE[1])
    P["t4"] = (4 + 2 * wE[0], 2 * wE[1])
    return P


def d2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def dead(box):
    (t0, t1), (f0, f1), (g0, g1) = box
    th = iv.mpf([t0, t1]) * iv.pi / 180
    f = iv.mpf([f0, f1]) * iv.pi / 180
    g = iv.mpf([g0, g1]) * iv.pi / 180
    P = pts(th)
    s3 = (P["q3"][0] + iv.cos(f), P["q3"][1] + iv.sin(f))
    r4 = (P["q4"][0] + iv.cos(g), P["q4"][1] + iv.sin(g))
    for n in ("p3", "p4", "q2", "q4"):
        if d2(s3, P[n]).b <= 1:
            return n + "-s3"
    if d2(s3, P["t2"]).b < 1:
        return "t2-s3"
    for n in ("p4", "p5", "q5", "q3"):
        if d2(r4, P[n]).b <= 1:
            return n + "-r4"
    if d2(r4, P["t4"]).b < 1:
        return "t4-r4"
    if d2(s3, r4).b < 1:
        return "s3-r4"
    return None


def bnb(lo, hi, minw=1e-4, maxboxes=2_000_000):
    stack = [((lo, hi), (-180.0, 180.0), (-180.0, 180.0))]
    n = 0
    reasons = {}
    t = time.time()
    while stack:
        box = stack.pop()
        n += 1
        r = dead(box)
        if r:
            reasons[r] = reasons.get(r, 0) + 1
            continue
        widths = [(box[0][1] - box[0][0]) * 10, box[1][1] - box[1][0], box[2][1] - box[2][0]]
        k = max(range(3), key=lambda i: widths[i])
        a, b = box[k]
        if b - a < minw:
            return False, n, box, reasons
        m = (a + b) / 2
        for half in ((a, m), (m, b)):
            nb = list(box); nb[k] = half; stack.append(tuple(nb))
        if n > maxboxes:
            return False, n, box, reasons
    return True, n, None, reasons


if __name__ == "__main__":
    lo, hi = float(sys.argv[1]), float(sys.argv[2])
    t = time.time()
    ok, n, box, reasons = bnb(lo, hi)
    print(f"theta4 in [{lo}, {hi}]: {'CERTIFIED INFEASIBLE' if ok else 'not certified'}; boxes {n}; "
          f"{time.time() - t:.0f}s; discard reasons {reasons}" + ("" if ok else f"; stuck box {box}"), flush=True)
