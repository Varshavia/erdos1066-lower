"""2g measurement (b): smallest UB(N(S))/|S| over independent S (distance <= R-2 from the strip, conservative
counting with free slots as in obstruction.py) in the 2c lattice fills with the break respected (valid samples
only). Dinkelbach with exact rationals; each step an exact HiGHS ILP. Per case and R: max over samples
(the adversary picks theta) of the min ratio."""
import json, sys
from fractions import Fraction
import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp
from obstruction import build_fill, free_slots
from case_check import ROOT


def min_ratio(kept, adj, dist, R, L):
    inner = sorted(v for v, d in dist.items() if d <= R - 2)
    U = sorted({u for v in inner for u in adj[v]})
    x = {v: i for i, v in enumerate(inner)}
    y = {u: len(inner) + i for i, u in enumerate(U)}
    free = {v: free_slots(v, kept, adj, L) for v in inner}
    rows, cols, vals, lo, hi, r = [], [], [], [], [], 0
    for v in inner:
        for u in adj[v]:
            if u in x and v < u:
                rows += [r, r]; cols += [x[v], x[u]]; vals += [1, 1]; lo.append(-np.inf); hi.append(1); r += 1
            rows += [r, r]; cols += [x[v], y[u]]; vals += [1, -1]; lo.append(-np.inf); hi.append(0); r += 1
    rows += [r] * len(inner); cols += list(range(len(inner))); vals += [1] * len(inner); lo.append(1); hi.append(np.inf); r += 1
    A = sparse.csr_matrix((vals, (rows, cols)), shape=(r, len(inner) + len(U)))
    rho, best = Fraction(7), None
    for _ in range(60):
        P, Q = rho.numerator, rho.denominator
        cost = np.zeros(len(inner) + len(U))
        for v in inner:
            cost[x[v]] = -(P - Q * free[v])
        cost[len(inner):] = Q
        res = milp(cost, constraints=LinearConstraint(A, lo, hi), integrality=np.ones(len(cost)),
                   bounds=Bounds(0, 1), options={"time_limit": 300, "mip_rel_gap": 0})
        S = [v for v in inner if res.x[x[v]] > 0.5]
        N = {u for v in S for u in adj[v]}
        ub = len(N) + sum(free[v] for v in S)
        val = P * len(S) - Q * ub
        if val <= 0:
            break
        rho, best = Fraction(ub, len(S)), (S, ub)
    return rho, best


if __name__ == "__main__":
    Rs = [int(a) for a in sys.argv[1:]] or [6, 8, 10]
    runs = [json.loads(l) for l in open(ROOT / "results" / "2c_obstruction.jsonl")]
    out = []
    for rec in runs:
        cid = rec["id"]
        t = cid.split("-")[1]
        case = [json.loads(l) for l in (ROOT / "cases" / "m5" / f"{t}.jsonl").read_text().splitlines()
                if json.loads(l)["id"] == cid][0]
        ths = []
        for x in rec["runs"]:
            if x["label"] == "break respected" and not x["facts"] and x["theta_deg"] not in ths:
                ths.append(x["theta_deg"])
        row = {"id": cid, "samples": len(ths)}
        for R in Rs:
            rs = []
            for th in ths:
                kept, adj, dist = build_fill(case, th, R)
                rho, best = min_ratio(kept, adj, dist, R, case["L"])
                rs.append((rho, len(best[0]) if best else 1))
            worst = max(rs, key=lambda z: z[0])
            row[f"R{R}"] = {"max_over_samples": str(worst[0]), "float": round(float(worst[0]), 4), "|S|": worst[1],
                            "all": [str(z[0]) for z in rs]}
        print(cid, {k: (v["max_over_samples"], v["float"]) for k, v in row.items() if k[0] == "R"}, flush=True)
        out.append(row)
    with open(ROOT / "results" / "2g_ratio_fill.jsonl", "w") as f:
        for r_ in out:
            f.write(json.dumps(r_) + "\n")
