"""2g (Step 0): for one open m = 5 case
  1. check that the case has exactly the local facts used by the break lemma, run the certified B&B
     (breakbnb.bnb, local frame: p_h, p_{h+1}, p_{h+2} -> p3, p4, p5 etc.) on [30 deg, 33.5573 deg], and add
     the turn constraint theta_{h+1} >= 0.55928 (units of pi/3; 0.55928 * 60 = 33.5568 deg < 33.5573);
  2. forcing (general 10) and then branching (depth D) at the threshold given by case_check.RATIO;
  3. min ratio UB(N(S))/|S| over independent S in the root forced configuration (Dinkelbach, exact
     rationals, MaxSAT).
Usage: python step0.py CASE_ID [--ratio P Q] [--branch D] [--budget B] [--out STEM]
"""
from __future__ import annotations

import json
import sys
import time
from fractions import Fraction

import case_check
import geom
import tangent
from case_check import ROOT, force_case
import breakbnb

THETA_STAR_UNITS = 0.55928


def load(cid):
    t = cid.split("-")[1]
    for ln in (ROOT / "cases" / "m5" / f"{t}.jsonl").read_text().splitlines():
        c = json.loads(ln)
        if c["id"] == cid:
            return c
    raise KeyError(cid)


def local_facts_ok(case):
    """The break lemma uses: theta_h = theta_{h+2} = 0 < theta_{h+1}; p_h, p_{h+1}, p_{h+2} have closed
    lists (deg 4) not containing s_h, r_{h+1}; q_{h-1}, q_h, q_{h+1}, q_{h+2} have nbrs_within lists, s_h is
    only in q_h's, r_{h+1} only in q_{h+1}'s; t_{h-1}, t_{h+1} are vertices; s_h != r_{h+1}."""
    h, st = case["h"], case["turns"]
    errs = []
    if not (st[h - 1] == "z" and st[h] == "p" and st[h + 1] == "z"):
        errs.append(f"turn pattern around break: {st[h - 1:h + 2]}")
    F = {f["v"]: f for f in case["facts"] if "v" in f}
    s, r = f"s{h}", f"r{h + 1}"
    for i in (h, h + 1, h + 2):
        f = F.get(f"p{i}")
        if not f or f.get("deg") != 4 or s in f["nbrs"] or r in f["nbrs"]:
            errs.append(f"p{i} list")
    for i in (h - 1, h, h + 1, h + 2):
        f = F.get(f"q{i}")
        if not f or "nbrs_within" not in f:
            errs.append(f"q{i} list missing")
            continue
        if (s in f["nbrs_within"]) != (i == h) or (r in f["nbrs_within"]) != (i == h + 1):
            errs.append(f"q{i} list contents")
    for t in (f"t{h - 1}", f"t{h + 1}"):
        if t not in case["vertices"]:
            errs.append(f"{t} missing")
    if not any("s%d != r%d" % (h, h + 1) in f.get("note", "") for f in case["facts"]):
        errs.append("break fact missing")
    return errs


def min_ratio(M):
    """Dinkelbach: smallest UB(N(S))/|S| over nonempty independent S of the model (exact)."""
    P, Q = 7, 1
    best = None
    for _ in range(50):
        val, S, sl = M.solve(lambda f, P=P, Q=Q: P - Q * f, Q)
        if val is None or val <= 0:
            break
        u, _ = M.ub(S, sl)
        r = Fraction(u, len(S))
        best = (r, S, u)
        P, Q = r.numerator, r.denominator
    return best


def main():
    a = sys.argv[1:]
    cid = a[0]
    ratio = None
    if "--ratio" in a:
        k = a.index("--ratio")
        ratio = (int(a[k + 1]), int(a[k + 2]))
        case_check.RATIO = ratio
    D = int(a[a.index("--branch") + 1]) if "--branch" in a else 2
    B = int(a[a.index("--budget") + 1]) if "--budget" in a else 40
    stem = a[a.index("--out") + 1] if "--out" in a else "2g_step0"
    geom.TANGENT = tangent.prove
    case = load(cid)
    rec = {"id": cid, "ratio": ratio}
    t0 = time.time()
    errs = local_facts_ok(case)
    rec["local_facts_errors"] = errs
    if case["h"] is not None and not errs:
        ok, n, box, reasons = breakbnb.bnb(30.0, 33.5573, minw=1e-9)
        rec["break_lemma"] = {"certified": ok, "boxes": n, "range_deg": [30.0, 33.5573]}
        if ok:
            coef = [0] * (case["L"] - 1)
            coef[case["h"]] = 1
            case["constraints"].append({"coef": coef, "op": ">=", "rhs": THETA_STAR_UNITS, "lemma": "2f break"})
    out = ROOT / "results" / f"{stem}.jsonl"
    # phase 1: forcing only, then min ratio in the root forced configuration
    res, M = force_case(case, ret_model=True, general=10, branch=0)
    rec["forcing"] = {"status": res["status"], "steps": res["n_steps"], "vertices": res["n_vertices"],
                      "reason": res.get("reason"), "certificate": res.get("certificate")}
    if res["status"] != "closed":
        mr = min_ratio(M)
        rec["min_ratio"] = {"r": str(mr[0]), "float": float(mr[0]), "S": mr[1], "ub": mr[2]} if mr else None
    rec["t_phase1"] = round(time.time() - t0, 1)
    with open(out, "a") as f:
        f.write(json.dumps(rec, default=str) + "\n")
    print(cid, "phase1", rec["forcing"]["status"], rec.get("min_ratio", {}) and rec["min_ratio"]["r"],
          rec.get("break_lemma"), errs, rec["t_phase1"], "s", flush=True)
    if res["status"] == "closed" or not D:
        return
    # phase 2: branching
    t1 = time.time()
    res2 = force_case(case, general=10, branch=D, budget=B)
    rec2 = {"id": cid, "ratio": ratio, "phase": 2, "status": res2["status"], "branched": res2.get("branched"),
            "deepest": res2["tree"].get("deepest"), "secs": round(time.time() - t1, 1)}
    with open(out, "a") as f:
        f.write(json.dumps(rec2, default=str) + "\n")
    print(cid, "phase2", res2["status"], rec2["deepest"], rec2["secs"], "s", flush=True)


if __name__ == "__main__":
    main()
