"""Sub-step 1a: the m = 6 strip model (de Groot, 6/23, Sections 2-3) on top of geom.py.

Strip (paper Lemma 2.8, (3.1), Lemmas 3.3-3.4, 3.9), with L = 2m - 3 = 9:
  p_0..p_L            boundary run; e_j = p_{j+1} - p_j, turns theta_1..theta_{L-1} >= 0, sum < pi/3
  q_i = p_i + w e_i   (0 <= i <= L-1), second layer (left equilateral apex of p_i p_{i+1})
  r_i, s_i            the two further neighbours of q_i (1 <= i <= L-2), cyclic order
                      s_i, r_i, q_{i-1}, p_i, p_{i+1}, q_{i+1}
  t_i = s_i = r_{i+1} = p_i + w (e_i + e_{i+1})   for 1 <= i <= L-3 unless i is the break h
A case fixes the state of every turn ('z' = 0, 'p' > 0) and the break h in {1,2,3} or None.
At a break, s_h and r_{h+1} are distinct vertices of undetermined position, theta_{h+1} > 0 and
theta_h + 2 theta_{h+1} + theta_{h+2} >= pi/3 (paper (3.6)). The paper excludes h = None
(Lemma 3.6, a hand argument); the no-break cases are kept for the machine check.

Usage: python strip.py            writes cases/m6/*.jsonl and cases/m6/index.json, runs the checks
"""

from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from pathlib import Path

from geom import Turns, classify, key, p_add, p_sub

ROOT = Path(__file__).resolve().parent.parent
W = (0, 1)  # omega in (r, s) coordinates
ONE = (1, 0)


def unit(c, z):
    return {c: z}


def build_case(L, states, h, m=6):
    """states: string of L-1 chars over {z,p} for theta_1..theta_{L-1}; h: break index or None."""
    assert len(states) == L - 1
    T = Turns(["-"] + list(states))
    e = [unit(T.edge(j), ONE) for j in range(L)]
    we = [unit(T.edge(j), W) for j in range(L)]
    pos = {}
    P = {}
    for i in range(L + 1):
        pos[f"p{i}"] = P
        if i < L:
            pos[f"q{i}"] = p_add(P, we[i])
            P = p_add(P, e[i])
    tidx = [i for i in range(1, L - 2) if i != h]
    for i in tidx:
        pos[f"t{i}"] = p_add(pos[f"p{i}"], p_add(we[i], we[i + 1]))

    # names of r_i, s_i (1 <= i <= L-2)
    def s_name(i):
        return f"t{i}" if i in tidx else f"s{i}"

    def r_name(i):
        return f"t{i - 1}" if (i - 1) in tidx else f"r{i}"

    # for m = 6 the names U9a/U9b are kept (L = 9); in general U{L}a/U{L}b
    ua, ub = f"U{L}a", f"U{L}b"
    unknown = ["p-1", "r1", f"s{L - 2}", ua, ub]
    if h is not None:
        unknown += [f"s{h}", f"r{h + 1}"]

    facts = [
        {"lemma": "2.8, 4.2", "v": "p0", "deg": 3, "nbrs": ["p-1", "p1", "q0"]},
        {"lemma": "4.2", "v": f"p{L}", "deg": 4, "nbrs": [f"p{L - 1}", f"q{L - 1}", ua, ub],
         "note": f"{ua}, {ub} undetermined (may coincide with named vertices)"},
        {"lemma": "2.8", "v": "p-1", "deg_le": 4, "nbrs_include": ["p0"], "maybe": ["q0"], "extra_le": 2,
         "note": "deg p-1 = 3, or deg p-1 = 4 and p-1 q0 is an edge"},
        {"lemma": "3.1", "v": "p-1", "sep_from": "p_j, q_j, t_j (j >= 1)",
         "note": "distance > 1 from every p_j, q_j, t_j with j >= 1"},
        {"lemma": "2.3", "default_deg_le": 6, "note": "planar, max degree 6"},
    ]
    for i in range(1, L):
        facts.append({"lemma": "4.1", "v": f"p{i}", "deg": 4,
                      "nbrs": [f"p{i - 1}", f"p{i + 1}", f"q{i - 1}", f"q{i}"]})
    for i in range(1, L - 1):
        facts.append({"lemma": "3.3, 4.3", "v": f"q{i}", "deg_le": 6,
                      "nbrs_within": [f"p{i}", f"p{i + 1}", f"q{i - 1}", f"q{i + 1}", r_name(i), s_name(i)],
                      "cyclic": [s_name(i), r_name(i), f"q{i - 1}", f"p{i}", f"p{i + 1}", f"q{i + 1}"]})
    for a in range(1, L - 4):
        if all(x in tidx for x in (a, a + 1, a + 2)):
            facts.append({"lemma": "3.5", "v": f"t{a + 1}", "extra_le": 2,
                          "besides": [f"t{a}", f"t{a + 2}", f"q{a + 1}", f"q{a + 2}"],
                          "note": f"|N(t{a + 1}) minus {{t{a}, t{a + 2}, q{a + 1}, q{a + 2}}}| <= 2"})
    if h is not None:
        facts.append({"lemma": "3.9", "note": f"s{h} != r{h + 1}; s{h} ~ q{h}, r{h + 1} ~ q{h + 1}"})

    # linear constraints on theta (units of pi/3): (coeffs over theta_1..theta_{L-1}, op, rhs)
    cons = [{"coef": [1] * (L - 1), "op": "<", "rhs": 1, "lemma": "2.8"}]
    if h is not None:
        c = [0] * (L - 1)
        for j, w in ((h, 1), (h + 1, 2), (h + 2, 1)):
            c[j - 1] += w
        cons.append({"coef": c, "op": ">=", "rhs": 1, "lemma": "3.8 (3.6)"})
        assert states[h] == "p"  # theta_{h+1} > 0

    names = sorted(pos, key=lambda n: ("pqt".index(n[0]), int(n[1:])))
    pairs = {}
    for a, b in itertools.combinations(names, 2):
        verdict, flag = classify(p_sub(pos[b], pos[a]), T)
        pairs[f"{a},{b}"] = verdict + ("*" if flag == "float" else "")
    case = {
        "id": f"m{m}-{'nb' if h is None else 'h' + str(h)}-{states}",
        "m": m, "L": L, "h": h, "turns": states,
        "edge_class": [T.edge(j) for j in range(L)],
        "constraints": cons,
        "witness": witness(L, states, h),
        "vertices": {n: [[c, *z] for c, z in sorted(pos[n].items())] for n in names},
        "unknown_vertices": unknown,
        "pairs": pairs,
        "facts": facts,
    }
    return case, pos, T


def witness(L, states, h, delta=0.01):
    """An admissible choice of turns (units of pi/3), proving the case is nonempty."""
    th = [delta if s == "p" else 0.0 for s in states]
    if h is not None:
        th[h] = 0.5 + delta  # theta_{h+1}
    assert sum(th) < 1
    return th


def sample(L, states, h, rng):
    while True:
        th = [rng.random() if s == "p" else 0.0 for s in states]
        tot = sum(th)
        if tot == 0:
            return th
        th = [x / tot * rng.random() for x in th]
        if sum(th) >= 1 or any(s == "p" and x <= 0 for s, x in zip(states, th)):
            continue
        if h is not None and th[h - 1] + 2 * th[h] + th[h + 1] < 1:
            continue
        return th


def class_dirs(states, th):
    dirs, psi = [1 + 0j], 0.0
    for s, x in zip(states, th):
        psi += x
        if s != "z":
            dirs.append(complex(math.cos(-math.pi / 3 * psi), math.sin(-math.pi / 3 * psi)))
    return dirs


def to_complex(P, dirs):
    w = complex(0.5, math.sqrt(3) / 2)
    return sum((r + s * w) * dirs[c] for c, (r, s) in P.items())


def paper_expect(a, b, states, L):
    """Verdict predicted by Lemmas 3.2 and 3.4 for a named pair, or None."""
    ta, ia, tb, ib = a[0], int(a[1:]), b[0], int(b[1:])
    if ta > tb or (ta == tb and ia > ib):
        ta, ia, tb, ib = tb, ib, ta, ia
    z = lambda j: states[j - 1] == "z"
    if ta == tb == "p":
        return "adj" if ib - ia == 1 else "sep"
    if (ta, tb) == ("p", "q"):
        return "adj" if ia in (ib, ib + 1) else "sep"
    if (ta, tb) == ("p", "t"):
        return "sep"
    if ta == tb == "q":
        if ib - ia >= 2:
            return "sep"
        return "adj" if z(ia + 1) else "sep"
    if (ta, tb) == ("q", "t"):
        if ia in (ib, ib + 1):
            return "adj"
        if ia == ib - 1 or ia == ib + 2:
            return "sep"  # 3.2(5) and |q_{i+2} - t_i| >= sqrt 3 (3.4)
        return None
    if ta == tb == "t" and ib - ia == 1:
        return "adj" if z(ia + 1) and z(ia + 2) else "sep"
    return None


def main(L=9, m=6, nsamples=30, seed=1):
    t0 = time.time()
    rng = random.Random(seed)
    out = ROOT / "cases" / f"m{m}"
    out.mkdir(parents=True, exist_ok=True)
    index = {"m": m, "L": L, "types": {}, "schema": SCHEMA}
    problems = []
    # m = 6: h in {1,2,3} by the paper's Lemmas 3.6 and 3.9. Otherwise every break position of
    # the relations s_i = r_{i+1}, 1 <= i <= L-3, is kept (Lemma 3.6 is specific to m = 6).
    hs = (1, 2, 3) if m == 6 else tuple(range(1, L - 2))
    index["breaks"] = list(hs)
    for h in (None,) + hs:
        tname = "nobreak" if h is None else f"h{h}"
        cases = []
        for bits in itertools.product("zp", repeat=L - 1):
            st = "".join(bits)
            if h is not None and st[h] != "p":
                continue
            case, pos, T = build_case(L, st, h, m)
            stats = {"adj": 0, "sep": 0, "unk": 0, "float": 0, "bad": 0}
            for pr, v in case["pairs"].items():
                vv = v.rstrip("*")
                stats["float"] += v.endswith("*")
                if vv in ("overlap", "same"):
                    stats["bad"] += 1
                    problems.append((case["id"], pr, v))
                else:
                    stats[vv] += 1
                a, b = pr.split(",")
                exp = paper_expect(a, b, st, L)
                if exp is not None and vv != exp:
                    problems.append((case["id"], pr, f"oracle {v}, paper {exp}"))
            # numeric check at random admissible turns
            for _ in range(nsamples):
                th = sample(L, st, h, rng)
                dirs = class_dirs(st, th)
                zc = {n: to_complex(P, dirs) for n, P in pos.items()}
                for pr, v in case["pairs"].items():
                    a, b = pr.split(",")
                    d = abs(zc[a] - zc[b])
                    vv = v.rstrip("*")
                    ok = {"adj": abs(d - 1) < 1e-9, "sep": d > 1 - 1e-12, "unk": True}.get(vv, False)
                    if not ok:
                        problems.append((case["id"], pr, f"numeric d={d:.6f} vs {v}"))
            case["stats"] = stats
            cases.append(case)
        with open(out / f"{tname}.jsonl", "w") as f:
            for c in cases:
                f.write(json.dumps(c, separators=(",", ":")) + "\n")
        agg = {k: sum(c["stats"][k] for c in cases) for k in ("adj", "sep", "unk", "float", "bad")}
        index["types"][tname] = {"file": f"{tname}.jsonl", "cases": len(cases),
                                 "cases_with_unk": sum(c["stats"]["unk"] > 0 for c in cases), **agg}
        print(tname, index["types"][tname], f"{time.time() - t0:.1f}s", flush=True)
    index["problems"] = [list(p) for p in problems[:200]]
    index["n_problems"] = len(problems)
    (out / "index.json").write_text(json.dumps(index, indent=1))
    print("problems:", len(problems))
    for p in problems[:20]:
        print("  ", p)


SCHEMA = {
    "id": "m{m}-{nb|h1|h2|h3}-{turn states theta_1..theta_{L-1}}",
    "turns": "'z' = 0, 'p' > 0, for theta_1..theta_{L-1} (units pi/3, clockwise)",
    "edge_class": "class of e_j; edges in one class are parallel, class c has direction exp(-i pi/3 Psi_c)",
    "vertices": "name -> [[class, r, s], ...] meaning sum (r + s w) E_class, w = exp(i pi/3); p0 = []",
    "unknown_vertices": "named vertices with undetermined position",
    "pairs": "oracle verdict for positioned pairs: adj | sep | unk (| overlap | same); '*' = float branch-and-bound",
    "constraints": "linear constraints on theta_1..theta_{L-1} in units of pi/3, besides theta >= 0 and the states",
    "witness": "admissible theta values (units pi/3) showing the case is nonempty",
    "facts": "structural facts from the paper (degrees, neighbourhoods), source lemma attached",
    "stats": "counts of pair verdicts",
}

if __name__ == "__main__":
    main(*(int(x) for x in sys.argv[1:]))
