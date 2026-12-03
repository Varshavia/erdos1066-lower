"""Run the degree-facts check or the forcing on all cases of one m, and draw the open cases.

Usage: python run_cases.py M check|force OUTSTEM [--general G] [--tangent] [--types t1,t2] [--ids a,b]
Writes results/OUTSTEM.jsonl, and for force results/OUTSTEM_open.txt with an ASCII picture per
open case (all turns set to 0 for drawing: a point sum_c (r_c + s_c w) E_c is drawn at the
lattice point (sum r_c, sum s_c)).
"""

from __future__ import annotations

import json
import sys
import time

import geom
import tangent
from case_check import ROOT, check_case, force_case


def flat(P):
    return (sum(r for r, s in P.values()), sum(s for r, s in P.values()))


def picture(case, M):
    marks = {}
    for n, P in M.pos.items():
        a, b = flat(P)
        if n[0] == "p":
            ch = n[1:] if len(n) == 2 else "p"
        elif n[0] in "qt":
            ch = n[0]
        else:
            ch = "o"
        marks[(a, b)] = "*" if (a, b) in marks else ch
    bs = [b for _, b in marks]
    xs = [2 * a + b for a, b in marks]
    lines = []
    for b in range(max(bs), min(bs) - 1, -1):
        row = ""
        for x in range(min(xs), max(xs) + 1):
            if (x - b) % 2:
                row += " "
                continue
            a = (x - b) // 2
            row += marks.get((a, b), ".")
        lines.append("   " + row.rstrip())
    return "\n".join(lines)


def main():
    m, mode, stem = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    args = sys.argv[4:]
    general = int(args[args.index("--general") + 1]) if "--general" in args else 0
    branch = int(args[args.index("--branch") + 1]) if "--branch" in args else 0
    if "--tangent" in args:
        geom.TANGENT = tangent.prove
    idx = json.loads((ROOT / "cases" / f"m{m}" / "index.json").read_text())
    types = args[args.index("--types") + 1].split(",") if "--types" in args else list(idx["types"])
    ids = set(args[args.index("--ids") + 1].split(",")) if "--ids" in args else None
    t0 = time.time()
    summary = {}
    pics = []
    with open(ROOT / "results" / f"{stem}.jsonl", "w") as f:
        for t in types:
            cnt = {}
            for ln in (ROOT / "cases" / f"m{m}" / f"{t}.jsonl").read_text().splitlines():
                case = json.loads(ln)
                if ids and case["id"] not in ids:
                    continue
                if mode == "check":
                    res = check_case(case)
                else:
                    res, M = force_case(case, ret_model=True, general=general, branch=branch)
                    if res["status"] != "closed":
                        pics.append((t, case["turns"].count("p"), case["id"], res, picture(case, M)))
                res["type"] = t
                f.write(json.dumps(res, separators=(",", ":")) + "\n")
                f.flush()
                key = res["status"] + ("" if mode == "check" or res["status"] != "closed"
                                       else " (branched)" if res.get("branched")
                                       else " (forced)" if res["n_steps"] else " (no forcing)")
                print("  ", case["id"], key, flush=True)
                cnt[key] = cnt.get(key, 0) + 1
            summary[t] = cnt
            print(t, cnt, f"{time.time() - t0:.0f}s", flush=True)
    print(json.dumps(summary))
    if mode == "force":
        with open(ROOT / "results" / f"{stem}_open.txt", "w") as f:
            f.write("Open cases, by type, fewest positive turns first. Picture: all turns set to 0;\n"
                    "digits = p_j, q = second layer, t = t_i, o = forced point, * = two points drawn\n"
                    "at one lattice point.\n\n")
            for t, npos, cid, res, pic in sorted(pics, key=lambda x: (types.index(x[0]), x[1], x[2])):
                f.write(f"{cid}  (type {t}, turns theta_1..: {res['turns']})\n")
                f.write(f"  stall: {res.get('reason')}\n")
                f.write(f"  forcing steps: {res['n_steps']}, vertices: {res['n_vertices']}, "
                        f"maybe-adjacent pairs: {len(res['maybe_adjacent'])}\n")
                for sk in res["skipped_forced_points"]:
                    f.write(f"  skipped point at {sk['at']} {sk['pos']}, undecided vs {sk['unk_with']}\n")
                f.write(pic + "\n\n")
        print(f"{len(pics)} open; pictures in results/{stem}_open.txt")


if __name__ == "__main__":
    main()
