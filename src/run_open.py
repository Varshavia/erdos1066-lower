"""1c: rerun forcing on the six cases left open by 1b. Usage: python run_open.py OUT [ids...]"""
import json, sys, time
from case_check import force_case, ROOT
import geom
import tangent

if "--tangent" in sys.argv:
    sys.argv.remove("--tangent")
    geom.TANGENT = tangent.prove

OPEN = ["m6-h2-zzpzzzzp", "m6-h2-pzpzzzzp", "m6-h3-zzzpzzzz", "m6-h3-pzzpzzzz", "m6-h3-zzzpzzzp", "m6-h3-pzzpzzzp"]
out = sys.argv[1]
ids = sys.argv[2:] or OPEN
cases = {}
for t in ["h2", "h3"]:
    for ln in (ROOT / "cases" / "m6" / f"{t}.jsonl").read_text().splitlines():
        c = json.loads(ln)
        cases[c["id"]] = (t, c)
with open(ROOT / "results" / out, "w") as f:
    for i in ids:
        t0 = time.time()
        t, c = cases[i]
        r = force_case(c)
        r["type"] = t
        for tp in r.get("tangent_pairs", []):  # attach the proof (cached)
            Dk = tuple(sorted((c, (a, b)) for c, a, b in tp["D"]))
            T = geom.Turns(["-"] + list(c["turns"]), [(k["coef"], k["rhs"]) for k in c["constraints"] if k["op"] == ">="])
            tp["proof"] = tangent.prove(Dk, T.signature(), T.ccons)[1]
        f.write(json.dumps(r, separators=(",", ":")) + "\n")
        cert = r.get("certificate", {})
        print(i, r["status"], "steps", r["n_steps"], "S", cert.get("size"), "ub", cert.get("ub"),
              r.get("reason"), "tangent", [(tp["pair"], tp["verdict"]) for tp in r.get("tangent_pairs", [])], "skipped", [(s["at"], s["pos"], s["unk_with"]) for s in r["skipped_forced_points"]],
              f"{time.time() - t0:.0f}s", flush=True)
