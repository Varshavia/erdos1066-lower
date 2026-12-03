"""2g step 5: rerun forcing (general 10, no branching) on the forcing-closed m = 5 cases at a given
deletion ratio P/Q (case_check.RATIO) and at the default 14/5."""
import json, sys
import case_check, geom, tangent
from case_check import ROOT, force_case
geom.TANGENT = tangent.prove
ids = json.load(open(ROOT / "results" / "2g" / "forced_closed_ids.json"))
P, Q = int(sys.argv[1]), int(sys.argv[2])
with open(ROOT / "results" / f"2g_recheck_{P}_{Q}.jsonl", "w") as f:
    for t, cid in ids:
        case = [json.loads(l) for l in (ROOT / "cases" / "m5" / f"{t}.jsonl").read_text().splitlines()
                if json.loads(l)["id"] == cid][0]
        out = {}
        for label, ratio in (("14/5", None), (f"{P}/{Q}", (P, Q))):
            case_check.RATIO = ratio
            r = force_case(case, general=10)
            out[label] = {"status": r["status"], "steps": r["n_steps"],
                          "cert": (r.get("certificate") or {}).get("kind"),
                          "check": (r.get("certificate") or {}).get("check")}
        print(cid, out, flush=True)
        f.write(json.dumps({"id": cid, **out}) + "\n")
