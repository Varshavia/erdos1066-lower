"""Rerun the forced cases of results/1b_forcing.jsonl (with the unk guard) and check each final
deletion set numerically: pairwise distance > 1 at random admissible turns. Replaces their lines."""
import json, random, sys
from pathlib import Path
from case_check import force_case, ROOT, PM1
from strip import sample, class_dirs, to_complex

rng = random.Random(7)
path = ROOT / "results" / "1b_forcing.jsonl"
rows = [json.loads(l) for l in path.read_text().splitlines()]
cases = {}
for t in ["nobreak", "h1", "h2", "h3"]:
    for ln in (ROOT / "cases" / "m6" / f"{t}.jsonl").read_text().splitlines():
        c = json.loads(ln); cases[c["id"]] = c
for i, r in enumerate(rows):
    if r["n_steps"] == 0:
        r["unk_relations"] = 0  # no forced points: all relations are the case file's (0 unk)
        continue
    c = cases[r["id"]]
    new, M = force_case(c, ret_model=True)
    new["type"] = r["type"]
    if new["status"] != "closed" or new["certificate"]["kind"] != "deletion":
        rows[i] = new
        print(r["id"], new["status"], new["n_steps"], new.get("reason"), "skipped", len(new["skipped_forced_points"]), flush=True)
        continue
    S = [v for v in new["certificate"]["S"] if v != PM1]
    worst = 9.0
    for _ in range(50):
        th = sample(c["L"], c["turns"], c["h"], rng)
        dirs = class_dirs(c["turns"], th)
        z = {v: to_complex(M.pos[v], dirs) for v in S}
        worst = min([worst] + [abs(z[a] - z[b]) for j, a in enumerate(S) for b in S[j + 1:]])
    new["numeric_min_dist_in_S"] = round(worst, 6)
    rows[i] = new
    print(r["id"], new["status"], new["n_steps"], "unk", new["unk_relations"], "min dist in S", round(worst, 4), "skipped", len(new["skipped_forced_points"]), flush=True)
path.write_text("".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows))
