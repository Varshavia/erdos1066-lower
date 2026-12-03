"""Sub-step 1b: deletion / expansion check and equality forcing on the m = 6 strip cases.

Neighbourhood bound. For a candidate S (positioned vertices, plus the abstract p_{-1}),
    N(S) is contained in  U_{v in S} nb(v)  plus  free(v) unnamed further neighbours per v,
where nb(v) holds named vertices (positioned or of unknown position) and free(v) counts the rest:
  - exact lists (p_0..p_9 from Lemmas 2.8/4.1/4.2, q_1..q_7 from Lemma 3.3): nb = list members
    that are not separated from v, free = 0;
  - p_{-1} (Lemma 2.8): nb = {p_0, q_0}, free = 2;
  - any other vertex (q_0, q_8, t_i, forced points): nb = sure neighbours, free = 6 - |nb|, and
    for t_{a+1} with Lemma 3.5: free <= 2 - |nb minus {t_a, t_{a+2}, q_{a+1}, q_{a+2}}|.
Distinct names may coincide; counting them separately only over-counts N(S), which is safe.

Stage `check` uses only these degree facts. Stage `force` adds exact angular geometry and de Groot's
equality forcing:
  - gaps: the sure neighbours of v have directions w^a E_c (oracle); between consecutive ones the
    angle is 60k - 60(Psi_c2 - Psi_c1), so a gap holds at most k-1 further neighbours if c1 = c2
    (positions then forced at v + w^{a1+j} E_c1 when all k-1 are present), k-2 if c1 < c2, k-1 if
    c1 > c2 (positions free). In an exact gap a candidate position that overlaps a vertex or is
    adjacent to a vertex with no room left lowers the bound to k-2 (paper, Lemma 4.5);
    free(v) <= gapcap(v) - |named(v)|, and |named(v)| > gapcap(v) is a contradiction;
  - forcing: if T is independent, |T| <= 6 and UB(N(T)) = 3|T| (tight), then every counted
    neighbour exists and they are distinct (Corollary 2.2), so every member v with
    |named(v)| + free(v) = gapcap(v) has all its gaps full and its exact-gap positions occupied.
    The same holds without T when |named(v)| = gapcap(v) for an exact list. A new point adjacent
    to a list vertex takes one of its unknown names (e.g. b = r4, u = s7), or is a contradiction.
Every relation between points comes from geom.classify on the case's turn states.

Usage: python case_check.py check|force [type ...] [--limit N]
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

from pysat.card import CardEnc, EncType
from pysat.examples.rc2 import RC2
from pysat.formula import WCNF

import tangent
from geom import UNITS, Turns, classify, key, p_add, p_sub, penny_used

ROOT = Path(__file__).resolve().parent.parent
TYPES = ["nobreak", "h1", "h2", "h3"]
PM1 = "p-1"


class Model:
    def __init__(self, case, geometry, use_cons=True, relaxed=True):
        self.case = case
        self.m = case["m"]
        self.geometry = geometry
        cons = [(k["coef"], k["rhs"]) for k in case["constraints"] if k["op"] == ">="] if use_cons else []
        self.T = Turns(["-"] + list(case["turns"]), cons)
        self.pos = {n: {c: (r, s) for c, r, s in v} for n, v in case["vertices"].items()}
        self.original = set(self.pos)
        self.rel = {}
        for pr, v in case["pairs"].items():
            a, b = pr.split(",")
            self.rel[a, b] = self.rel[b, a] = v.rstrip("*")
        self.unknown = [u for u in case["unknown_vertices"]]
        self.lst, self.besides = {}, {}
        for f in case["facts"]:
            v = f.get("v")
            if v is None or v == PM1:
                continue
            if "nbrs" in f:
                self.lst[v] = list(f["nbrs"])
            if "nbrs_within" in f:
                self.lst[v] = list(f["nbrs_within"])
            if "besides" in f:
                self.besides[v] = (set(f["besides"]), f["extra_le"])
        self.pm1 = PM1 in self.unknown
        self.nforced = 0
        self.skipped = []
        self.skipkeys = set()
        self.tangent_pairs = []
        self.maybe = []
        self.relaxed = relaxed
        self.overlap = None
        self._dir = {}

    # ------------------------------------------------------------ relations
    def r(self, a, b):
        if (a, b) not in self.rel:
            D = p_sub(self.pos[b], self.pos[a])
            v, flag = classify(D, self.T)
            self.rel[a, b] = self.rel[b, a] = v
            if flag == "tangent":
                self.note_tangent(a, b, v, D)
        return self.rel[a, b]

    def note_tangent(self, a, b, v, D):
        Dk = tuple(sorted(D.items()))
        pr = tangent.prove(Dk, self.T.signature(), self.T.ccons, tuple(penny_used(Dk, self.T.penny)))
        self.tangent_pairs.append({"pair": [a, b], "verdict": v, "D": [[c, *z] for c, z in Dk],
                                   "proof": pr[1] if pr else None})

    def refresh(self):
        """The admissible domain shrank (new penny constraint): recompute undecided relations."""
        for (a, b), v in list(self.rel.items()):
            if v == "unk" and a < b:
                del self.rel[a, b], self.rel[b, a]
                if self.r(a, b) == "overlap":
                    self.overlap = f"penny constraints force |{a} - {b}| < 1"
        self.skipkeys = set()

    def direction(self, v, y):
        if (v, y) not in self._dir:
            res, info = classify(p_sub(self.pos[y], self.pos[v]), self.T)
            assert res == "adj"
            self._dir[v, y] = info
        return self._dir[v, y]

    def known(self, v):
        return [y for y in self.pos if y != v and self.r(v, y) == "adj"]

    def named(self, v):
        return [x for x in self.lst.get(v, []) if x in self.unknown]

    # ------------------------------------------------------------ slots
    def gaps(self, v):
        """[(cap, exact positions or None)] for the angular gaps of v, or None if no sure neighbour."""
        ds = sorted(self.direction(v, y) for y in self.known(v))
        if not ds:
            return None
        out = []
        for i, (a1, c1) in enumerate(ds):
            a2, c2 = ds[(i + 1) % len(ds)]
            k = (a2 - a1) % 6 or 6
            if c1 == c2:
                cands = [p_add(self.pos[v], {c1: UNITS[(a1 + j) % 6]}) for j in range(1, k)]
                if any(self.blocked(X) for X in cands):
                    out.append((max(k - 2, 0), None))
                else:
                    out.append((k - 1, cands))
            elif c1 < c2:
                out.append((max(k - 2, 0) if self.T.strict_between(c1, c2) else k - 1, None))
            else:
                out.append((k - 1, None))
        return out

    def room(self, w):
        """How many further (unnamed or named) neighbours w can still take."""
        if w in self.lst:
            return len(self.named(w))
        kn = self.known(w)
        rm = 6 - len(kn)
        if w in self.besides:
            bes, e = self.besides[w]
            rm = min(rm, e - len([y for y in kn if y not in bes]))
        return rm

    def blocked(self, X):
        for y, Y in self.pos.items():
            v, _ = classify(p_sub(X, Y), self.T)
            if v == "overlap":
                return True
            if v == "adj" and self.room(y) <= 0:
                return True
        return False

    def slots(self, v):
        """(nb set, free count, gapcap or None, exact positions list) for a candidate v."""
        if v == PM1:
            return {"p0", "q0"}, 2, None, []
        if v in self.lst:
            nb = {x for x in self.lst[v] if x in self.unknown or (x in self.pos and self.r(v, x) != "sep")}
            free = 0
        else:
            kn = self.known(v)
            nb = set(kn)
            free = 6 - len(kn)
            if v in self.besides:
                bes, e = self.besides[v]
                free = min(free, e - len([y for y in kn if y not in bes]))
        gapcap, exact = None, []
        if self.geometry:
            g = self.gaps(v)
            if g is not None:
                gapcap = sum(c for c, _ in g)
                exact = [X for c, xs in g if xs for X in xs if key(X) not in self.skipkeys]
                free = min(free, gapcap - len(self.named(v)))
        return nb, max(free, 0), gapcap, exact

    # ------------------------------------------------------------ consistency
    def contradiction(self):
        if self.overlap:
            return self.overlap
        for v in self.pos:
            kn = self.known(v)
            if v in self.lst and any(y not in self.lst[v] for y in kn):
                return f"{v} has a neighbour outside its exact list"
            if len(kn) > 6:
                return f"{v} has degree > 6"
            if self.geometry and v in self.lst:
                _, _, gc, _ = self.slots(v)
                if gc is not None and len(self.named(v)) > gc:
                    return f"{v}: {len(self.named(v))} named neighbours, room for {gc}"
        return None

    # ------------------------------------------------------------ MaxSAT
    def candidates(self):
        return sorted(self.pos) + ([PM1] if self.pm1 else [])

    def conflict(self, a, b):
        if PM1 in (a, b):
            o = b if a == PM1 else a
            return o in ("p0", "q0") or o not in self.original
        return self.r(a, b) != "sep"

    def solve(self, gain, wy, card=None, need=None, block=(), exact=False):
        C = self.candidates()
        sl = {v: self.slots(v) for v in C}
        U = sorted({u for v in C for u in sl[v][0]})
        x = {v: i + 1 for i, v in enumerate(C)}
        y = {u: len(C) + i + 1 for i, u in enumerate(U)}
        top = len(C) + len(U)
        w = WCNF()
        for i, a in enumerate(C):
            for b in C[i + 1:]:
                if self.conflict(a, b):
                    w.append([-x[a], -x[b]])
            for u in sorted(sl[a][0]):
                w.append([-x[a], y[u]])
            g = gain(sl[a][1])
            if g > 0:
                w.append([x[a]], weight=g)
            elif g < 0:
                w.append([-x[a]], weight=-g)
        for u in U:
            w.append([-y[u]], weight=wy)
        w.append([x[v] for v in C])
        if need is not None:
            cl = [x[v] for v in C if need(v, sl[v])]
            if not cl:
                return None, [], sl
            w.append(cl)
        for S in block:
            w.append([-x[v] for v in S] + [x[v] for v in C if v not in S])
        if card is not None:
            enc = (CardEnc.equals if exact else CardEnc.atmost)([x[v] for v in C], bound=card, top_id=top,
                                                                encoding=EncType.seqcounter)
            w.extend(enc.clauses)
        with RC2(w) as rc2:
            model = rc2.compute()
        if model is None:
            return None, [], sl
        S = [v for v in C if model[x[v] - 1] > 0]
        return self.ub_val(S, sl, gain, wy), S, sl

    def ub(self, S, sl):
        names = set().union(*(sl[v][0] for v in S))
        return len(names) + sum(sl[v][1] for v in S), sorted(names)

    def ub_val(self, S, sl, gain, wy):
        names = set().union(*(sl[v][0] for v in S))
        return sum(gain(sl[v][1]) for v in S) - wy * len(names)

    def deletion(self):
        m = self.m
        val, S, sl = self.solve(lambda f: (3 * m - 1) - m * f, m)
        if val is not None and val >= 0:
            u, names = self.ub(S, sl)
            assert m * u <= (3 * m - 1) * len(S)
            return {"kind": "deletion", "S": S, "size": len(S), "ub": u, "named_nbrs": names,
                    "free": {v: sl[v][1] for v in S if sl[v][1]}, "check": f"{m}*{u} <= {3 * m - 1}*{len(S)}"}
        return None

    def tight(self, need=None, block=()):
        val, T, sl = self.solve(lambda f: 3 - f, 1, card=self.m, need=need, block=block)
        return val, T, sl

    # ------------------------------------------------------------ forcing
    def add_point(self, X, at):
        """Add a forced point; return a contradiction string or None.

        A point with an undecided ('unk') relation to an existing point is not added: it might
        coincide with that point, which would make name identifications and degree counts unsafe.
        Leaving out a forced point only discards information, so this is always sound."""
        verdict, flags = {}, {}
        for y, Y in self.pos.items():
            v, fl = classify(p_sub(X, Y), self.T)
            if v == "same":
                return None
            verdict[y], flags[y] = v, fl
        unk = [y for y, v in verdict.items() if v == "unk"]
        bounds = {}
        if unk and self.relaxed:
            # relaxed guard: X may be added if each undecided partner is provably bounded away
            # from X (|D|^2 >= 1/2 by interval arithmetic), so the two cannot coincide; the pair
            # is then 'maybe adjacent' and gives a penny constraint |D| >= 1.
            for y in unk:
                Dk = tuple(sorted(p_sub(X, self.pos[y]).items()))
                b = tangent.bounded_below(Dk, self.T.signature(), self.T.ccons,
                                          tuple(penny_used(Dk, self.T.penny)))
                if b is None:
                    break
                bounds[y] = b
        if unk and len(bounds) < len(unk):
            self.skipkeys.add(key(X))
            self.skipped.append({"at": at, "pos": [[c, *z] for c, z in sorted(X.items())],
                                 "unk_with": unk})
            return None
        self.nforced += 1
        n = f"f{self.nforced}"
        self.pos[n] = X
        for y, v in verdict.items():
            self.rel[n, y] = self.rel[y, n] = v
        if bounds:
            self.T.penny = self.T.penny + tuple(tuple(sorted(p_sub(X, self.pos[y]).items())) for y in bounds)
            self.maybe.extend({"pair": [n, y], "min_dist2": round(b, 4)} for y, b in bounds.items())
            self.refresh()
            if flags[y] == "tangent":
                self.note_tangent(n, y, v, p_sub(self.pos[y], X))
        ident = []
        for y in list(self.pos):
            if y == n:
                continue
            v = self.r(n, y)
            if v == "overlap":
                return f"forced point {n} (from {at}) overlaps {y}"
            if v == "adj" and y in self.lst and n not in self.lst[y]:
                nm = self.named(y)
                if not nm:
                    return f"forced point {n} (from {at}) is a further neighbour of {y}, whose list is full"
                u = nm[0]
                self.unknown.remove(u)
                for lst in self.lst.values():
                    for i, z in enumerate(lst):
                        if z == u:
                            lst[i] = n
                if u == PM1:
                    self.pm1 = False
                ident.append(u)
        self.log.append({"name": n, "at": at, "pos": [[c, *z] for c, z in sorted(X.items())],
                         "is": ident})
        return None

    def saturate(self, vs):
        """Place the exact-gap positions of every saturated vertex in vs."""
        self.log = []
        for v in vs:
            nb, free, gc, exact = self.slots(v)
            if gc is None or len(self.named(v)) + free != gc:
                continue
            for X in exact:
                c = self.add_point(X, v)
                if c:
                    return c
        return None


def forcible(model):
    def need(v, s):
        nb, free, gc, exact = s
        return v != PM1 and gc is not None and len(model.named(v)) + free == gc and len(exact) > 0
    return need


def check_case(case, limit_tight=20):
    M = Model(case, geometry=False)
    out = {"id": case["id"], "turns": case["turns"], "h": case["h"]}
    c = M.contradiction()
    if c:
        out.update(status="closes", certificate={"kind": "contradiction", "reason": c})
        return out
    d = M.deletion()
    if d:
        out.update(status="closes", certificate=d)
        return out
    tights, block = [], []
    while len(tights) < limit_tight:
        val, T, sl = M.tight(block=block)
        if val is None or val < 0:
            break
        tights.append({"T": T, "slots": {v: len(M.named(v)) + sl[v][1] for v in T if len(M.named(v)) + sl[v][1]}})
        block.append(T)
    out.update(status="tight" if tights else "stuck", n_tight=len(tights),
               n_tight_with_slots=sum(bool(t["slots"]) for t in tights), tight_sets=tights[:5])
    return out


def required(m, s):
    """Least |N(S)| of a non-deletable independent s-set: m|N| > (3m-1)s."""
    return (3 * m - 1) * s // m + 1


def tight_large(M, need, general):
    """Larger-set lever: an independent set of size s in m+1..general with UB(N(S)) = required(m, s)."""
    for s in range(M.m + 1, general + 1):
        val, T, sl = M.solve(lambda f: -f, 1, card=s, need=need, exact=True)
        if val is None:
            continue
        if -val == required(M.m, s):
            return T, sl, s
    return None, None, None


def force_case(case, max_steps=30, ret_model=False, use_cons=True, general=0, relaxed=True):
    M = Model(case, geometry=True, use_cons=use_cons, relaxed=relaxed)
    out = {"id": case["id"], "turns": case["turns"], "h": case["h"], "steps": []}
    for step in range(max_steps + 1):
        c = M.contradiction()
        if c:
            out.update(status="closed", certificate={"kind": "contradiction", "reason": c})
            break
        d = M.deletion()
        if d:
            out.update(status="closed", certificate=d)
            break
        if step == max_steps:
            out.update(status="open", reason="step cap")
            break
        # unconditional saturation (exact lists whose named neighbours fill every gap)
        need = forcible(M)
        sat = [v for v in M.candidates() if v in M.lst and need(v, M.slots(v))
               and M.slots(v)[1] == 0 and len(M.named(v)) == M.slots(v)[2]]
        if sat:
            c = M.saturate(sat)
            out["steps"].append({"kind": "degree", "vertices": sat, "forced": M.log})
        else:
            val, T, sl = M.tight(need=need)
            kind = "tight"
            if (val is None or val < 0) and general:
                T, sl, size = tight_large(M, need, general)
                val, kind = (0, f"tight-large (s={size})") if T else (val, kind)
            if val is None or val < 0:
                dv, _, _ = M.solve(lambda f: (3 * M.m - 1) - M.m * f, M.m)
                out.update(status="open", reason=f"no forcible tight set (best expansion value {val}, "
                                                  f"best deletion value {dv})")
                break
            u, _ = M.ub(T, sl)
            nskip = len(M.skipped)
            c = M.saturate([v for v in T if need(v, sl[v])])
            out["steps"].append({"kind": kind, "T": T, "ub": u, "forced": M.log})
        if c:
            out.update(status="closed", certificate={"kind": "contradiction", "reason": c})
            break
        if not out["steps"][-1]["forced"]:
            if out["steps"][-1]["kind"] != "degree" and len(M.skipped) > nskip:
                continue  # every point of this set was skipped; skipkeys steer the search elsewhere
            out.update(status="open", reason="forcing added nothing")
            break
    out["n_vertices"] = len(M.pos)
    out["n_steps"] = len(out["steps"])
    # identification of forced points with unknown names assumes every relation is decided
    out["unk_relations"] = sum(v == "unk" for (a, b), v in M.rel.items() if a < b)
    out["skipped_forced_points"] = M.skipped
    out["tangent_pairs"] = M.tangent_pairs
    out["constraints_used"] = [list(c) for c in M.T.ccons]
    out["maybe_adjacent"] = M.maybe
    out["penny_constraints"] = len(M.T.penny)
    if ret_model:
        return out, M
    return out


def main():
    mode = sys.argv[1]
    args = sys.argv[2:]
    limit = None
    if "--limit" in args:
        i = args.index("--limit")
        limit = int(args[i + 1])
        args = args[:i] + args[i + 2:]
    types = args or TYPES
    fn = check_case if mode == "check" else force_case
    outname = ROOT / "results" / f"1b_{mode if mode == 'check' else 'forcing'}.jsonl"
    t0 = time.time()
    summary = {}
    with open(outname, "w") as f:
        for t in types:
            lines = (ROOT / "cases" / "m6" / f"{t}.jsonl").read_text().splitlines()[:limit]
            cnt = {}
            for ln in lines:
                case = json.loads(ln)
                res = fn(case)
                res["type"] = t
                f.write(json.dumps(res, separators=(",", ":")) + "\n")
                f.flush()
                cnt[res["status"]] = cnt.get(res["status"], 0) + 1
            summary[t] = cnt
            print(t, cnt, f"{time.time() - t0:.1f}s", flush=True)
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
