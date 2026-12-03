# LOG: Erdős #1066 lower bound

## 2026-12-03: sub-step 1a (m = 6 strip model, case enumeration, oracle validation)

Source for definitions: de Groot, `penny_6_23.pdf` (Tomodovodoo/Erdosproblems, `1066/In_works/`),
Lemmas 2.8, 3.1-3.9, 4.1. Notation: strip p_0..p_9 (L = 9 edges, turns θ_1..θ_8 ≥ 0, Σ < π/3),
q_i = p_i + ω e_i, t_i = s_i = r_{i+1} = p_i + ω(e_i + e_{i+1}) except at the break h.
Paper: exactly one break, h ∈ {1,2,3}, with θ_{h+1} > 0 and θ_h + 2θ_{h+1} + θ_{h+2} ≥ π/3 (3.6).
No-break is excluded in the paper by Lemma 3.6 (hand); kept here as a case type for machine checking.

Done:
- `src/strip.py`: builds a case from (turn states z/p, h) on top of `src/geom.py`: positioned
  vertices p_0..p_9, q_0..q_8, t_i (i ∈ 1..6 minus h), unknown-position vertices (p_{-1}, r_1, s_7,
  U9a/b, and s_h, r_{h+1} at a break), oracle verdict for every positioned pair, turn constraints,
  an admissible witness, and the structural facts with their lemma numbers.
- `cases/m6/{nobreak,h1,h2,h3}.jsonl` (one case per line) + `cases/m6/index.json` (schema, counts).
  Case = full z/p assignment of θ_1..θ_8; at a break θ_{h+1} = p is forced.

| type | cases | adj pairs | sep pairs | unk | float-decided | overlap/same |
| --- | --- | --- | --- | --- | --- | --- |
| nobreak | 256 | 11328 | 65472 | 0 | 46128 | 0 |
| h1 | 128 | 5312 | 30016 | 0 | 21768 | 0 |
| h2 | 128 | 5280 | 30048 | 0 | 22256 | 0 |
| h3 | 128 | 5280 | 30048 | 0 | 22400 | 0 |

  Total 640 cases; every case is nonempty (explicit witness). Runtime ≈ 1 min.
- Checks on all 640 cases (0 problems):
  - oracle vs paper: every pair covered by Lemmas 3.2 and 3.4 (p-p, p-q, p-t, q-q, q_i-t_j for
    j ∈ {i-2,...,i+1}, t_i-t_{i+1}) gets the predicted verdict, including q_iq_{i+1} ∈ E ⇔ θ_{i+1} = 0
    and t_it_{i+1} ∈ E ⇔ θ_{i+1} + θ_{i+2} = 0;
  - numerics: 30 random admissible turn vectors per case (with (3.6) at a break) agree with every verdict.
- `src/oracle_forcing.py`: forcing.py's flat loop rerun on the strip model, with all adjacency /
  coincidence decided by `geom.classify`; lattice adjacency cross-checked at every step.
  Validation (`results/1a_validation.txt`), m = 6, all flat:

  | L | oracle | forcing.py | identical patch and set |
  | --- | --- | --- | --- |
  | 6 | stuck, \|K\| = 20, 1 step | same | yes |
  | 7 | deletion, \|K\| = 31, \|S\| = 10, 4 steps | same | yes |
  | 8 | deletion, \|K\| = 33, \|S\| = 11, 5 steps | same | yes |
  | 9 | deletion, \|K\| = 30, \|S\| = 10, 2 steps | same | yes |

  VALIDATION PASSED (closes at L ≤ 7 in 4 steps, as required).
- Curvature (step 3 of Swanepoel's skeleton, paper Lemma 2.8) not automated; to stay a hand proof.

Open questions:
- ≈ 70% of the pair verdicts come from the floating branch-and-bound (margin 1e-9). A rigorous
  version needs exact certificates (most are covered by the projection arguments of Lemma 3.2).
- The oracle ignores (3.6) (it uses only θ ≥ 0, Σ < π/3); harmless now (no `unk`), but the
  constraint must be passed in once unknown points (s_h, r_{h+1}, forced points) are positioned.
- Off-lattice forcing: in non-flat cases the forced neighbours are not lattice points; slot rule
  and window of the flat model do not carry over. Needs a degree-based slot count (from `facts`).
- The case split (2^8 z/p patterns) is coarse but complete; many cases may be equivalent for the
  argument (only θ's near the break and near t_4..t_6 matter in the paper).

## 2026-12-03: sub-step 1b (deletion check and equality forcing on the 640 cases)

Done:
- `src/strip.py`: the facts are now machine-readable (p_{-1}: neighbours {p_0, q_0} plus at most 2;
  Lemma 3.5: `extra_le`/`besides`; default degree ≤ 6). Cases regenerated, verdicts unchanged.
- `src/case_check.py check`: degree facts only. N(S) bound = named neighbours (positioned or of
  unknown position: r_1, s_7, U9a/b, s_h, r_{h+1}, p_{-1}) counted once + free slots per vertex
  (exact lists for p_0..p_9 and q_1..q_7; 6 − known for the rest; Lemma 3.5 for t's). Treating
  distinct names as distinct vertices can only over-count, so this is safe. Deletion uses any
  size (6·UB ≤ 17|S|); expansion uses |T| ≤ 6. p_{-1} is allowed in S (Lemma 3.1).
  → `results/1b_check.jsonl` (75 s).
- `src/case_check.py force`: adds exact angular gaps from the oracle directions w^a E_c (gap 60k
  within one class: ≤ k−1 extras, positions forced when full; across a positive turn: k−2 or
  k−1, positions free; a blocked candidate in an exact gap lowers the bound by one, as in Lemma 4.5)
  and de Groot's equality forcing (tight T, |T| ≤ 6, saturated members get their positions;
  exact lists whose unknown names fill every gap are saturated without T). A forced point adjacent
  to a list vertex takes one of its unknown names (this re-derives b = r4, u = s7).
  → `results/1b_forcing.jsonl`, one certificate per closed case (steps with forced points + deletable set).
  Full run 2 min 49 s.
- Soundness guard: a forced point with an undecided (`unk`) relation to any vertex is not added
  (it might coincide with that vertex). A first run without this guard closed all 640 cases,
  but 8 of its 12 forced runs relied on `unk` relations. It is discarded. The final run has
  0 `unk` relations and 0 contradiction-type closures. Every closed case closes by a deletable set.
- Numerics: in every forced certificate, the points of the deletion set are pairwise > 1 apart at 50
  random admissible turn vectors (min 1.208) (`src/recheck_forced.py`, `results/1b_recheck.log`).

Results (closed = deletion set with 6|N(S)| ≤ 17|S|):

| type | cases | close without forcing | close with forcing | open |
| --- | --- | --- | --- | --- |
| no-break | 256 | 256 | 0 | 0 |
| h = 1 | 128 | 124 | 4 | 0 |
| h = 2 | 128 | 124 | 2 | 2 |
| h = 3 | 128 | 124 | 0 | 4 |

- Degree facts alone leave exactly θ_{h+2} = … = θ_7 = 0 (θ_1, θ_8 free) open: 4 per h. This
  agrees with and strengthens Lemma 4.2 (the paper forces only θ_5 = θ_6 = θ_7 = 0).
- No-break: all 256 close at once by deletion, e.g. flat: S = {p0,p3,p6,p9,q1,q4,q7,t2,t5},
  |N(S)| ≤ 25. This confirms the no-break consequence of Lemma 3.6 (t_1..t_6 all defined).
  It does not confirm the full lemma (only t_1, t_2, t_3 defined, i.e. h ∈ {4,5,6}); those were not modelled.
- Forced closures: h1 ×4 (2-3 steps, |S| = 9-10), h2 zzpzzzzz, pzpzzzzz (4 steps).
- Open, fewest positive turns first: h2: zzpzzzzp, pzpzzzzp; h3: zzzpzzzz, pzzpzzzz, zzzpzzzp, pzzpzzzp.
  In all of them, forcing ended because forced points were skipped as undecided:
  - tangency: the point forced at t6 vs q8 when θ_8 > 0 (also at t1 vs q0 when θ_1 > 0). The
    distance → 1 as the positive turn → 0, so the float branch-and-bound cannot prove "> 1";
  - h3 zzzpzzzz: the point forced at t2 vs q4, t4. Probably undecided because the oracle ignores
    (3.6), which here gives θ_4 ≥ π/6 (not yet verified).

Open questions:
- Two oracle extensions should close the 6 cases, as the paper's Lemmas 4.3-4.9 do:
  (a) pass the case's linear constraints ((3.6)) into `geom.bnb` (prune boxes);
  (b) a tangency rule: if |D| = 1 at the corner where the positive turns are 0, and ∂|D|²/∂θ > 0 on a
  neighbourhood of that corner (interval bound), then |D| > 1 near the corner; branch-and-bound
  covers the rest. Also a finer verdict "not same" (|D| bounded away from 0) would let undecided-but-distinct
  points be added safely.
- Certificates are checked by the same code that found them; an independent checker
  (and exact, non-float separation for the pairs in each S) is still needed.
