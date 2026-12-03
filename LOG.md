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

## 2026-12-03: sub-step 1c (turn constraints and tangency in the oracle; the 6 open cases)

Done:
- `src/geom.py`: `Turns(states, cons)` maps the case's linear constraints (θ-coefficients ≥ rhs,
  e.g. (3.6)) to class variables; `bnb` prunes every box with no admissible point (greedy LP: max of
  a·x subject to the box, the other turns in [0,1] and Σ ≤ 1). The cached signature includes the
  constraints. Pre-1c copy of geom.py kept in the session scratchpad only.
- `src/tangent.py` (sympy 1.14, mpmath 1.3; installed for this step): rigorous sign proof for
  tangent pairs. F(x) = |D|² − 1 is built exactly (Q(√3) coefficients, cos/sin of (π/3)·partial
  sums of the class turns), and F(0) = 0 is checked symbolically. Near the corner, N = [0, 1/16]^k:
  F = Σ x_j g_j with g_j(x) = ∫₀¹ ∂_jF(tx) dt, and g_j ≥ min_N ∂_jF > 0. Off N, interval bounds of F
  cover the rest of [0,1]^k. Boxes are dropped only by an exact rational admissibility test. Intervals are
  mpmath.iv (80 bits, outward rounding) over the sympy tree. Hooked into `classify` as
  `geom.TANGENT` (flag `tangent`); verdicts and proofs are stored in the certificates.
  Tests: hand example u − q8 = i√3 − ωE: F = √3 sin θ − 3 cos θ + 3 = 4√3 sin(θ/2) cos(θ/2 − π/3)
  → sep; 1 + ω⁴E → overlap; a non-tangent pair → no answer; a 2-variable pair → sep.
- `src/run_open.py`: reruns the six cases. Outputs: `results/1c_cons_only.jsonl`,
  `results/1c_cons_only_rest.{jsonl,log}` (constraints only), `results/1c_forcing.{jsonl,log}` (both).

Results:
- (3.6) alone closes h3 zzzpzzzz: 7 forcing steps, |S| = 11, |N(S)| ≤ 31 (same size and bound as the paper's
  Lemma 4.9). Constraints alone also close h2 zzpzzzzp, pzpzzzzp and h3 zzzpzzzp, by forcing
  around the skipped tangent point.
- Constraints + tangency (`results/1c_forcing.jsonl`):

  | case | status | steps | deletion set | tangent pairs proved |
  | --- | --- | --- | --- | --- |
  | h2 zzpzzzzp | closed | 3 | {f4,f6,p0,p2,p5,p8,q3,q6,t4}, 6·25 ≤ 17·9 | slot at t6 vs q8 |
  | h2 pzpzzzzp | closed | 3 | {f4,f6,p0,p3,p6,q1,q4,q7,t5}, 6·25 ≤ 17·9 | slot at t6 vs q8 |
  | h3 zzzpzzzz | closed | 7 | 11 vertices, 6·31 ≤ 17·11 | none |
  | h3 zzzpzzzp | closed | 6 | 10 vertices, 6·28 ≤ 17·10 | slot at t6 vs q8 |
  | h3 pzzpzzzz | open | 11 | none | slot at t1 vs q0 |
  | h3 pzzpzzzp | open | 11 | none | t1 vs q0, t6 vs q8 |

  Every tangent pair has F = √3 sin(πx/3) − 3 cos(πx/3) + 3, gradient ≥ 1.81 on N, and F ≥ 0.1197 off N.
  Numerics: the 4 new certificates' sets are pairwise ≥ 1.414 apart at 2000 random admissible turns.
- Still open: h3 pzzpzzzz, pzzpzzzp. The one undecided pair is the slot b = p4 + (−1 + 2ω)E (t4's
  direction π, the paper's b = r4) against the point s3 that forcing at t2 had placed earlier:
  D = (1 − 2ω)(E₁ − E₂), so |D| = 2√3 sin(πθ₄/6). With (3.6) (θ₃ = θ₅ = 0 here) θ₄ ∈ [1/2, 1),
  so |D| ∈ [0.897, √3): adjacent at one value of θ₄, separated above it, and below it the region is infeasible
  (two vertices closer than 1). No oracle can decide it. The guard refuses b because it might coincide with s3.
  Then a and b, and everything the paper forces from them, are missing.
- The paper closes these cases with no reference to s3's position: Lemmas 4.3/4.4 force x, y, u, v;
  Lemma 4.7: T = {p5,p8,q6,t4,y,u} is tight and forces a, b (at t4) and c, d (at y), with b = r4, u = s7;
  Lemma 4.8 forces e, f, g at a; Lemma 4.9: S = {p0,p2,p6,p9,q3,q4,q7,t5,a,v,d}, 6·31 < 17·11.
  It counts r3, s3 only as names (s3 ≠ r4 by the break), valid for all θ₁, θ₈. Our run instead
  forced t1/t2's neighbourhood first, which positioned s3 and blocked b. The gap is in our guard
  (too strict) and in the order of forcing, not in the mathematics.

Open questions:
- Verdicts in pruned boxes are still float branch-and-bound (margin 1e-9); only the tangent pairs are rigorous.
- Sound relaxation of the guard: a point whose undecided partners are provably at distance
  bounded away from 0 (|D|² ≥ 1/2 by interval bound) cannot coincide with them. It can be added
  with those pairs treated as maybe-adjacent (conflict in S, not a sure neighbour), which the
  counting already handles conservatively.

## 2026-12-03: sub-step 1d (finish m = 6) and Milestone 2 first pass (m = 5)

### 1d
- Relaxed guard (`case_check.add_point`): a forced point with undecided partners is added if
  each partner is provably bounded away, i.e. |D|² ≥ 1/2 on the admissible set. This is proved by
  `tangent.bounded_below` with mpmath intervals and exact rational box admissibility. The pair is then
  "maybe adjacent": it may not be used together in S, and it is not a sure neighbour (it sits in the free slots).
- Penny constraints: every maybe-adjacent pair gives |D| ≥ 1 (two placed vertices). They are kept in
  `Turns.penny` and prune boxes in `geom.bnb` (float) and in `tangent.prove`/`bounded_below`
  (interval upper bound < 1). Only constraints whose turn variables are among those of the pair being
  decided are used; ignoring the rest is sound. When a constraint is added, all undecided relations are
  recomputed. A relation that becomes `overlap` would close the case.
- Forcing no longer stops when every point of a chosen tight set was skipped: skipped positions are
  excluded and the search continues.
- Rerun (`results/1d_forcing.{jsonl,log}`):
  - h3 pzzpzzzz closed, 8 steps, |S| = 11, 6·31 ≤ 17·11;
  - h3 pzzpzzzp closed, 11 steps, |S| = 10, 6·28 ≤ 17·10.
  Each needed one maybe-adjacent pair (b = r4 vs s3, |D|² ≥ 0.619 proved). The resulting penny
  constraint is the paper's θ₄-range condition 2√3 sin(πθ₄/6) ≥ 1. Numerics: the sets are pairwise
  ≥ 1.457 apart at 1000 admissible samples (samples violating the penny constraint are rejected).
- **m = 6: 640/640 cases close** (no-break 256, h1 128, h2 128, h3 128). Certificates: 628 cases in
  `results/1b_forcing.jsonl` (no forcing), 4 in `results/1c_forcing.jsonl`, 2 in `results/1d_forcing.jsonl`.
- **Rigor status (decision): m = 6 verdicts are float-based** (branch-and-bound with margin 1e-9).
  Only the tangent pairs and the guard bounds are interval-rigorous. No exact certificates will be
  produced for m = 6; full rigor is reserved for m = 5, if it closes.

### Milestone 2, first pass (m = 5, c = 5/19, deletion: 5|N(S)| ≤ 14|S|, expansion |T| ≤ 5)
- `src/strip.py` generalised: `python strip.py 7 5` writes `cases/m5/` (L = 7: p0..p7, q0..q6,
  t1..t4). Breaks h ∈ {1,2,3,4} plus no-break (de Groot's Lemma 3.6 is specific to m = 6, so no
  restriction). Pair checks: 0 problems, 0 undecided.
- Structural facts carried over, with their m = 5 status:
  - Lemma 3.3 (q_i has exactly two further neighbours, 1 ≤ i ≤ L−2): its set S_i has size
    ⌈(i+1)/2⌉ + 2 (odd i) or i/2 + 3 (even i), so it is ≤ 5 for i ≤ 5. It holds for m = 5.
  - Lemmas 3.1, 3.4, 3.5, 3.8, 3.9 (one break, (3.6)): geometric, independent of m.
  - **Assumed, to be proved by hand:** the curvature step gives, for m = 5, an anchored run
    p0..p7 (deg p0 = 3, deg p1..p7 = 4, triangular edges, total turn < π/3), as Lemma 2.8 does for m = 6.
- `src/run_cases.py M check|force STEM [--general G] [--tangent]`: generic runner with ASCII pictures.
- Results (`results/2_check_m5.jsonl`; `results/2_forcing_m5.{jsonl,log}`; open-case pictures in
  `results/2_forcing_m5_open.txt`). Forcing used equality forcing, the larger-set lever up to size 15
  (19 steps used it, sizes 7-10), (3.6), tangency proofs and the relaxed guard. Run time 4 min.

  | type | cases | close, degree facts only | close after forcing | open |
  | --- | --- | --- | --- | --- |
  | no-break | 64 | 60 | 64 | 0 |
  | h1 | 32 | 28 | 32 | 0 |
  | h2 | 32 | 26 | 26 | 6 |
  | h3 | 32 | 26 | 28 | 4 |
  | h4 | 32 | 32 | 32 | 0 |
  | total | 192 | 172 | 182 | 10 |

- Open (fewest positive turns first):
  - h2: zzpzzz, pzpzzz, zzpzpz, zzpzzp, pzpzpz, pzpzzp;
  - h3: zzzpzz, pzzpzz, zzzpzp, pzzpzp.
  Every one stalls the same way: no forcible tight set of any size (best expansion value −1), and
  the best deletion value is −1. So the best set misses 5|N(S)| ≤ 14|S| by one unit of
  14|S| − 5|N(S)|. No skipped points and no undecided relations: the stall is in the forcing rules,
  not in the oracle. The forced patches lie over p1..p6 (pictures in the file).

Open questions:
- Hand proof of the m = 5 strip (curvature + anchoring) is needed before any m = 5 result counts.
- Forcing only places points in exact gaps (one class). The stalls suggest a branching rule:
  for a vertex v of a near-deletable set, either v has fewer further neighbours than counted (the
  deletion count drops) or all its slots are filled (positions forced in exact gaps).
