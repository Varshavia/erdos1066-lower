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
  constraints. Pre-1c copy of geom.py was kept locally only (not in the repository).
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

## 2026-12-03: sub-step 2b (branching on m = 5) and the m = 5 strip assumption

### Correction to the 2a entry
"Best deletion value −1" in the 2a stalls is the trivial set {p0} (deg 3: 14·1 − 5·3 = −1).
It is not a near-deletable set with free slots. The nearest sets that contain a vertex with free slots
(all of them in exact gaps) have value −6: they need two fewer counted neighbours, not one.
So a single (A)/(B) split cannot close them.

### B. Strip assumption for m = 5: settled by Swanepoel's Theorem 4
Source: Swanepoel, "Independence numbers of planar contact graphs", DCG 28 (2002) 649-670
(`Proof_Files/Sw02.pdf` in Tomodovodoo/Erdosproblems). Section 3 fixes "an integer m ≥ 5" and c = m/(4m−1).
- Theorem 4 (end of Section 3, quoted from the text): "Let m ≥ 5 and let G be a minimum distance
  graph G on n points in a nonrectilinear normed plane with an arbitrary Brass measure. If G is a
  smallest counterexample to α(G) ≥ (m/(4m − 1))n, then G is planar two-connected and there is a
  consecutive sequence p0, p1, ..., p_{2m−3} of vertices on the boundary polygon such that
  1. the total turn θ1 + ··· + θ_{2m−3} < π/3,
  2. deg(p0) = 3 and deg(pi) = 4 (i = 1, ..., 2m − 3),
  3. pi and pi+1 have a unique common neighbour qi (i = 0, ..., 2m − 4),
  4. each qi (i = 2, ..., 2m−5) has exactly two neighbours not in {qi−1, qi+1, pi, pi+1}, [ri, si]
  5. if si = ri+1 for each i = a, a+1, a+2 for some a ≥ 1, then a ≥ 2m − 10."
- The Euclidean angle is a Brass measure (Section 4 uses it), so for m = 5 this gives exactly our
  strip p0..p7: deg p0 = 3, deg p1..p7 = 4, triangular edges, θ1 + … + θ7 < π/3. Nothing needs to be redone.
- Also used by the model, with their m = 5 status:
  - Anchoring of p_{−1}: paragraph after the proof of Lemma 5 ("either deg(p−1) = 3, or deg(p−1) = 4 and
    p−1p0 a triangle edge"). General m.
  - q-layer: Lemma 8 states i = 1, ..., 2m−5 (1..5 for m = 5); its set has k ≤ (2m−5)/2 + 3 ≤ m.
    Theorem 4 item 4 says i = 2..2m−5. The model uses Lemma 8's range, which its proof covers.
  - One break: Lemma 10 (Euclidean, general m): s_i = r_{i+1} for all i = 1..2m−6 except at most one,
    with (5) = de Groot's (3.6). For m = 5: h ∈ {1..4} ✓.
  - Item 5 is vacuous for m = 5 (a ≥ 0). That is why de Groot's Lemma 3.6 (h ≤ 3) has no m = 5 analogue.
  - Deletion lemma for sets of any size (de Groot's Lemma 2.1): the proof of Swanepoel's Lemma 1 with |S| = k
    arbitrary gives α(G) ≥ c(n − |S| − |N(S)|) + |S| ≥ cn whenever m|N(S)| ≤ (3m−1)|S|. General m.
- m enters the strip construction only through the anchored-run length 2m − 3 (Lemma 6: k = ⌊D/2⌋ + 1 ≤ m).

### Curvature argument in plain math (to check by hand; m ≥ 5, c = m/(4m−1))
G = smallest counterexample, n points, minimum distance 1, edges = unit pairs.
0. Deletion: no independent S ≠ ∅ with m|N(S)| ≤ (3m−1)|S|, since otherwise
   α(G) ≥ α(G − S − N(S)) + |S| ≥ c(n − |S| − |N(S)|) + |S| ≥ cn. In particular
   |S| ≤ m ⇒ |N(S)| ≥ 3|S|, and min degree ≥ 3.
1. G is planar (crossing unit segments would give two points closer than 1). Max degree is 6
   (neighbours of a vertex are ≥ 60° apart). G is 2-connected (cut-vertex splitting + minimality). So the
   outer boundary is a simple cycle v_0..v_{t−1}, counterclockwise. Let φ_i be the interior angle and θ_i = φ_i − π.
2. Local angle facts: (a) a boundary vertex of degree j has φ ≥ (j − 1)·60°. So degree-4 vertices have
   θ ≥ 0. (b) Quadrilateral lemma (Swanepoel Prop. 4.3 / de Groot 2.4): if abcd is a simple quadrilateral with
   |ab| = |bc| = |cd| = 1 and the other three distances ≥ 1, then ∠b + ∠c ≥ π. Hence a nontriangular
   boundary edge (endpoints without a common neighbour) adds ≥ 60° beyond (a) on its two inner gaps.
3. Angle sum: (t − 2)π = Σφ_i ≥ (π/3)(2d3 + 3d4 + 4d5 + 5d6 + b + B). Here d_j = number of boundary vertices of degree j,
   b = number of nontriangular boundary edges, and B = number of vertex-disjoint "concave" runs (degree-4 runs with
   total turn ≥ π/3, each adding another 60°). With t = Σ d_j this is
       d3 ≥ d5 + 2d6 + b + B + 6.                                                    (*)
4. Runs: an anchored run is a maximal block of consecutive degree-4 boundary vertices, all edges triangular,
   next to a degree-3 vertex (anchor). Defects: N = b + d5 + d6. In each interval between consecutive
   degree-3 boundary vertices choose one anchored run of length ≥ 2m − 3, if there is one. A = number chosen.
   Claim N + A ≥ d3. Key step (Lemma 6): suppose an interval x0 = u, …, x_D = v has no defect and no run of length
   ≥ 2m − 3, except possibly at its very start. Then D ≤ 2m − 2, and S = {x0, x2, x4, …} has k = ⌊D/2⌋ + 1 ≤ m
   vertices. S is independent: a chord would close a cycle violating Σ(4 − deg_H) ≥ 6 (step 3 applied to that
   cycle). And |N(S)| ≤ 3k − 1, since the degrees sum to ≤ 4k − 1 or 4k − 2 and consecutive members share the
   skipped vertex. This contradicts 0, unless the element right after v is a defect. Induction over the
   d3 intervals (Lemma 7) charges every interval to a defect or a chosen run, so N + A ≥ d3.
5. Then N + A ≥ d3 ≥ N + d6 + B + 6 by (*), so A ≥ B + 6 > B. Some chosen run of length ≥ 2m − 3 is not
   concave: its total turn is < π/3. Orient it so that the anchor is on the left and take its first 2m − 3
   vertices as p1..p_{2m−3}, with p0 = the anchor (degree 3). For m = 5: p0..p7.
6. On this strip: q_i = the unique common neighbour of p_i, p_{i+1} (unique by Prop. 5). q_i has exactly two
   further neighbours r_i, s_i (Lemma 8; the set {q_i, p_{i+2}, p_{i−1}, p_{i−3}, …} would otherwise have
   ≤ 3k − 1 neighbours with k ≤ m). Lemma 10 / (3.6): at most one break.

### A. Branching (`case_check.branch_tree`, `run_cases.py ... --branch 3`)
- Split on a vertex v of an independent set S. nb(v) = sure + named + counted free slots, an upper bound on deg(v):
  - (A) deg(v) ≤ nb(v) − 1: at least one counted free slot of v is empty, so |N(S)| ≤ UB(S) − 1. If S is then
    deletable the branch closes. Otherwise the fact is kept as a degree cap (`Model.degcap`) and the branch is
    propagated and split again. The cap also yields a contradiction if v later gets more sure neighbours.
  - (B) deg(v) = nb(v): all counted free slots are filled.
  The split is exhaustive. v is chosen with |named(v)| + free(v) = gapcap(v), so in (B) every angular gap is full.
- **Positions in (B):** only exact gaps are positioned. Both bounding sure neighbours of the gap have unit
  vectors in one class c, so the gap is exactly 60k° for every admissible turn vector, and its k − 1 further
  neighbours, pairwise ≥ 60° apart, must lie at v + ω^{a1+j}E_c. That is one exact point per slot (exact class
  arithmetic, no float). Slots in all other gaps stay free unknowns. This is stated in the code docstring.
- Candidates: S with deletion value 14|S| − 5·UB > −5·(levels left), found by MaxSAT with a hard clause
  "S contains an unused branchable vertex". Depth ≤ 3. At most 5 candidates per node, 150 propagations
  per case, larger-set lever up to size 10. A node closes iff both children close.
- First version (one-unit miss, A closes at once): no candidates at all in any case (see the correction above).
- Final run, 10 parallel processes, 1 s to 1 h 50 min per case (`results/2b_branch_m5.jsonl`, pictures in
  `results/2b_branch_m5_open.txt`, per-case logs in `results/2b_parts/`). **0 of 10 close.**

  | case | root candidates (v: value) | deepest open path | stall at the deepest node |
  | --- | --- | --- | --- |
  | h2 zzpzzz | t3 −6, f2 −6, q6 −6, f3 −7, f4 −7 | t3:A → f2:A → f19:B (depth 3) | no forcible tight set |
  | h2 pzpzzz | t3 −6, q6 −6, f1 −6, f2 −7, f3 −7 | t3:A → f1:A → f27:B (3) | no forcible tight set |
  | h2 zzpzpz | t1 −7, f1 −8, q6 −10, q0 −12 | t1:A → f1:A (2) | no forcible tight set |
  | h2 zzpzzp | f6 −6, f3 −6, f7 −7, f8 −7, f1 −8 | f6:A → f3:A → f32:B (3) | no forcible tight set |
  | h2 pzpzpz | t1 −7, q6 −10 | q6:A → t1:A (2) | no forcible set at all |
  | h2 pzpzzp | f4 −6, f2 −6, f7 −7, f6 −7, t1 −8 | f4:A → f2:A → f31:B (3) | no forcible tight set |
  | h3 zzzpzz | f1 −6, f8 −6, f2 −6, f10 −6, f7 −7 | f8:A → f1:A → f35:B (3) | no forcible tight set |
  | h3 pzzpzz | f12 −6, f7 −6, f1 −6, f8 −7, f10 −7 | f12:A → f7:A (2) | no forcible tight set |
  | h3 zzzpzp | f1 −6, f9 −6, f8 −6, f7 −7, f10 −7 | f8:A → f1:A → f33:B (3) | no forcible tight set |
  | h3 pzzpzp | f11 −6, f6 −6, f8 −7, f9 −7, f7 −7 | f11:A → f6:A (2) | no forcible tight set |

  Typical pattern: two (A) caps close the corresponding S, but the (B) sibling at depth 2 or 3 positions a ring of
  points and then stalls again with no tight set. The (B) side keeps growing the lattice patch without ever
  creating a deletable or tight set. The deepest nodes report best deletion value −1, the value of {p0}
  (not checked whether other sets also reach −1).

Open questions:
- Is the stall structural? The forced patches are pieces of a triangular lattice above the strip.
  Inside a lattice the ratio |N(S)|/|S| of large independent sets tends to 2 < 14/5, so a large enough
  patch is always deletable. The question is whether the forcing can ever reach such a patch, or whether there
  is a locally consistent configuration (a penny packing around the strip in which every independent S near
  the strip has 5|N(S)| > 14|S|) that defeats any argument confined to a neighbourhood of the strip.

## 2026-12-03: sub-step 2c, obstruction test for the 10 open m = 5 cases

Goal: decide whether the 2b stall is a real obstruction. Is there a locally consistent picture around the
strip in which no independent S near the strip is deletable (5|N(S)| ≤ 14|S|)?

### Method (`src/obstruction.py CASE R...`)
- **Fill.** Place the case's strip p0..p7, q0..q6 and its t_i for a concrete turn vector. Each straight piece of
  the strip (edge class) carries its own triangular lattice on the interior side; class 0 also gets the apex p−1
  left of q0. Every lattice point within Euclidean distance R + 2 is offered to the class of its nearest
  strip edge. Points are kept greedily, nearest to the strip first, if they are at distance ≥ 1 from all
  kept points. Edges are the unit pairs (tolerance 1e-7). Region = graph distance ≤ R from {p0..p7}.
- **Search.** S ranges over vertices at graph distance ≤ R − 2, so every neighbour of S is in the fill.
  - Strip vertices p_i, q_i, t_i are allowed in S.
  - Counting is conservative: N(S) = kept neighbours of S, plus for each v in S the further unit
    neighbours that could fit in v's angular gaps (gap g holds ≤ ⌈g/60°⌉ − 1). The count is capped by the degree
    facts (deg p0 = 3, deg p1..p7 = 4, otherwise 6).
  - A set found is therefore deletable for every completion of the fill, provided S itself is present.
- **Solver.** Exact ILP (HiGHS via scipy.optimize.milp; scipy 1.18.1 installed this session). It maximises
  14|S| − 5·UB(N(S)) with S independent and nonempty. All instances solved to optimality in ≤ 6 s.
  pysat RC2 was tried first and took 484 s at R = 6.
- **Configurations per case.**
  - (i) Full lattice, all turns 0. This is the most favourable fill, but it violates the break (s_h = r_{h+1}).
  - (ii) Break respected: 4 random admissible turn vectors with p-turns > 0, total < 60°, (3.6), and
    |s_h − r_{h+1}| ≥ 1.
- **Validity check of each fill.** Checked: deg p0 ≤ 3, deg p1..p6 = 4, q1..q5 have exactly two further
  neighbours, and no common neighbour of q_h, q_{h+1} other than p_{h+1} (break kept). Samples that fail
  (some q1/q5 get only one further neighbour) are excluded below. 1–4 valid samples per case.
  Not checked: the remaining case facts (p−1 conditions, the "extra ≤ 2" entries).
- R = 4..10 for all 10 cases; R = 11, 12 were also run for h2 pzpzzp and h3 pzzpzp.
  Total compute is about 2 minutes. Results: `results/2c_obstruction.jsonl` (sets with coordinates) and
  `results/2c_obstruction_<case>.log`.

### Results
"found from R" = smallest R at which a deletable S exists; at that R it exists in every valid sample.
Below that R, no valid sample has one. reach = largest graph distance from the strip of a member of S.

| case | full lattice: R=4 | full: found from | break respected: not found at | found from | size, reach | strip part of S |
| --- | --- | --- | --- | --- | --- | --- |
| h3 zzzpzz | not found | R=5 (size 10, reach 3) | R=4,5,6 | R=7 | 9, 5 | p0 p3 q1 t2 |
| h3 zzzpzp | not found | R=5 | R=4,5,6 | R=7 | 9, 5 | p0 p3 q1 t2 |
| h2 zzpzzz | not found | R=5 | R=4,5,6 | R=7 | 16, 5 | p0 p2 p4 p7 q5 t3 |
| h2 pzpzzz | not found | R=5 | R=4,5,6 | R=7 | 16, 5 | p0 p2 p4 p7 q5 t3 |
| h3 pzzpzz | not found | R=5 | R=4..7 | R=8 | 20, 6 | p0 p2 p4 p7 q5 |
| h2 zzpzpz | not found | R=5 | R=4..8 | R=9 | 14, 7 | p0 p3 q1 |
| h2 zzpzzp | not found | R=5 | R=4..8 | R=9 | 14, 7 | p0 p3 q1 |
| h2 pzpzpz | not found | R=5 | R=4..8 | R=9 | 20, 7 | p0 p2 p4 p6 |
| h2 pzpzzp | not found | R=5 | R=4..9 | R=10 | 19, 8 | p7 |
| h3 pzzpzp | not found | R=5 | R=4..9 | R=10 | 19, 8 | p7 |

- **Full lattice, h3 zzzpzz, R = 5.** S = {p0, p3, p6, q1, q4, t2} plus 4 lattice points, written a + bω:
  (−1,2), (5,2), (0,3), (3,3). This is a patch of the √3-sublattice {a − b ≡ 0 mod 3}. |S| = 10, UB = 27,
  14·10 − 5·27 = 5 ≥ 0, reach 3. All 10 cases have the same kind of set at R = 5.
- **Break respected, h3 zzzpzz, R = 7** (θ4 = 50.5°). S = {p0, p3, q1, t2} plus
  (−1,2), (0,3), (−2,4), (1,4), (−1,5): again a √3-sublattice patch, now growing upward over the flat part p0..p3.
  |S| = 9, UB = 25, value 1, reach 5.
- With the break respected, a patch that straddles the break no longer fits the lattice. The deletable
  set has to grow on one flat side of the break, upward, so the radius needed rises to 7–10.

### Verdict
1. **There is a hard radius floor.** Each not-found fill satisfies the checked facts and has all
   distances ≥ 1, so it is a consistent local picture.
   - Within it, no independent S lying within graph distance R − 2 of the strip is deletable, even with
     conservative counting.
   - Hence no argument that only uses deletion or tight sets within that distance (and only the checked facts)
     can close the case. The floor holds already at R = 4 for every case, even in the full lattice.
   - With the break respected, the floor is R = 6 (h3 zzzpzz, h3 zzzpzp, h2 zzpzzz, h2 pzpzzz) up to R = 9
     (h2 pzpzzp, h3 pzzpzp): S would have to reach 5–8 steps from the strip.
   - The 2a/2b forcing positions points only out to about 3 layers (see the 2b pictures). So for any strip-local
     argument of the 1b–2b kind, the stall is a real obstruction, not a search-limit artefact.
2. **Not an obstruction to m = 5 itself, as far as tested.** In every tested fill a deletable √3-sublattice
   patch exists once R is large enough, so none of these fills is a counterexample.
3. **Caveats.**
   - Only greedy lattice fills were tested, with 4 turn samples per case.
   - Some case facts are unchecked.
   - Floats are used (tolerance 1e-7).
   - A sparser fill (missing points, degree-3 interior vertices) could need a larger radius or have no
     deletable set at all. This was not tested.
   - "Not found" is a certificate only for the specific fill.

Open question: is there an adversarial sub-fill (a subset of lattice positions, min degree ≥ 3, case facts)
with no deletable set at any radius? That would be a genuine local counterexample to the strip method at m = 5.

## 2026-12-03: sub-step 2d, adversarial sub-fill search on h3 zzzpzz (θ4 = 50.5°)

**Limitation (applies to everything below): the model is LATTICE-ONLY.** Every non-strip vertex is a point
of one edge-class lattice. Off-lattice points (in particular at the break p4, where the two lattices meet
along a fault) are not modelled. Candidates are only on the interior side of the strip polyline; its lines
are extended beyond p0 and p7, so nothing lies below the extended lines.

### Method (`src/adversary.py CASE THETA R... [--clean] [--time T]`)
- **Variables:** z_x ∈ {0,1} for every lattice position at Euclidean distance ≤ R from the strip, from
  both class lattices within a band of 1 around the fault. Strip points are fixed present.
  Points closer than 1 exclude each other; edges are unit distances.
- **Case facts:**
  - deg p0 = 3 (exactly one p−1).
  - p−1: deg ≤ 4; deg 4 only if p−1 ~ q0; ≤ 2 neighbours besides p0, q0; not adjacent to p_j, q_j, t_j (j ≥ 1).
  - deg p1..p6 = 4, and these are exactly the strip neighbours.
  - deg p7 = 4.
  - q1..q5 have exactly two neighbours outside {p_i, p_{i+1}, q_{i−1}, q_{i+1}}.
  - q3, q4 have no common neighbour besides p4 (s3 ≠ r4).
  - Min degree ≥ 3 at distance ≤ R − 2.
- **Deletion cuts (lazy):**
  - The proposed cut "not all of S present" is unsound, because more neighbours can make S non-deletable.
  - Used instead: all of S present ⇒ Σ_{u∈Γ(S)} z_u ≥ ⌊14|S|/5⌋ + 1, written in linear form.
  - Independent pairs at distance < 2 are added upfront.
  - Separation is an exact ILP (HiGHS) for the smallest independent S with 14|S| − 5|N(S)| ≥ 0, at distance ≤ R − 2,
    strip vertices included; up to 10 sets per round. The master prefers dense fills.
  - A first version, with max-value separation and objective 0, did not converge: large S and weak cuts, 196 rounds at R = 6.
- **Survivor recheck:** a second, independent ILP (max of 14|S| − 5|N(S)|, gap 0), plus distance, degree and
  min-degree checks.

### Strict lattice-only model: infeasible at R = 6
- Infeasible after 3 rounds (20 cuts, < 1 min). Monotone in R, since the constraints at R = 6 are a subset
  of those at R ≥ 6. So no strict lattice-only fill survives at any R ≥ 6.
- **This is an artefact.** Every blocking set is a near-deletable strip core plus one low-degree vertex.
  Example: {p0, p2, p4} has |N| = 9 and value −3, so any degree-3 vertex sharing a neighbour with it closes it,
  e.g. {p0, p2, p4, x126}: |N| = 11, value 1. The low-degree vertices are either
  - on the fault next to p4 (x126 and x56: degree 3, at 1.7 and 2.6 from p4), or
  - boundary vertices on the extended line left of p0 (x21, x28).
  Both come from the model: off-lattice points or points below the extended line would raise their degree.

### Clean variant (`--clean`)
- Only "clean" vertices may enter S or get the min-degree rule. A vertex is clean if each of its six own-lattice
  unit positions is modelled or truly excluded (closer than 1 to a strip point, or below an actual strip edge),
  and no other-lattice position lies within distance 2. p0..p7 are always clean (exact degree facts).
- p−1, U7a, U7b, s3 and r4 get virtual off-lattice stand-ins, each adjacent only to its anchor. This can only
  overcount N(S), so cuts stay valid.

| R | positions | clean inside | result | rounds | cuts | time |
| --- | --- | --- | --- | --- | --- | --- |
| 6 | 195 | 30 | survivor (exact max value −1, i.e. only {p0}-type sets) | 1 | 0 | < 1 s |
| 8 | 324 | 54 | survivor (recheck: no violations, max value −1, optimal) | 1 | 0 | < 1 s |
| 10 | 460 | 97 | survivor (recheck: no violations, max value −1, optimal) | 1 | 0 | 1 s |
| 12 | 618 | 146 | open at the time box: deletable sets of size 15–20 (value 0..3) in every round | 5 | 47 | 8 min (≈ 100 s per separation) |

- Survivors are in `results/2d_survivor_m5-h3-zzzpzz_R{6,8,10}_th50p5_clean.{json,svg}`; the SVG shows
  strip in red, clean points in blue, others in grey.
- Logs: `results/2d_adversary_clean_R*.log`, `results/2d_adversary.jsonl`.
- **The survivors are weak.** They are the first, densest fill, and they survive only because the clean region is
  small. At R = 12 the same kind of dense fill has deletable sets of 15–20 clean vertices.
- Trend: the smallest survivor R is not meaningful. Survival up to R = 10 reflects the clean region, not the
  configuration. At R = 12 the search had not converged, with separation the bottleneck.

### Verdict so far
- The strict lattice-only model is infeasible, but only because of fault and boundary artefacts.
- The clean model survives as long as too few vertices are clean (R ≤ 10).
- Neither settles whether a genuine local counterexample exists.
- What decides it is the region next to the break: the blocking sets need low-degree vertices there,
  and only an off-lattice model of the fault can say whether such vertices are forced.

## 2026-12-03: sub-step 2e, off-lattice break region of h3 zzzpzz (time box 60 min)

### Question 2 answered: YES, x126 and x56 can have degree ≥ 4 (rigorous witness)
- `src/witness.py` gives a lattice configuration at θ4 = 50.5° = 101π/360, R = 6, satisfying:
  - all case facts;
  - penny distances and minimum degree ≥ 3 inside;
  - the upfront pair cuts;
  - deg x126 (= r4) = 4 and deg x56 = 4.
- **Exactness:** every point is p_start(c) + (a + bω)E_c with integers a, b, and edges are lattice-unit pairs.
  All other pairs are proved > 1 with mpmath intervals at 120 bits; no pair was left unproved.
- Verified: deg p0 = 3, deg p1..p7 = 4, q1..q5 have exactly two extra neighbours, no inner vertex has degree < 3.
- The lazy deletion cuts are not imposed, and this fill does have a deletable set ({p0, p2, p4, x114, x126}).
  So it is not a counterexample; it only shows the degree claim was wrong.
- Files: `results/2e_witness_th50p5.json` (exact lattice coordinates) and `.svg` (picture).
- In the strict lattice model without cuts, deg ≥ 4 for x126 and x56 together is feasible at θ4 = 50.5°.
  At θ4 = 40° it is infeasible. At θ4 = 33° the model is infeasible even without cuts, because the lattice
  positions of s3 and r4 collide (a lattice artefact).
- Consequence: item 3 (re-running R = 6 with "deg < 4" as a proved fact) does not apply. My 2d diagnosis
  ("the infeasibility rests on low-degree fault vertices") was too simple and is corrected here.

### What the strict R = 6 infeasibility actually rests on
`src/iis.py` runs a deletion filter over the lazy cuts: drop each cut and keep the drop if the model stays
infeasible. Results are in `results/2e_iis_th*.json`.
- **θ4 = 50.5°:** 20 cuts shrink to 2.
  - {q0, p2, q3, t1, x35}, with x35 = p−1 at 180°.
  - {p1, q2, x36, x42, x55}, with x36 = p−1 at 120° and x55 = lattice s3.
  - Since exactly one of x35, x36 is present, the core rests on p−1 restricted to two lattice positions
    and on s3 at its lattice spot.
- **θ4 = 40°:** 20 cuts shrink to 2, both genuine deletion-lemma requirements at the break vertices.
  - S_A = {p0, q1, p3, s3}: |N| ≥ 12, so s3 needs ≥ 3 neighbours outside
    N_A = {p−1, p1, q0, p2, q2, r1, t1, p4, q3}.
  - S_B = {p0, p2, q3, p5, r4}: |N| ≥ 15, so r4 needs ≥ 3 neighbours outside
    N_B = {p−1, p1, q0, p3, q1, q2, p4, q4, t2, s3, p6, q5}.

### Off-lattice model of S_A, S_B
- **Continuous model** (`src/breakregion.py`):
  - s3 = q3 + u(φ) and r4 = q4 + u(ψ); s3's and r4's free neighbours are s3 + u(α_i) and r4 + u(β_j).
  - Options: s3 ~ t2 (exact 60°) and r4 ~ t4 (exact 60°).
  - Penny constraints: strictly > 1 to strip points whose neighbour lists are closed (p_i, q1..q5); ≥ 1 to
    t_i, q0, q6 and between free points.
  - Search: maximise the minimum slack by differential evolution.
  - Results:

    | θ4 | 30.5 | 34 | 38 | 40 | 42 | 45 | 48 | 50.5 | 55 | 59.9 |
    | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
    | slack | −0.109 | −0.079 | −0.046 | −0.029 | −0.013 | +0.012 | +0.036 | +0.056 | +0.091 | +0.129 |

    The slack is roughly linear in θ4 and crosses zero at about 43.5°. The best layout always uses s3 ~ t2 and r4 ~ t4.
  - This is heuristic, and it does not allow shared neighbours of s3 and r4, or s3 ~ r4.
    **A negative slack is not a proof.**
- **Decoupled capacity relaxation** (`src/breakcap.py`):
  - It counts unit-neighbour capacity in the free arcs around s3 and around r4, with obstacles from strip
    points and from each other, plus the s3 ~ r4 option.
  - It drops the constraints between the two groups of free neighbours.
  - It is FEASIBLE at θ4 = 40° and 50.5°.
  - So below about 43.5° the obstruction, if real, comes from s3's and r4's free neighbours crowding each
    other in the wedge above p4. Only a coupled analysis, including shared neighbours, can decide it.

### Status for h3 zzzpzz
- Nothing new is proved.
- **Numerically:** for θ4 ≳ 43.5° the break vertices can meet S_A and S_B.
- **Undecided:** for θ4 ∈ [30°, 43.5°] the uncoupled search fails, but the relaxation succeeds.
- **What would close part of the case:** a rigorous "no" for θ4 ∈ [30°, θ*], from an interval
  branch-and-bound over (θ4, φ, ψ, α, β) that includes the shared-neighbour options.

`docs/SUMMARY.md` started (2 pages: m = 6, m = 5, open question, caveats).

## 2026-12-03: sub-step 2f, certified break-region analysis for h3 zzzpzz, and a strategy for the 10 open m = 5 cases

### Part 1: results (interval-certified; positions continuous, shared neighbours and s3 ~ r4 allowed)
1. **Break lemma: certified infeasible for θ4 ∈ [30°, 33.5573°]** (`src/breakbnb.py`, `results/2f_breakbnb.log`).
   - What must hold:
     - s3 ~ q3, with s3 at distance > 1 from p3, p4, q2, q4 (closed neighbour lists) and ≥ 1 from t2;
     - r4 ~ q4, with r4 at distance > 1 from p4, p5, q5, q3 and ≥ 1 from t4;
     - |s3 − r4| ≥ 1, since the break means s3 ≠ r4.
   - These cannot all hold. A 3-D interval B&B over (θ4, φ, ψ), with φ, ψ over the full circle, discards every box:
     749 boxes for [30, 33.55], 471 for [33.55, 33.557], 597 for [33.557, 33.5573].
   - Closed form: the largest possible |s3 − r4| is at the lattice spots, where |s3 − r4|² = 12 sin²(θ4/2).
     That is < 1 iff θ4 < θ* = 2·arcsin(1/(2√3)) = 33.5573°.
   - No deletion lemma is used. It is a sharpening of (3.6), which only gives θ4 ≥ 30° here.
   - The same local geometry occurs in **all 10 open cases**: in each, the break turn θ_{h+1} has θ_h = θ_{h+2} = 0,
     and all the points involved are fixed by those three turns. So θ_{h+1} ≥ θ* holds in all 10,
     and the other positive turns sum to < 26.44°. The B&B was run only for h3 zzzpzz; for the other nine this is
     the same configuration up to translation, but not re-run.
2. **Feasible side: certified configurations for θ4 ∈ [33.5578°, 60°]** (`src/breakverify.py`,
   `results/2f_breakverify.jsonl`, `2f_verify_gap.log`).
   - Layout: s3 = q3 + ω (so s3 ~ t2) and r4 = q4 + ω²E (so r4 ~ t4).
   - c is a common neighbour of s3 and r4 (apex of the two unit circles); a0 = s3 + u(α) and b0 = r4 + u(β),
     with α, β fixed per θ-interval.
   - Designated edges are exact by construction. Every other pair is proved > 1 over the whole θ-interval
     (mpmath intervals), on intervals of width 0.0004°–2°.
   - So s3 has t2, c, a0 outside N_A, and r4 has t4, c, b0 outside N_B: **S_A and S_B are not deletable** there.
   - The shared neighbour is essential. Without sharing, the 2e search failed below about 43.5°.
3. Unresolved window: (33.5573°, 33.5578°), width 0.0005°, at the threshold where |s3 − r4| → 1.
4. **Closed for h3 zzzpzz:** θ4 < θ* (and hence the sub-case 30° ≤ θ4 < 33.5573°).
   - This is rigorous given the case facts (which are themselves float-based where they come from the oracle,
     but the facts used here, the closed neighbour lists and Lemma 8, are structural).
   - **Remains:** θ4 ∈ [33.5573°, 60°). There the 2-cut core of 2d/2e is satisfiable, so h3 zzzpzz is still
     open and needs sets that reach further out (2c: R ≥ 7).

### Part 2: strategy for all 10 open cases (analysis only, no new computation)
**What we know.**
- (a) Strip-local forcing stalls at about 3 layers, with no forcible tight set (2a/2b).
- (b) With the break respected, deletable sets appear only 5–8 steps out (2c).
- (c) The break region must be modelled off-lattice. The certified lemma θ_{h+1} ≥ θ* removes its thinnest part.
- (d) Lattice-only adversaries fail for model reasons (2d/2e).

**Proposed method: CEGAR on combinatorial types with certified geometry.**
- **Master:** a combinatorial description of the region within graph distance R of the strip.
  - Which vertices exist; their degrees; which faces are triangles.
  - Positions are free continuous variables, with angular intervals per neighbour.
  - Exact lattice positions are used only where triangles force them (the exact-gap rule).
- **Separation:** an exact ILP for a deletable S with conservative counting (free slots).
- **Cut:** "S present ⇒ |N(S)| ≥ need", over the combinatorial variables.
- **Realisability:** each candidate type is checked by interval B&B on positions, as in `breakbnb.py`.
  An unrealisable type gets a no-good cut.
- **Strengthening first** (cheap, Step 0): add θ_{h+1} ≥ θ* to the turn constraints. Seed the separation with the
  √3-sublattice patches found in 2c, which are the expected certificates.
- **Fallback that changes the target, not the method** (Step 0b, cheap):
  - For any c with 6/23 < c ≤ 5/19, the expansion property |S| ≤ 5 ⇒ |N(S)| ≥ 3|S| still holds,
    since k ≤ c/(4c − 1) < 6.
  - So the m = 5 strip structure should still hold (Swanepoel's proof uses m only through k ≤ m;
    **to be checked by hand, Lemma 10 included**).
  - Meanwhile the deletion condition relaxes to |N|/|S| ≤ (1 − c)/c, up to just under 17/6 instead of 14/5.
  - If the 10 cases close with certificates of ratio < 17/6, we get α(G) ≥ c·n with
    c = min(5/19, min over certificates of |S|/(|S| + |N|)) > 6/23. **That would already improve on de Groot.**
  - Caveat: the 10 forcing-based closures among the 182 must be re-checked, because tightness thresholds change.
    The 172 closures that need no forcing stay valid, since their ratios are ≤ 14/5.

**Per-case needs.** R is the graph radius from 2c at which deletable sets appear, with the break respected
(lattice fills).

| case | R needed | break analysis | expected compute (CEGAR, rough) |
| --- | --- | --- | --- |
| h3 zzzpzz | 7 | θ4 ≥ θ* certified; the core S_A/S_B is satisfiable above θ* | 1–2 sessions |
| h3 zzzpzp | 7 | same lemma (shift-invariant); not re-run | 1–2 sessions |
| h2 zzpzzz | 7 | same, at h = 2 | 1–2 sessions |
| h2 pzpzzz | 7 | same | 1–2 sessions |
| h3 pzzpzz | 8 | same | 2–3 sessions |
| h2 zzpzpz | 9 | same | 2–4 sessions |
| h2 zzpzzp | 9 | same | 2–4 sessions |
| h2 pzpzpz | 9 | same | 2–4 sessions (no forcing at all in 2a) |
| h2 pzpzzp | 10 | same | 3–5 sessions |
| h3 pzzpzp | 10 | same | 3–5 sessions |

Cases that differ only in a far turn (θ1 or θ6) should share most of their search. Per-case cost is not additive.

**Honest estimate.**
- Effort: about 8–15 sessions in total, plus 1 for Step 0/0b.
- **Main risks:**
  1. Combinatorial explosion at R ≥ 9: 2b needed up to 2 h for 30 vertices at depth 3, and R = 9 means about 200 vertices.
  2. A genuine local counterexample (an off-lattice packing with no deletable set at any radius), in which case no
     strip-local method works.
  3. Realisability checks in about 10 dimensions may be slow.
- **Probability:**
  - The CEGAR method closes all 10 at 5/19: about 10–20%.
  - Step 0b (some c > 6/23) closes all 10: unknown; I'd guess about 25–35%, because the relaxed ratio mainly helps
    the large sets the stall needs.
  - Some but not all close: likely (about 50%) for the R = 7 cases.
- **If only some close:** no new bound follows. The result would be conditional ("α ≥ 5n/19 unless G contains a strip
  of the remaining types"), plus computational evidence. The bound for G stays 6/23 unless Step 0b closes all of them
  at some c > 6/23.

**Steps to a rigorous result once all close.**
1. Exact or interval certificates in place of the float oracle verdicts, for all m = 5 cases (182 + 10):
   every "sep", "overlap" and "adj" used, every forced point, every tangency.
2. An independent checker: separate code with exact arithmetic that reads only the certificate files
   (sets S, N(S) with proofs, forced points, branch trees).
3. Hand check of the strip structure for m = 5 (or for the chosen c): Swanepoel Theorem 4, Lemma 8,
   Lemma 10, and the curvature summary in LOG 2b.
4. Write-up: the method, the case tables, the certified break lemma θ_{h+1} ≥ θ*, and the certificate format.

## 2026-12-03: sub-step 2g, Step 0 plus ratio measurement

### 1. Break-turn bound certified for all 10 open cases (`src/step0.py`, `results/2g_step0.jsonl`)
- For each case, the code checks that the case has exactly the local facts the lemma uses (`local_facts_ok`):
  - θ_h = θ_{h+2} = 0 < θ_{h+1};
  - p_h, p_{h+1}, p_{h+2} have degree 4 with lists not containing s_h, r_{h+1};
  - q_{h−1}..q_{h+2} have neighbour lists, s_h only in q_h's and r_{h+1} only in q_{h+1}'s;
  - t_{h−1} and t_{h+1} exist, and s_h ≠ r_{h+1}.
  All 10 pass with no errors.
- The interval B&B (local frame; the same computation as for h3 zzzpzz) on θ_{h+1} ∈ [30°, 33.5573°]:
  **CERTIFIED for all 10** (1373 boxes each).
- Added turn constraint: θ_{h+1} ≥ 0.55928·(π/3) = 33.5568° (rounded down from θ* = 33.5573°).

### 2. Forcing plus branching at 5/19 (5|N| ≤ 14|S|), with the new constraint
- **0/10 close.** The stalls are unchanged: forcing steps and vertex counts are as in 2a, with
  "no forcible tight set" and best deletion value −1.
- Branching (depth 2, budget 40) stops at depth 1. As in 2b, the nearest branchable sets miss by 6
  (two counted neighbours).
- The geometric constraint changes no verdict: the stall is combinatorial.

### 3. Ratio measurement: r = min UB(N(S))/|S| over independent S (Dinkelbach, exact rationals)
**(a) Root forced configuration** (conservative counting; valid for every completion):

| case | r | set attaining it |
| --- | --- | --- |
| h2 pzpzpz | 17/6 = 2.8333 | |S| = 6, UB 17 |
| h2 zzpzpz | 17/6 | |S| = 6, UB 17 |
| h2 pzpzzp | 23/8 = 2.875 | |S| = 8, UB 23 |
| h2 zzpzzp | 23/8 | |S| = 8, UB 23 |
| h2 zzpzzz, h2 pzpzzz | 3 | |S| = 7, UB 21 |
| h3 zzzpzz, pzzpzz, zzzpzp, pzzpzp | 3 | |S| = 10, UB 30 |

- **r_max = 3**, so c = 1/(1 + r_max) = 1/4 < 6/23.
- No case has r < 17/6. The best two sit exactly at 17/6, which is deletable only for c ≤ 6/23.
- **So the forced configurations give no constant above 6/23.**

**(b) Break-respected lattice fills from 2c** (`src/ratio_fill.py`, `results/2g_ratio_fill.jsonl`).
Values are the max over valid θ samples, i.e. the adversary's choice of θ, of the min ratio:

| case | R = 6 | R = 8 | R = 10 |
| --- | --- | --- | --- |
| h3 zzzpzz | 17/6 | 41/15 = 2.733 | 53/20 = 2.65 |
| h3 zzzpzp | 17/6 | 41/15 | 53/20 |
| h2 zzpzzz | 31/11 = 2.818 | 27/10 | 13/5 |
| h2 pzpzzz | 31/11 | 62/23 = 2.696 | 44/17 = 2.588 |
| h3 pzzpzz | 29/10 | 11/4 | 79/30 = 2.633 |
| h2 zzpzpz | 3 | 17/6 | 71/26 = 2.731 |
| h2 zzpzzp | 3 | 17/6 | 52/19 = 2.737 |
| h2 pzpzpz | 3 | 23/8 | 71/26 |
| h2 pzpzzp | 3 | 3 | 53/19 = 2.790 |
| h3 pzzpzp | 3 | 3 | 53/19 |

- r_max is 3 at R = 6 and R = 8, and 53/19 = 2.79 < 14/5 at R = 10.
- **In lattice fills, an intermediate constant gains nothing over 5/19.** The ratio crosses 17/6 and 14/5 within
  the same 1–2 radius steps (R = 8 to 10 for the worst cases), so a looser threshold saves at most about one ring.
- The ratio falls steadily with R (√3-sublattice patches, tending to 2), so radius is what matters, not the threshold.

### 4. Hand check: Swanepoel's Lemmas 6, 8, 10 for c with (1 − c)/c ∈ [14/5, 17/6)
Source: Swanepoel 2002, Section 3, which fixes "an integer m ≥ 5 … and let c = m/(4m − 1)".
- **c enters only through Lemma 1** ("Any independent subset S ⊆ G of at most k points (k ≤ m) has at least 3k
  neighbours in G − S").
  - Its proof: c(n − 4k + 1) + k = cn + (m − k)/(4m − 1) ≥ cn.
  - For general c this step reads c(n − 4k + 1) + k ≥ cn ⟺ k(4c − 1) ≤ c ⟺ k ≤ c/(4c − 1).
  - For c ∈ (6/23, 5/19], c/(4c − 1) ∈ [5, 6), so **Lemma 1 holds for k ≤ 5 = m**, and for k = 6 it can fail.
  - This is exactly our step "|S| ≤ 5 ⇒ |N(S)| ≥ 3|S|". Equivalently, ⌊ρs⌋ + 1 = 3s for s ≤ 5 when ρ ∈ [14/5, 17/6).
- **Lemma 6** (proof): "There are k := ⌊(i(j+1) − i(j))/2⌋ + 1 of them, with k ≤ m, and together they have at most
  3k − 1 neighbours … together with Lemma 1 gives the required contradiction."
  It uses m only as the arc length 2m − 3 and through Lemma 1 with k ≤ m. With m = 5 it holds for all such c.
- **Lemma 8** (proof): "the ⌊i/2⌋ + 3 =: k points q_i, p_{i+2}, p_{i−2h−1} … have at most 3k − 1 neighbours. Since
  k ≤ (2m − 5)/2 + 3 = m, Lemma 1 will give a contradiction." The same holds with m = 5.
- **Lemma 10:** the proof of (5) and (6) uses only Euclidean angle sums, degree 4 of p_i, and the triangle
  structure (pentagon, quadrilateral and isosceles-triangle angle sums). Neither c nor Lemma 1 appears.
  Independent of c.
- Also c-independent: Lemmas 2 and 3 (min degree uses Lemma 1 with k = 1; the cut-vertex argument uses only
  (1)/(2)), and the curvature lemmas 4 and 5 (Lemma 5 uses c only via Lemma 6).
- Lemma 9 ("by Lemma 1 we must have k > m") is vacuous for m = 5.
- **Conclusion:** Theorem 4 with m = 5 (strip p0..p7, at most one break) holds for every c ∈ (6/23, 5/19],
  and so does the general deletion lemma with ρ = (1 − c)/c. By hand reading; not machine-checked.

### 5. Recheck of the 10 forcing-closed cases
Cases: nb zzzzzz, zzzzzp, pzzzzz, pzzzzp; h1 zpzzzz, zpzzzp, ppzzzz, ppzzzp; h3 zzzppz, pzzppz.
**Partly completed (time box).**
- The run at ρ = 2833/1000 (just below 17/6) printed nothing within about 12 min. It was stopped; an orphaned
  process was found and killed during release preparation.
- The restart at 82/29 was stopped after 7 min. Its output had been held by a pipe buffer; it is in
  `results/2g_recheck.log`.
- **Result:** 7 of the 10 cases (nb zzzzzz, zzzzzp, pzzzzz, pzzzzp; h1 zpzzzz, zpzzzp, ppzzzz) close at both
  14/5 and 82/29, with the same steps and sets. The other 3 (h1 ppzzzp; h3 zzzppz, pzzppz) were not reached.
- **Monotonicity argument.** For larger ρ:
  - the non-deletability bound ⌊ρs⌋ + 1 is ≥ its 14/5 value for every s;
  - the expansion bounds (s ≤ 5) are unchanged.
  So every 14/5 forcing step either repeats or becomes an immediate deletion.
- **Threshold to use:** 14/5, i.e. target 5/19. The measurement in 3(a) shows the intermediate route gains nothing,
  since every case still has r ≥ 17/6 in the forced configurations.

## 2026-12-03: preparation for public release

- `docs/SUMMARY.md` replaced by `docs/REPORT.md`, a self-contained write-up with credits, rigor status,
  open questions and an AI-assistance statement.
- Added `README.md`, `requirements.txt` and `LICENSE` (Apache-2.0).
- **Privacy scan** of all files outside `.git`, for local paths, user names, e-mail addresses, tokens and
  scratchpad references:
  - Removed `results/2f_cap_{30.01,31,32,33,33.5}.log`. They held only Python tracebacks with an absolute
    local path, from a failed run of `breakcap.py` that was not used for any result.
  - Removed the empty files `results/2g_recheck_{2833_1000,82_29}.jsonl` from the aborted recheck.
  - In this log, a scratchpad mention was made generic.
- No file is larger than 10 MB. The largest directory is `cases/` (5.6 MB).
