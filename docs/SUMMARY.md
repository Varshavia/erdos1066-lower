# Erdős #1066 lower bound: computational status (2026-12-03)

Goal: re-derive de Groot's bound α(G) ≥ (6/23)n for unit-distance (penny) graphs computationally, then try
m = 5, i.e. α(G) ≥ (5/19)n, with the same method. The details and dated entries are in `LOG.md`.

## Method (common to m = 6 and m = 5)
- **Smallest counterexample G.** The deletion lemma says: no nonempty independent S with
  m|N(S)| ≤ (3m − 1)|S|. This holds for sets of any size.
- **Curvature argument (by hand, not automated).** G has a boundary strip p0..p_{2m−3}:
  - deg p0 = 3 and deg p_i = 4;
  - triangular edges with apexes q_i;
  - total turn < π/3;
  - at most one break, at position h (s_h ≠ r_{h+1}), with de Groot's (3.6).

  For m = 6 this is de Groot's Lemma 2.8. For m = 5 it is Swanepoel 2002, Theorem 4, which is stated for every
  m ≥ 5. The m = 5 strip needs no new argument; a plain-math summary is in LOG.md (2b).
- **Cases.** Turn pattern (each turn zero or positive) × break position. Each case is checked with:
  - a distance oracle (exact 2-unit rules plus float branch-and-bound) on symbolic positions;
  - deletion tests, and an expansion test (|S| ≤ m ⇒ |N(S)| ≥ 3|S|), using MaxSAT;
  - de Groot's equality forcing and a larger-set forcing lever;
  - linear turn constraints, including (3.6);
  - rigorous tangency proofs (exact sympy expression plus interval arithmetic);
  - a relaxed guard, and penny constraints.

## m = 6 (target 6/23): 640/640 cases close
- de Groot's case analysis is reproduced: every strip case leads to a deletable set or a contradiction.
- **Caveat:** verdicts are float-based (oracle branch-and-bound with tolerance 1e-9). Tangency pairs and
  guard bounds are proved with intervals, but there are no full exact certificates (decision recorded in LOG 1d).
  The curvature step is de Groot's hand proof.

## m = 5 (target 5/19)
- **Strip structure:** given by Swanepoel's Theorem 4. The other facts used are Lemma 8 (q-layer),
  Lemma 10 (one break) and the paragraph after Lemma 5 (anchoring of p−1). Item 5 of Theorem 4 is vacuous
  for m = 5, so no analogue of de Groot's restriction h ≤ 3 is available.
- **Cases:** 192 (no break 64; h = 1..4, 32 each). **182 close** (float-based, as for m = 6).
  10 stay open: h2 `zzpzzz`, `pzpzzz`, `zzpzpz`, `zzpzzp`, `pzpzpz`, `pzpzzp`; h3 `zzzpzz`, `pzzpzz`, `zzzpzp`,
  `pzzpzp`.
- **Exhaustive branching (2b)**, on whether a vertex has fewer neighbours than counted or all slots filled;
  depth 3: **0/10 close**. Each stall has no forcible tight set. The nearest near-deletable sets miss by two
  units, not one.
- **Obstruction test (2c):** lattice fills of radius R around the strip, with an exact ILP search for deletable sets.
  - Full lattice: none at R = 4, found from R = 5 (√3-sublattice patches).
  - Break respected: none until R = 7..10, depending on the case; the sets reach 5–8 steps from the strip.
  - So any argument whose sets stay within about 2 (full lattice) or 4–7 (break respected) steps of the strip
    cannot close these cases. No counterexample appeared: every tested fill is eventually deletable.
  - Limits: greedy lattice fills only, 4 turn samples per case.
- **Adversarial sub-fill search on h3 `zzzpzz` (2d)**, lattice-only, with lazy deletion cuts:
  - The strict model is infeasible at R = 6 for θ4 = 50.5° and 40°.
  - A "clean" variant, which ignores model-boundary vertices, has weak survivors up to R = 10. R = 12 was
    unresolved at the time box.
- **Break region off-lattice (2e):**
  - The minimal infeasible core of the strict model is two deletion cuts.
    - At θ4 = 40° they require s3 and r4 to each have 3 neighbours outside the strip neighbourhood.
    - At θ4 = 50.5° they involve p−1 and s3.
  - The lattice vertices that were blamed (x126 = r4, x56) can have degree ≥ 4. An interval-verified
    configuration exists at θ4 = 50.5°.
  - Without shared neighbours, the break requirements could only be met for θ4 ≳ 43.5°. 2f superseded this:
    with a shared neighbour they can be met down to θ*.

- **Break lemma (2f, interval-certified):**
  - In h3 `zzzpzz`, s3 and r4 cannot both exist when θ4 < θ* = 2·arcsin(1/(2√3)) ≈ 33.557°.
    This is a sharpening of (3.6), which only gives θ4 ≥ 30°.
  - The same local geometry occurs at the break of all 10 open cases (θ_h = θ_{h+2} = 0); there it is argued,
    not re-run.
  - For θ4 ∈ [33.5578°, 60°] there are certified configurations, with one neighbour shared by s3 and r4, that
    defeat the two deletion sets at the break. So h3 `zzzpzz` remains open for θ4 ≥ θ*.

## Step 0 and ratio measurement (2g)
- **Break bound:** θ_{h+1} ≥ θ* is certified for all 10 open cases (interval B&B after checking each case's local
  facts) and added to their turn constraints. Forcing plus branching at 5/19 still stalls in all 10;
  nothing changed.
- **Ratios:** min |N(S)|/|S| in the forced configurations is 17/6 (2 cases), 23/8 (2) and 3 (6), so r_max = 3.
  This gives no constant above 6/23: even the best cases sit exactly at de Groot's 17/6.
- **Lattice fills:** r_max is 3 at R = 6 and 8, and 53/19 < 14/5 at R = 10. Radius matters, not the threshold.
  The intermediate-constant route gains essentially nothing over 5/19.
- **Hand check:** Swanepoel's Lemmas 6, 8, 10 hold for every c ∈ (6/23, 5/19] with m := 5. c enters only via
  Lemma 1, through k ≤ c/(4c − 1); Lemma 10 is pure Euclidean geometry.

## Strategy (2f, see LOG for details)
- **Step 0:** add θ_{h+1} ≥ θ* to the turn constraints and rerun forcing (cheap).
- **Step 0b, an intermediate constant:**
  - For 6/23 < c ≤ 5/19 the m = 5 strip structure should still apply (to be checked by hand), while the
    deletion ratio relaxes towards 17/6.
  - If all 10 cases close with certificates of ratio < 17/6, the result is α ≥ c·n for some c > 6/23,
    already an improvement.
- **Main method:** CEGAR on combinatorial types of the region within graph radius 7–10 of the strip
  (exact deletion ILP as separation, interval B&B for realisability, exact lattice positions only where
  triangles force them).
- **Estimate:** 8–15 sessions. Closes all 10 at 5/19 with probability about 10–20%; Step 0b about 25–35% (a guess).
  If only some close, there is no new unconditional bound.

## Open question
Do the 10 open m = 5 cases close at all with a strip-local argument?
- The evidence so far: no counterexample was found.
- Any proof needs sets reaching 5–8 steps from the strip.
- The region near the break must be handled off-lattice.

The most concrete subquestion: for h3 `zzzpzz` with θ4 ∈ [33.56°, 60°), which deletable sets reaching
7 or more steps from the strip survive every off-lattice completion? (θ4 < 33.557° is excluded by the certified
break lemma.)

## Caveats (all m = 5 results)
- Verdicts are float-based, except where the LOG says "interval-verified".
- The obstruction and adversary searches are lattice-only away from the strip.
- Nothing here is a proof of 5/19.
