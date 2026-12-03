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
  - In an off-lattice search with continuous positions, both break requirements can be met numerically for
    θ4 ≳ 43.5°, but not below. That search is heuristic and excludes shared neighbours, so it proves nothing
    for θ4 < 43.5°.

## Open question
Do the 10 open m = 5 cases close at all with a strip-local argument?
- The evidence so far: no counterexample was found.
- Any proof needs sets reaching 5–8 steps from the strip.
- The region near the break must be handled off-lattice.

The most concrete subquestion: for h3 `zzzpzz` with θ4 ∈ [30°, 43.5°], can s3 and r4 meet their
deletion-lemma requirements simultaneously, allowing shared neighbours? A rigorous "no" would close that part
of the case.

## Caveats (all m = 5 results)
- Verdicts are float-based, except where the LOG says "interval-verified".
- The obstruction and adversary searches are lattice-only away from the strip.
- Nothing here is a proof of 5/19.
