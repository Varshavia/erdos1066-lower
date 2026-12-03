# Independent sets in penny graphs (Erdős #1066): a computer re-derivation of the 6/23 bound and an attempt at 5/19

*Status: research notes, December 2026. Not peer-reviewed. Nothing here proves a new bound.*

## 1. Problem and context

Let P ⊂ ℝ² be a finite set of points with pairwise distances at least 1. Its *minimum-distance graph*
(*penny graph*) joins two points exactly when their distance is 1. Let g(n) be the least independence
number of such a graph on n points. Erdős asked for estimates of g(n) [Erd87]; the limit lim g(n)/n is
Erdős problem #1066 on erdosproblems.com.

Known lower bounds:

| bound | source | idea |
| --- | --- | --- |
| n/4 | Pollack [Pol85] | penny graphs are planar, so four colours suffice |
| 9n/35 | Csizmadia [Csi98] | deleting small independent sets with few neighbours |
| 8n/31 | Swanepoel [Swa02] | smallest counterexample, boundary curvature, "broken lattice" strip |
| 7n/27 | de Groot [dG26a] | Swanepoel's method with m = 7 |
| 6n/23 | de Groot [dG26b] | m = 6, plus *equality forcing* of a triangular-lattice patch |

Upper bound: Pach and Tóth's construction gives g(n) ≤ 5n/16 + O(1) [PT96].

The two de Groot notes are recent preprints, also distributed through the author's repository
`Tomodovodoo/Erdosproblems`. According to the acknowledgement in [dG26b], the route to 6/23 was found with
substantial help from OpenAI's ChatGPT, and the author checked and takes responsibility for the result.

**Swanepoel's method** (Section 3 of [Swa02]), with c = m/(4m − 1) for an integer m ≥ 5:

1. *Deletion lemma.* A smallest counterexample G has no nonempty independent set S with
   m|N(S)| ≤ (3m − 1)|S|. Otherwise, by minimality,
   α(G) ≥ c(n − |S| − |N(S)|) + |S| ≥ cn.
   In particular, independent sets of size k ≤ m satisfy |N(S)| ≥ 3k (Swanepoel's Lemma 1).
2. G is planar, 2-connected and has minimum degree 3. A curvature count on the outer boundary yields a
   *strip* p₀, …, p_{2m−3}:
   - deg p₀ = 3 and deg pᵢ = 4;
   - all edges are triangular, with apexes qᵢ;
   - the total turn is < π/3.

   This is Theorem 4 of [Swa02].
3. Euclidean angle estimates show that the next layer has at most one *break*: rᵢ₊₁ ≠ sᵢ at one position
   h, with θ_h + 2θ_{h+1} + θ_{h+2} ≥ π/3 (Lemma 10 of [Swa02]; (3.6) in [dG26b]).
4. A case analysis of the strip then finds an independent set that violates the deletion lemma.

For m = 6 (strip length 9), de Groot carries out step 4 by hand. The next constant of this form is
m = 5, c = 5/19 ≈ 0.2632, with strip length 7 and deletion condition 5|N(S)| ≤ 14|S|.

**This project** has two goals:
- re-derive the m = 6 case analysis by computer, independently of the hand proof;
- run the same machinery at m = 5 and see how far it gets.

## 2. Computational model

- **Cases.** For a given m the strip has L = 2m − 3 edges. Each case fixes:
  - a turn pattern: each interior turn θᵢ is either 0 (`z`) or positive (`p`);
  - a break position h, or no break.

  m = 6 has 640 cases: no-break 256, h ∈ {1, 2, 3} 128 each. The no-break type is excluded in [dG26b] by
  hand (Lemma 3.6) but kept here as a check. m = 5 has 192 cases: no-break 64, h ∈ {1, …, 4} 32 each.
  Case files are in `cases/m6/` and `cases/m5/`.
- **Geometry.**
  - Points are exact symbolic combinations Σ_c (a_c + b_c ω) E_c, where ω = e^{iπ/3} and E_c is the direction
    of the c-th straight piece of the strip.
  - A distance oracle classifies a pair as same, adjacent, separated or overlapping, over the whole
    admissible turn polytope. It uses exact rules where possible and otherwise a floating-point
    branch-and-bound over the turns.
  - Linear turn constraints are applied: total turn < π/3, (3.6), and later the break bound of §4.3.
- **Tangency.** When a pair is at distance exactly 1 at the corner of the turn polytope, F = |D|² − 1 is
  built exactly in sympy. It is then proved to have a fixed sign by interval arithmetic (mpmath) over the
  entire admissible box. Near the corner the proof writes F = Σ xⱼ gⱼ with bounds on gⱼ.
- **Deletion test.** MaxSAT (PySAT RC2) over independent sets of positioned vertices. |N(S)| is bounded from
  above conservatively: named neighbours plus the free slots that fit in each vertex's angular gaps.
- **Forcing.**
  - [dG26b]'s equality forcing: if |S| ≤ m and the upper bound on |N(S)| equals 3|S|, every slot is filled.
  - A larger-set lever: equality at ⌊(3m − 1)s/m⌋ + 1 for larger s.
  - Points are placed only where their position is provably unique (exact 60k° gaps).
  - A forced point whose relation to an existing point is undecided is added only if interval
    arithmetic shows the two cannot coincide. The pair then becomes "maybe adjacent" and contributes a penny
    constraint |D| ≥ 1.
- **Branching (m = 5 only).** Exhaustive two-way split on a vertex v of a near-deletable set:
  - (A) at least one counted slot of v is empty, which becomes a degree cap;
  - (B) all its slots are filled.

The full chronological record, with every intermediate result, is in `LOG.md`.

## 3. Result 1: the m = 6 case analysis (6/23), re-derived

**All 640 strip cases close.**

| stage | cases closed (cumulative) |
| --- | --- |
| deletion with degree facts alone | 628 |
| + equality forcing | 634 |
| + linear turn constraints (incl. (3.6)) and interval-proved tangencies | 638 |
| + relaxed guard and penny constraints | 640 |

- The certificates are explicit sets, each with a check of the form 6·|N| ≤ 17·|S|, plus the forcing steps
  that place their points.
- The hardest cases need sets of size 10–11. For h3 `zzzpzzzz` the final set has |S| = 11 and |N(S)| ≤ 31,
  the same size and bound as the set in the paper's Lemma 4.9.
- The no-break cases close, which is consistent with the paper's Lemma 3.6.
- In the last two cases, the penny constraint that closes them is exactly the paper's θ₄-range condition
  2√3·sin(πθ₄/6) ≥ 1.

**What is rigorous and what is not.**
- The tangency signs and the guard bounds are interval-certified.
- All other oracle verdicts are floating-point branch-and-bound decisions with margin 10⁻⁹. There are no
  exact certificates for m = 6: that was a deliberate decision, since the result is already proved by hand.
- The curvature step (existence of the strip) is the paper's hand proof and is not automated.

So this is an independent computational confirmation of de Groot's case analysis, not a formal proof.

## 4. Result 2: m = 5 (target 5/19)

### 4.1 The strip structure holds for m = 5, and for every c ∈ (6/23, 5/19]

Swanepoel's Theorem 4 is stated for every m ≥ 5, so the m = 5 strip p₀…p₇ follows directly.
- **Strip:** deg p₀ = 3, deg p₁…p₇ = 4, triangular edges, total turn < π/3.
- **Anchoring of p₋₁:** the paragraph after Lemma 5.
- **q-layer:** Lemma 8.
- **At most one break:** Lemma 10.

A lemma-by-lemma reading shows that **c enters only through Lemma 1**. Its proof needs
c(n − 4k + 1) + k ≥ cn, i.e. k ≤ c/(4c − 1), and c/(4c − 1) ∈ [5, 6) for c ∈ (6/23, 5/19].
- Lemma 6 uses m only through "k ≤ m" and the arc length 2m − 3.
- Lemma 8 uses it only through "k ≤ (2m − 5)/2 + 3 = m".
- Lemma 10 is pure Euclidean geometry.
- Lemmas 2–5 do not depend on c beyond Lemma 1 with k = 1 and Lemma 6.

Hence Theorem 4 with m = 5 holds for every c ∈ (6/23, 5/19], with deletion ratio ρ = (1 − c)/c ∈ [14/5, 17/6).
Item 5 of Theorem 4 is vacuous for m = 5, so there is no analogue of de Groot's restriction h ≤ 3.
This check was done by hand, not machine-checked.

### 4.2 Case analysis: 182 of 192 close

- 172 cases close by deletion with degree facts alone, and 10 more by forcing.
- **Ten remain open:** h2 `zzpzzz`, `pzpzzz`, `zzpzpz`, `zzpzzp`, `pzpzpz`, `pzpzzp` and h3 `zzzpzz`, `pzzpzz`,
  `zzzpzp`, `pzzpzp`.
- In each, forcing stalls with no forcible tight set. The best deletion value is that of the single vertex {p₀}.
- Exhaustive branching to depth 3 closes none: the nearest near-deletable sets miss by two counted
  neighbours, not one.

Pictures of the forced configurations (all turns drawn as 0; digits are pⱼ, `q` the second layer, `t` the
points tᵢ = sᵢ = rᵢ₊₁, `o` forced points):

```
h2 zzpzzz
    . . . . o o .
   . o t . t t o .
    q q q q q q q
   0 1 2 3 4 5 6 7

h2 zzpzzp
   . . . . o o . .
    . . . o o o .
   . o t o t t o .
    q q q q q q q
   0 1 2 3 4 5 6 7

h3 zzzpzz
   . o o o o . . .
    o o o o o . .
   . o t t o t o .
    q q q q q q q
   0 1 2 3 4 5 6 7

h3 zzzpzp
   . o o o o . . .
    o o o o o . .
   . o t t o t . .
    q q q q q q q
   0 1 2 3 4 5 6 7
```

The other six look alike: `results/2_forcing_m5_open.txt`.

### 4.3 A certified break-turn bound

In all ten open cases the break turn θ_{h+1} has zero neighbouring turns: θ_h = θ_{h+2} = 0.

**Lemma.** In such a case θ_{h+1} ≥ θ* = 2·arcsin(1/(2√3)) ≈ 33.557° (sharper than the bound 30° from (3.6)).

*Reason.*
- s_h must lie on an arc around q_h between q_{h+1} and t_{h−1}, and r_{h+1} on an arc around q_{h+1} between
  t_{h+1} and q_h. These arcs come from the closed neighbour lists of p_h, p_{h+1}, p_{h+2},
  q_{h−1}, …, q_{h+2}, and from penny distances to t_{h±1}.
- Their largest possible distance occurs at the lattice spots, where |s_h − r_{h+1}|² = 12 sin²(θ_{h+1}/2).
- The break requires s_h ≠ r_{h+1}, hence |s_h − r_{h+1}| ≥ 1.

*Certificate.* For each of the ten cases, the code first checks that the case has exactly these local facts.
A 3-D interval branch-and-bound over (θ_{h+1}, angle of s_h, angle of r_{h+1}) then discards every box on
[30°, 33.5573°] (`src/breakbnb.py`, `src/step0.py`). Beyond its local facts, this uses no deletion argument.

*Above θ\*.* At the break of h3 `zzzpzz`, two deletion requirements are the natural candidates for closing the
case: s₃ and r₄ each need three neighbours outside fixed strip neighbourhoods. For every θ₄ ∈ [33.5578°, 60°],
interval-verified configurations satisfy both requirements at once (`src/breakverify.py`). The key is one
neighbour shared by s₃ and r₄. So the break alone does not close the case above θ\*.

### 4.4 Why strip-local arguments cannot close the ten cases

- **Lattice fills.** We filled the region within graph distance R of the strip with triangular-lattice
  points: one lattice per straight piece, greedy, penny-consistent. An exact ILP (HiGHS) then searched for
  a deletable S within R − 2 steps, counting free slots conservatively.

  | | deletable S first exists at |
  | --- | --- |
  | full lattice (all turns 0; violates the break) | R = 5, in all ten cases |
  | break respected, 4 turn samples per case | R = 7 (h3 `zzzpzz`, `zzzpzp`; h2 `zzpzzz`, `pzpzzz`); 8 (h3 `pzzpzz`); 9 (h2 `zzpzpz`, `zzpzzp`, `pzpzpz`); 10 (h2 `pzpzzp`, h3 `pzzpzp`) |

  The deletable sets are patches of the √3-sublattice reaching 5–8 steps from the strip.
- **Consequence.** Each fill below those radii is a consistent local picture with no deletable set near the
  strip, given the facts that were checked. So no argument that only uses sets within about 4–7 steps of the
  strip can close these cases. The forcing in §4.2 reaches only about 3 layers, so its stall is structural.
- **Adversarial search** (h3 `zzzpzz`). A lattice-only adversary with lazy deletion cuts was used. It is
  infeasible at R = 6, but its minimal infeasible core involves the break vertices and p₋₁, exactly where
  lattice-only modelling is unjustified. Section 4.3 resolves the break part only below θ\*.
- **Caveats.** Only lattice fills were tested, plus 4 turn samples per case; some case facts were not checked;
  the verdicts are floating-point.

### 4.5 Intermediate constants give nothing above 6/23

By §4.1, any c ∈ (6/23, 5/19] keeps the m = 5 strip while loosening the deletion threshold towards 17/6.
We measured the smallest ratio r = |N(S)|/|S| exactly (Dinkelbach iterations), with conservative counting:
- **Forced configurations of the ten cases:** r = 17/6 (2 cases), 23/8 (2), 3 (6), so r_max = 3. No case gets
  below 17/6, so this route yields no constant above 6/23.
- **Break-respecting lattice fills:** r_max = 3 at R = 6 and R = 8, and 53/19 < 14/5 at R = 10. The ratio drops
  from above 17/6 to below 14/5 within one or two radius steps, so the radius is what matters, not the
  threshold.

## 5. Open questions and a suggested route

1. **Do the ten open m = 5 cases close at all?** No counterexample appeared: every tested fill is eventually
   deletable. But any proof must control a region of graph radius about 8–10 around the strip, with the break
   respected. Fills with missing points or degree-3 interior vertices are untested.
2. **Is there a genuine local counterexample?** That would be an off-lattice packing above the strip with no
   deletable set at any radius. If so, no strip-local method can reach 5/19, and a global argument would be
   needed, for example one using several strips: the curvature count gives at least six nonconcave runs.
3. **Suggested route** for whoever continues: an adversarial (CEGAR) search over *combinatorial types* of
   the region within radius 7–10.
   - Model vertices, degrees and triangular faces, with positions as continuous unknowns. Fix exact lattice
     positions only where triangles force them.
   - Separate with an exact deletion ILP.
   - Check each candidate type's realisability by interval branch-and-bound, as in `src/breakbnb.py`.
   - Seed the cuts with the √3-sublattice patches of §4.4.
   - The h3 cases needing R = 7 are the natural first targets.
4. **If all ten close**, a rigorous result still needs:
   - exact or interval certificates in place of the floating-point oracle verdicts, for all 192 cases;
   - an independent checker that reads only the certificate files;
   - a hand check of the strip structure for m = 5;
   - a write-up.

## 6. Reproducibility

See `README.md` for the commands. All runs used Python 3.13 with python-sat, sympy, mpmath, numpy and scipy.
The m = 6 runs take minutes. The m = 5 forcing takes about 4 minutes; branching takes hours per case; the
obstruction and break analyses take seconds to minutes.

## 7. AI assistance

The code, the computations and most of the analysis and text in this repository were produced with
**Claude Code (Anthropic)**, an AI coding assistant. The work was directed, checked and reviewed by the
repository author, who takes responsibility for the content. The mathematical results being re-derived are
due to the authors cited in §1. The hand check in §4.1 was carried out with the assistance described here,
by reading [Swa02]; it has not been independently verified.

## References

- [Csi98] G. Csizmadia, On the independence number of minimum distance graphs, *Discrete Comput. Geom.* 20
  (1998), 179–187.
- [dG26a] T. de Groot, A 7/27 bound for penny graphs, preprint, 2026.
- [dG26b] T. de Groot, A 6/23 bound for penny graphs, preprint, 2026.
- [Erd87] P. Erdős, Some combinatorial and metric problems in geometry, in *Intuitive Geometry*, Colloq. Math.
  Soc. János Bolyai 48, North-Holland, 1987, 167–177.
- [PT96] J. Pach and G. Tóth, On the independence number of coin graphs, *Geombinatorics* 6 (1996), 30–33.
- [Pol85] R. Pollack, Increasing the minimum distance of a set of points, *J. Combin. Theory Ser. A* 40
  (1985), 450.
- [Swa02] K. J. Swanepoel, Independence numbers of planar contact graphs, *Discrete Comput. Geom.* 28
  (2002), 649–670.
