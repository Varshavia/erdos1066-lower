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
