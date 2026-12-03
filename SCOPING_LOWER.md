# Erdős #1066, lower bound: scoping (2026-12-03)

Current record: lim g(n)/n ≥ 6/23 (T. de Groot = forum user Tomodovodoo, July 2026, unrefereed).
Sources: de Groot's repo Tomodovodoo/Erdosproblems, folder `1066/` (papers in `In_works/`,
originals in `Proof_Files/`). Forum: erdosproblems.com/forum/discuss/1066 (4 comments).

## The chain of proofs

| Bound | Paper | Method | Bottleneck |
| --- | --- | --- | --- |
| 1/4 | Pollack 1985 | planar (or 3-degenerate: leftmost vertex has degree ≤ 3) → 4 colours | none to fix |
| 9/35 | Csizmadia 1998 | finds an independent S, \|S\| ≤ 9, with \|N(S)\| ≤ 3\|S\| − 1; delete S ∪ N(S), repeat | 14-vertex boundary run, blocks and 8 cases |
| 8/31 | Swanepoel 2002 | minimal counterexample, c = m/(4m − 1), m = 8 | broken-lattice strip of length 2m − 3 = 13 |
| 7/27 | de Groot, May–Jul 2026 | same, m = 7 | strip of 11, break at a fixed position |
| 6/23 | de Groot, Jul 2026 (GPT-5.6 found the route) | same, m = 6, plus "equality forcing" | strip of 9, break h ∈ {1,2,3}, forced lattice patch |

Common skeleton (Swanepoel's Theorem 4, valid for m ≥ 5):
1. Deletion lemma: for c = m/(4m−1), a minimal counterexample has no nonempty independent S
   with m|N(S)| ≤ (3m−1)|S|. So independent sets of size k ≤ m have |N(S)| ≥ 3k.
2. Planar, 2-connected, min degree 3, outer boundary is a simple cycle.
3. Boundary curvature: Σ(4 − j)D_j ≥ 6, plus a count of defects (nontriangular edges, degree
   5/6) → a run p_0..p_{2m−3} of degree-4 boundary vertices with triangular edges and total
   turn < π/3. The run length 2m − 3 comes from alternating boundary sets of size ≤ m.
4. Second layer q_i, outward neighbours r_i, s_i; s_i = r_{i+1} except at ≤ 1 break.
5. End-game: explicit independent sets (9 and 11 vertices for m = 6) violating the deletion lemma.

The next constant of this form is m = 5: c = 5/19 ≈ 0.26316 (gain 1/437 over 6/23).
m = 5 is the last value covered by Swanepoel's general Theorem 4.

## Pilot

- `endgame.py`: a fully forced flat lattice patch next to the boundary contains a deletable set
  for every m (m = 6: 34 points; m = 5: 38; even m = 3). The end-game itself is not the obstacle.
- `forcing.py`: automated flat-case forcing from the strip (rows p, q, t), with the deletion
  lemma for all sizes and expansion tightness (|N(T)| = 3|T|, |T| ≤ m) as the forcing rule;
  option GENERAL also uses tightness of larger sets (|N(S)| = ⌊(3m−1)|S|/m⌋ + 1).

| m | constant | strip from curvature | minimal flat strip that closes |
| --- | --- | --- | --- |
| 8 | 8/31 | 13 | ≤ 13 (0 forcing steps) |
| 7 | 7/27 | 11 | ≤ 9 |
| 6 | 6/23 | 9 | ≤ 7 (4 steps, deletion set of 10) |
| 5 | 5/19 | 7 | 15 with size ≤ 5 forcing; 10 with larger-set forcing |
| 4 | 4/15 | 5 | > 11 |

  For m = 5 no independent set of size ≤ 5 is tight on a strip of length 7, so forcing never starts.
- `neighbourhoods.py`: vertex types (tight/loose gap patterns) number 1, 2, 3, 5, 7, 1 for
  degrees 1..6. The combinatorial data is tiny; the difficulty is geometric.

Limits: flat case only (no break, lattice positions), only the end of the argument; the
reduction to a strip and the break cases are not modelled.
