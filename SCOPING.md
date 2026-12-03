# Erdős #1066: scoping (2026-12-03)

Problem: g(n) is the least independence number of a penny graph on n points (points at
pairwise distance ≥ 1, edges at distance exactly 1). Find lim g(n)/n.

## Prior work

| Bound | Source | Method |
| --- | --- | --- |
| ≥ 1/4 | Pollack 1985 | planarity, 4 colours |
| ≥ 9/35 | Csizmadia 1998 | local discharging |
| ≥ 8/31 ≈ 0.2581 | Swanepoel 2002 | discharging on boundary arcs |
| ≥ 7/27, then 6/23 ≈ 0.2609 | Tomodovodoo, forum (Jul 2026, unrefereed, GPT-assisted) | Swanepoel machinery pushed further |
| ≤ 6/19 | Chung–Graham; Pach | construction |
| ≤ 5/16 = 0.3125 | Pach–Tóth 1996 | periodic chain, 16-point blocks |

- No later upper bound. Dumitrescu–Lángi, arXiv:2610.24803 (Nov 2026), restate
  8n/31 ≤ g ≤ 5n/16 and conjecture g(n) = 5n/16 − O(1) (their Conjecture 18).
  Tomodovodoo also expects 5/16 to be tight.
- No computational attack on the upper bound found (GitHub code search, Palomar, forum).
  chy4pro/automath probes are lower-bound work.
- Lean: open-math-agents `proofs/Erdos1066.erdos_1066.variants.pach_toth.lean` (561 lines)
  proves FC's `pach_toth` variant with exact coordinates in Q(√3, t) and `decide +kernel`
  certificates, no `native_decide`. `swanepoel` has a 10,961-line proof file there and a
  conditional reduction. Cameron-Lyons/formal-math-lab disproves `higher_dim`.
- Palomar: no entry for #1066.
- #1070 (unit-distance graphs, no separation) was settled structurally: Li–Su proved
  lim f(n)/n = m₁ in Lean (daizisheng/erdos-1070), via a transfer argument. No finite
  certificate was used. Dócz–Varga (arXiv:2606.28157) gave a finite graph below 1/4.

## FC statement

`erdos_1066`: `Tendsto (g n / n) atTop (𝓝 answer)`. `g` is the sSup of m such that every n-point
separated set has `indepNum ≥ m`. Correct. Fekete gives lim = inf g(n)/n, so one finite set X
with α(X)/|X| < 5/16 proves lim < 5/16. No infinite family is needed.
The Pach–Tóth chain itself gives (5k+1)/(16k) for every finite piece, never ≤ 5/16.

## Pilot (this folder)

- `pt.py`, `graph.py`: chain from the OMA coordinates; separation check; exact α by RC2 MaxSAT.
- Reproduced: k blocks have n = 16k, α = 5k + 1 (k ≤ 16), max degree 5, 30 edges per block.
  Every non-unit pair is at distance ≥ 1.027.
- `modify.py`, per period of 32 points (original α = 10):
  - delete one point periodically (48 cases): α stays 10, ratio ≥ 10/31;
  - attach one rigid point (24 cases): α = 11 of 33;
  - attach two (276 pairs): best α = 11 of 34 (0.324);
  - stack translated strips with two contacts (42 vectors): α unchanged.
- `grow.py`: random rigid penny graphs (n = 120, 30 samples): minimum ratio 1/3.
- No modification beat 5/16. Every run took seconds to a few minutes.
