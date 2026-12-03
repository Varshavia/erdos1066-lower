# Penny graphs, Erdős #1066: computer re-derivation of the 6/23 bound and an attempt at 5/19

Erdős problem #1066 asks for lim g(n)/n, where g(n) is the least independence number of a penny graph
(minimum-distance graph) on n points. The best known lower bound is 6/23, due to T. de Groot (preprint, 2026),
building on Swanepoel's method (2002).

This repository contains:
- **Result 1:** an independent computer re-derivation of de Groot's case analysis for 6/23 (m = 6).
  All 640 strip cases close.
- **Result 2:** the same machinery at m = 5 (target 5/19). 182 of 192 cases close. For the 10 open cases there is:
  - a certified break-turn bound θ_{h+1} ≥ 2·arcsin(1/(2√3));
  - an obstruction analysis showing that strip-local arguments cannot close them;
  - a measurement showing that intermediate constants between 6/23 and 5/19 gain nothing.

**No new bound is proved.** The write-up, with credits, rigor status and open questions, is in
[docs/REPORT.md](docs/REPORT.md). The full dated research log is in [LOG.md](LOG.md).

## Setup

Python 3.11+ (developed with 3.13):

```
pip install -r requirements.txt
```

All scripts are run from `src/`. They write to `cases/` and `results/` at the repository root.

## Reproducing the main runs

```
cd src

# m = 6 (6/23)
python strip.py                       # build the 640 strip cases -> cases/m6/
python oracle_forcing.py              # sub-step 1a: oracle validation on the flat case
python case_check.py check            # deletion with degree facts only -> results/1b_check.jsonl
python case_check.py force            # + equality forcing            -> results/1b_forcing.jsonl
python run_open.py 1c_forcing.jsonl --tangent                                     # turn constraints, tangency
python run_open.py 1d_forcing.jsonl --tangent m6-h3-pzzpzzzz m6-h3-pzzpzzzp       # relaxed guard, penny

# m = 5 (5/19)
python strip.py 7 5                                           # 192 cases -> cases/m5/
python run_cases.py 5 check 2_check_m5
python run_cases.py 5 force 2_forcing_m5 --general 15 --tangent   # 182/192 close (~4 min)
python run_cases.py 5 force 2b_branch_m5 --general 10 --tangent --branch 3 --types h2 --ids m5-h2-zzpzzz   # branching: hours per case

# analysis of the 10 open m = 5 cases
python obstruction.py m5-h3-zzzpzz 4 5 6 7 8 9 10      # lattice fills, deletable sets by radius
python breakbnb.py 30 33.55                             # certified break-turn bound (interval B&B)
python breakverify.py 33.6 60 1.0                       # certified configurations above the bound
python step0.py m5-h3-zzzpzz --branch 2 --budget 40     # bound for one case + forcing + min ratio
python ratio_fill.py 6 8 10                             # min |N(S)|/|S| in lattice fills (needs 2c output)
```

Notes:
- The code has evolved since the earliest runs. For example, the relaxed guard of sub-step 1d is now the
  default, so rerunning an early step can close more cases than that step's log entry reports.
- MaxSAT and branch-and-bound runs are deterministic up to solver versions.

## Layout

| path | contents |
| --- | --- |
| `src/geom.py` | symbolic points, distance oracle (exact rules + float branch-and-bound), turn constraints |
| `src/tangent.py` | interval-certified sign proofs for tangent pairs (sympy + mpmath) |
| `src/strip.py` | strip model and case enumeration |
| `src/case_check.py` | deletion test (MaxSAT), equality forcing, larger-set lever, exhaustive branching |
| `src/run_cases.py`, `src/run_open.py` | runners with ASCII pictures of open cases |
| `src/obstruction.py`, `src/adversary.py` | lattice fills and the adversarial sub-fill search (m = 5) |
| `src/breakbnb.py`, `src/breakverify.py`, `src/breakregion.py`, `src/breakshare.py`, `src/breakcap.py`, `src/witness.py`, `src/iis.py` | break-region analysis (certified bound, certified configurations, diagnostics) |
| `src/step0.py`, `src/ratio_fill.py`, `src/recheck_ratio.py` | Step 0 and ratio measurements |
| `src/pilot/` | early scoping scripts (Pach–Tóth chain, flat-case forcing, end-game) |
| `cases/m6`, `cases/m5` | machine-readable strip cases (JSON lines) |
| `results/` | all outputs, named by sub-step (1a–1d: m = 6; 2–2g: m = 5) |
| `docs/REPORT.md` | write-up |
| `LOG.md` | dated research log |
| `SCOPING.md`, `SCOPING_LOWER.md` | initial scoping notes (upper and lower bound) |

## AI assistance

Code and analysis were produced with Claude Code (Anthropic), directed and reviewed by the repository author.
See [docs/REPORT.md](docs/REPORT.md), §7.

## License

Apache License 2.0, see [LICENSE](LICENSE).
