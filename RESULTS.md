# CLIPP Street Cleaning – final results

Algorithm: `clipp_solver.py` (single file, Python standard library only, fully deterministic:
no random numbers, no time limits). How it works: see README.md.

Run: `python clipp_solver.py <instance.txt> <solution.txt>`

## Summary

| Instance | Junctions (N) | Streets (M) | Vehicles (C) | Time limit T (s) | Status (official validator) | Score | Upper bound | Gap | Optimal | Run time |
|---|---:|---:|---:|---:|---|---:|---:|---:|---|---:|
| KR-Gimhae | 14 628 | 19 161 | 40 (all L) | 67 741 | **VALID** | **0.481331103** | 0.481331103 | 0 | **proven** | 6.2 s |
| DE-Dortmund | 54 353 | 60 904 | 44 (all L) | 166 467 | **VALID** | **0.483827787** | 0.483827787 | 0 | **proven** | 19.0 s |
| ZA-Pretoria | 139 090 | 182 475 | 117 (all L) | 316 853 | **VALID** | **0.483499109** | 0.483499109 | 0 | **proven** | 72.0 s |

**Sum of scores: 1.448657999.** This equals the sum of the three upper bounds, so no solution can
score higher.

All three solutions reach the upper bound, so they are optimal: no algorithm can obtain a higher
score on these instances, only an equal one.

## Score details (official validator)

Score = α · Coverage + (1 − α) · Efficiency, with α = 0.4.

| Instance | Coverage | Efficiency | Mandatory streets cleaned | Optional streets cleaned | Total water waste (validator) |
|---|---:|---:|---:|---:|---:|
| KR-Gimhae | 0.833560844 | 0.246511275 | 12 562 / 12 562 | 2 184 | 17 083.88 |
| DE-Dortmund | 0.831770730 | 0.251865825 | 41 086 / 41 086 | 6 523 | 22 411.04 |
| ZA-Pretoria | 0.832987836 | 0.250506625 | 124 166 / 124 166 | 19 625 | 154 917.62 |

Why the maximum is below 1.0: the fleet has only large vehicles (30 L/km). A street that needs
10 or 20 L/km and is cleaned by such a vehicle always wastes water, and a mandatory street must be
cleaned anyway. Optional streets are cleaned only when they raise the score. The upper bound below
takes exactly this into account.

## Upper bound (proof of optimality)

The solver computes an exact upper bound with integer arithmetic. Each street gets its best
possible gain with any vehicle of the fleet. Mandatory streets always count; optional streets count
only if their gain is positive; the fleet's total time is relaxed (fractional knapsack). For these
instances the bound equals `score_cap` of the instance catalog:

| Instance | Solver upper bound | Catalog `score_cap` |
|---|---:|---:|
| KR-Gimhae | 0.481331103 | 0.4813311027526366 |
| DE-Dortmund | 0.483827787 | 0.4838277874515641 |
| ZA-Pretoria | 0.483499109 | 0.48349910927691464 |

Differences in the 13th–15th decimal between the validator's score and `score_cap` are only
floating-point rounding: the two programs add the same numbers in a different order.

## Validity checks

1. **Official validator** (`solution-validator-main`, WASM build): `VALID`,
   "Submission passed semantic validation and scoring", for all three files.
2. **Independent checker**, written separately from the solver. It re-reads the instance and the
   solution and verifies every rule:
   - every vehicle starts and ends at the depot;
   - every step uses an existing street in an allowed direction;
   - the total time of every vehicle is ≤ T;
   - every cleaned street is traversed by the vehicle that cleans it;
   - the vehicle's capacity is ≥ the street's requirement;
   - every mandatory street is cleaned.

   Result: 0 errors for all three. Longest routes: 67 739 ≤ 67 741, 166 401 ≤ 166 467,
   316 852 ≤ 316 853.
3. **Determinism**: a second run of the solver produced byte-identical solution files.
4. **Independent MIP upper bound** (HiGHS MIP solver, via `scipy.optimize.milp`, solved to proven
   optimality, gap 0). The MIP is built directly from the instance, without the solver's code, and
   uses `lMax` and `wMax` from the official validator. It relaxes the real problem: routing and
   travel between streets are ignored, and only the fleet's total service time is limited. Its
   optimum is therefore an upper bound on any valid solution.
   - Variables: x(j, q) = 1 if street j is cleaned by a vehicle of capacity q ≥ R_j.
   - Each mandatory street is cleaned exactly once; each optional street at most once.
   - Σ t_j · x(j, q) ≤ (number of vehicles of capacity q) · T.

   | Instance | MIP upper bound | Our score (official validator) |
   |---|---:|---:|
   | KR-Gimhae | 0.48133110275264435 | 0.48133110275264424 |
   | DE-Dortmund | 0.4838277874515706 | 0.48382778745156785 |
   | ZA-Pretoria | 0.4834991092767672 | 0.48349910927676343 |

   The values are equal up to floating-point rounding (about 10⁻¹⁵). Our solutions reach the MIP
   bound, so they are optimal.

## Solution files (`solutions/`)

| File | Size (bytes) | SHA-256 |
|---|---:|---|
| KR-Gimhae_instance_solution.txt | 246 194 | b9118c273f3fcd1c85268e4de38200f3d9e9bd1b8547b890342a1065ccb774de |
| DE-Dortmund_instance_solution.txt | 907 342 | 9948ad15e2379512e71ca03673d30505ce44c8b6deb3318c5782caa7b6bf82d4 |
| ZA-Pretoria_instance_solution.txt | 2 751 239 | bc99155cf851c4514f3efbb53c631f9bca3908dac2b20abdb07c88757c943848 |

## Run environment

Python 3.14.3, Windows 11, 12-core PC. Run time is the wall-clock seconds of
`python clipp_solver.py <instance.txt> <solution.txt>`. The three instances ran at the same time,
one process each.
