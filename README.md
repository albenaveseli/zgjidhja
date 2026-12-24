# CLIPP Street Cleaning – deterministic solver

```
CLIPP_final/
├── README.md          this file: how to run the solver and how it works
├── RESULTS.md         scores (official validator), optimality proof, checks, run times
├── clipp_solver.py    the algorithm (one file, Python standard library only)
└── solutions/
    ├── KR-Gimhae_instance_solution.txt
    ├── DE-Dortmund_instance_solution.txt
    └── ZA-Pretoria_instance_solution.txt
```

## How to run

```
python clipp_solver.py <instance.txt> <solution.txt>
python clipp_solver.py <instance.txt> <solution.txt> --quiet     (no log)
```

Requirements: Python 3 (tested with Python 3.14.3). No packages, no internet, no other files. The log (on stderr)
prints the upper bound, each phase's score and the final line, for example:

```
BEST: construction score=0.483827787 valid=True upper bound=0.483827787 (proven optimal)
```

## Determinism

- No random numbers of any kind: there is no `random` module and no pseudo-random generator.
- No time limits and no decision that depends on the clock or on the machine's speed.
- Every choice has a fixed rule with fixed tie-breaking.
- The same instance therefore always gives exactly the same solution file, on any computer.
  This was checked by running twice and comparing the files byte for byte.

## The problem

There are N junctions and M streets (one-way or two-way), each with a travel time, a length, a type
(M = mandatory, O = optional) and a water requirement R (10, 20 or 30 L/km). The fleet has C vehicles
of capacity S = 10, M = 20 or L = 30 L/km. Each vehicle starts and ends at the depot within the time
limit T. A vehicle may clean a street it traverses if its capacity is at least R. Every mandatory
street must be cleaned. The score is α · Coverage + (1 − α) · Efficiency:
- Coverage is the cleaned length over the total length.
- Efficiency is reduced by the wasted water (capacity − R) · length.

## How the algorithm works

| Step | Method | Exact? |
|---|---|---|
| 1. Objective | The score is rewritten as a sum of exact integer gains per cleaned street (fractions, no rounding). | exact |
| 2. Shortest paths | Dijkstra from and to the depot, and cached point-to-point Dijkstra between streets. | exact |
| 3. Upper bound | Best gain of every street with any vehicle; fractional knapsack over the fleet's total time. A solution that reaches it is **proven optimal**. | exact |
| 4. Tiny instances (≤ 12 useful streets) | Held–Karp dynamic programming over the order of the streets, plus a DP over how they are split among the vehicles. | exact |
| 5. Mixed fleet | Each capacity class of vehicles gets exactly the streets whose requirement equals its capacity (zero waste). One tour per class, cut optimally into that class's vehicles by Split. | Split is exact |
| 6. Construction | Nearest-neighbour giant tours over all useful streets, for several fleet orders. Each tour is cut into vehicle routes by the **Split dynamic program**: optimal cut points under the time limit T, with optional streets skippable, in O(n · C) using monotone deques. The best construction is kept. | Split is exact; the tour order is a fixed nearest-neighbour rule |
| 7. Repair / fill | Streets that are still missing are inserted at their cheapest feasible position (mandatory first). | deterministic rule |
| 8. Local search | Orientation flips and or-opt moves (chains of 1–3 streets) inside each route, accepted only if the route gets shorter. | deterministic rule |
| 9. Cleaning assignment | For the final walks, every useful street that is traversed is cleaned by the traversing vehicle with the highest gain. This is optimal for fixed walks. Services made redundant this way are dropped and the time saved is reused. | exact |
| 10. Self-check | The solution is evaluated with the official rules before it is written. The file is written atomically and an existing valid file is only replaced by a better one. | – |

The general problem is NP-hard: it generalises the capacitated arc routing problem. The algorithm
does not try every possible solution. Instead it builds one with the steps above and **proves**
it optimal when its score equals the exact upper bound of step 3. That is the case for all three
instances in `solutions/`: see RESULTS.md.
