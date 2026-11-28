# Mandl benchmark verification

**Verdict: the evaluator is validated.** It reproduces all 48 published values for
Mumford's Mandl route sets (8 route sets × ATT, TRT, d0, d1, d2, d_un) to within
the papers' 2-decimal rounding (all differences ≤ 0.005). The definitions match,
and one data discrepancy remains open (§3).

Re-run the check with `python tools/verify_mandl.py`.

## Sources (read in full)

- **[M13]** C. L. Mumford, "New heuristic and evolutionary operators for the
  multi-objective urban transit routing problem", IEEE CEC 2013, pp. 939–946.
  Open copy: <https://orca.cardiff.ac.uk/49465/1/CEC2013.pdf>.
  - Table II: instance data and lower bounds.
  - Table III: Mandl route sets with Cp, Co, d0–dun (SEAMO2, 10 runs, pop 200,
    1000/3000/4000/5000 generations for 4/6/7/8 routes).
  - Table IV: best values over 20 runs × 200 generations, pop 200, all instances.
- **[JML14]** M. P. John, C. L. Mumford, R. Lewis, "An Improved Multi-Objective
  Algorithm for the Urban Transit Routing Problem", EvoCOP 2014.
  Open copy: <https://www.rhydlewis.eu/papers/EvoCOP2014.pdf>.
  - Table 1: instances and lower bounds.
  - Table 2: Algorithm B (20 runs × 200 generations, pop 200), with M13's
    Table IV values in brackets.

M13 was accessible, so the later papers (Kılıç & Gök 2014, Arbex & da Cunha 2015)
were not needed. All numbers below are transcribed from the tables named.

## 1. Evaluator check: published route sets re-evaluated

The route sets in M13 Table III are identical to those stored in
`data/mandl_literature_solutions.txt` (checked by the script). Each was evaluated
with 0-based ids (paper id − 1), a 5-minute penalty and 2–8 stops. All 8 are
feasible.

| Instance | Routes | Solution | Metric | Ours | Published | Source | Diff |
|---|---|---|---|---|---|---|---|
| Mandl | 4 | best passenger | ATT | 10.5723 | 10.57 | M13 Tab. III | +0.002 |
| | | | TRT | 149 | 149 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 90.43 / 9.57 / 0.00 / 0.00 | 90.43 / 9.57 / 0.00 / 0.00 | M13 Tab. III | ≤0.001 |
| Mandl | 4 | best operator | ATT | 13.8754 | 13.88 | M13 Tab. III | −0.005 |
| | | | TRT | 63 | 63 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 61.08 / 36.61 / 2.31 / 0.00 | 61.08 / 36.61 / 2.31 / 0.00 | M13 Tab. III | ≤0.002 |
| Mandl | 6 | best passenger | ATT | 10.2730 | 10.27 | M13 Tab. III | +0.003 |
| | | | TRT | 221 | 221 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 95.38 / 4.56 / 0.06 / 0.00 | 95.38 / 4.56 / 0.06 / 0.00 | M13 Tab. III | ≤0.005 |
| Mandl | 6 | best operator | ATT | 13.4804 | 13.48 | M13 Tab. III | +0.000 |
| | | | TRT | 63 | 63 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 70.91 / 25.50 / 2.95 / 0.64 | 70.91 / 25.50 / 2.95 / 0.64 | M13 Tab. III | ≤0.005 |
| Mandl | 7 | best passenger | ATT | 10.2203 | 10.22 | M13 Tab. III | +0.000 |
| | | | TRT | 264 | 264 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 96.47 / 3.34 / 0.19 / 0.00 | 96.47 / 3.34 / 0.19 / 0.00 | M13 Tab. III | ≤0.003 |
| Mandl | 7 | best operator | ATT | 14.2511 | 14.25 | M13 Tab. III | +0.001 |
| | | | TRT | 63 | 63 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 65.13 / 22.93 / 10.34 / 1.61 | 65.13 / 22.93 / 10.34 / 1.61 | M13 Tab. III | ≤0.005 |
| Mandl | 8 | best passenger | ATT | 10.1715 | 10.17 | M13 Tab. III | +0.002 |
| | | | TRT | 291 | 291 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 97.56 / 2.31 / 0.13 / 0.00 | 97.56 / 2.31 / 0.13 / 0.00 | M13 Tab. III | ≤0.002 |
| Mandl | 8 | best operator | ATT | 14.4470 | 14.45 | M13 Tab. III | −0.003 |
| | | | TRT | 63 | 63 | M13 Tab. III | 0 |
| | | | d0 / d1 / d2 / d_un | 57.93 / 31.92 / 9.70 / 0.45 | 57.93 / 31.92 / 9.70 / 0.45 | M13 Tab. III | ≤0.002 |
| Mandl | – | lower bound | LB on ATT | 10.0058 | 10.0058 | M13 Tab. II, JML14 Tab. 1 | 0 |
| Mandl | – | lower bound | LB on TRT | 63 (MST weight) | 63 | M13 Tab. II, JML14 Tab. 1 | 0 |

The values in brackets in M13 Table III are Fan, Mumford & Evans (2009). They are
not used here.

## 2. Our optimizer vs. the literature (Mandl, 6 routes, 2–8 stops)

> **Update:** the multi-seed comparison in `docs/demand_guided_operators.md`
> supersedes this single run. Over seeds 1–10 the original operators reach
> **63 (13.480)**, equal to M13 Table III and JML14, and a best ATT of 10.192
> (214). The operator-end gap below is specific to seed 1.

Our run: seed 1, pop 100, 200 generations, a **single run** (original operators, `--operators random`).

| Metric | Ours | M13 Tab. IV (20 runs × 200 gens, pop 200) | M13 Tab. III (10 runs × 3000 gens, pop 200) | JML14 Tab. 2 Alg. B (20 runs × 200 gens) |
|---|---|---|---|---|
| Best ATT (its TRT) | **10.281** (177) | 10.33 (224) | 10.27 (221) | 10.25 (212) |
| Best TRT (its ATT) | 63 (**14.588**) | 63 (15.13) | 63 (13.48) | 63 (13.48) |
| Best-passenger d0 / d1 / d2 / d_un | 96.0 / 4.0 / 0.0 / 0.0 | 94.54 / 5.14 / 0.32 / 0.00 | 95.38 / 4.56 / 0.06 / 0.00 | not reported |

Differences against each column:
- **M13 Table IV (same generation budget):** ATT −0.049 and ATT at TRT 63
  −0.54. Our single run is better at both ends.
- **M13 Table III (15× more generations, best of 10 runs):** ATT +0.011,
  essentially equal and reached at a much lower TRT (177 vs 221). At the operator
  end, ATT +1.11.
- **JML14 Algorithm B:** ATT +0.031 and ATT at TRT 63 +1.11.

The operator-end gap is real but has to be stated against the right reference:
it is against the long runs and the improved algorithm, not against M13 under a
comparable budget. The comparison is not like for like. The papers combine the
best of 10–20 runs with a population of 200, while ours is one run with a
population of 100. A fair comparison needs multiple seeds and a common
hypervolume reference.

## 3. Definitions compared

| Item | Literature | Ours | Effect |
|---|---|---|---|
| Transfer penalty | 5 min (M13 p. 3, constraint 8; JML14 p. 4, assumption 3) | 5 min | none |
| ATT | Mean over **all** passengers of the shortest journey time (in-vehicle + 5 min per transfer), M13 Eq. (1) and JML14 Eq. (5). Trips with more than 2 transfers are **included**. | Demand-weighted mean over served demand. A feasible (connected) set serves all demand, so it is the same quantity. | None for feasible sets. Confirmed empirically: the 4 published sets with d_un > 0 reproduce ATT to ≤ 0.005. |
| d_un | "Percentage demand unsatisfied (we assume that more than two transfers per journey is unacceptable)" (M13 p. 3). A reporting statistic only. | 100 − d0 − d1 − d2, i.e. 3 or more transfers plus unserved demand | none |
| TRT | Sum of route times "in one direction" (M13 Eq. 2; JML14 Eq. 6) | One-way sum | none |
| Node numbering | 1-based | 0-based; the literature file stays 1-based and is converted on load | none |
| Route choice ties | "Shortest travel time" (M13 constraint 10). Ties are not specified. | Among equally fast itineraries, the one with fewer transfers | Never affects ATT. It could only shift d0–d2 in exact ties; not observed (all match). |
| Constraints | Connected, MIN–MAX nodes, no loops, exactly r routes (M13 p. 3). All nodes covered (JML14 Eq. 1; M13 rejects sets that repair cannot complete). | Same, plus **no two identical routes** in a set | Slightly stricter. It can only exclude sets with duplicate routes, which are dominated anyway. |
| Network size | Mandl "15 & 20" links (M13 Tab. II; JML14 Tab. 1) | **21** links (from the Arbex repository) | **Open discrepancy.** Every published value, both lower bounds and route feasibility reproduce exactly, so any difference cannot affect these results. It is most likely a miscount in the table, but this is not confirmed. M13's original data download (its reference [9]) was not checked. |

## 4. Corrections to earlier project notes

- The Mandl values previously marked "recalled from memory" (10.57, 10.27, 10.22,
  10.17; 10.27 at TRT 221; 13.48 at TRT 63) are **correct**. They are M13
  **Table III**.
- M13 also reports a **different** Mandl result under the standard 200-generation
  budget (Table IV): 10.33 at TRT 224 and 15.13 at TRT 63. This is the value
  JML14 quotes as "Mumford [3]". Always state which table is meant.
- **Mumford3**: the note "published ATT in the mid-20s" was **wrong**. 24.7453 is
  the lower bound. The published values are:

  | Source | Best ATT (its TRT) | Best TRT (its ATT) |
  |---|---|---|
  | M13 Tab. IV | 31.44 (6665) | 2830 (36.92) |
  | JML14 Tab. 2 Alg. B | 29.50 (6320) | 2301 (36.12) |
  | Our 100-generation runs | 30.130 (3348), seed 262283 | 2717 (32.938), seed 635075 |

  Our runs are therefore not "well behind" the published results. They beat the
  M13 extremes and sit between M13 and JML14. This compares extremes only; our
  fronts cover a narrower TRT range, and the comparison is again one run against
  the best of 20.
