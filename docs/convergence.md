# Convergence and population size

All runs use `--operators random`. Hypervolume (HV) is computed every generation against a **fixed** reference point.

**Summary**
- **Mandl** (1 × 1000 generations, pop 100): the 50-generation HV gain first falls below 0.1% at generation 259 and stays below from generation 725. 200 generations give 99.1% of the final HV.
- **Mumford3 reference point** widened as requested, to **(ATT 38.1715, TRT 5013.80)**: 1.1 × the worst values of all 1513 final-front points of the 40 Mumford3 runs made before this round. The old point (36.6586, 4496.80) excluded 3 of them.
  - The new 2000–4000-generation runs outgrow even the widened box: up to 49 front points lie outside it.
  - Every result below is therefore also given against a box that covers every front point of every generation of every run, **(45.4944, 7536.10)**. Use that one from now on.
- **Mumford3, 1000 generations** (recomputed with the widened reference): far from converged. The criterion is not reached, and the gain is still 0.39–1.03% per 50 generations at the end.
- **Mumford3, population 200 vs 100 at equal evaluations** (2 seeds each, 400k offspring): pop 200 is **not better**.
  - Under the covering reference, pop 100 has the higher median HV at every checkpoint: +0.5% at 50k offspring, +1.9% at 400k.
  - Pop 100 also has the better extremes at 400k: best ATT 28.37–28.38 vs 28.51–28.57, best TRT 2020–2113 vs 2213–2220.
  - Under the widened reference the two are tied. Two seeds per population are too few for a test.
  - What pop 200 does buy is a steadier search. Pop 100's front fills the whole population from generation 335–411, after which crowding truncation throws away non-dominated points and HV *falls* in 650–744 of the 4000 generations. Pop 200 has 26–36 such generations.
- **The 0.1% criterion is unreliable on Mumford3.** The generation where the gain first falls below 0.1% ranges from 509 to 2093 depending on reference point and run, and two of eight run/reference combinations never stay below it. The extremes keep improving through generation 4000.
- **Against John, Mumford & Lewis (2014):** all four 400k-offspring runs **dominate both published extreme points** of their Algorithm B.
  - Their best ATT 29.50 @ 6320 is beaten by, for example, 28.415 @ 6240.
  - Their best TRT 2301 @ 36.12 is beaten by, for example, 31.953 @ 2292.
  - Best ATT over our runs is 28.367 (TRT 6698), and best TRT is 2020 (ATT 38.901).
  - Budget: our runs use 0.4 M offspring each, half of JML14's total of 0.8 M and 10× one of their 40k runs.

## Reference points

| Instance | Point | Covers | Use |
|---|---|---|---|
| Mandl | (16.3474, 249.70) | All final fronts. Only generations ≤ 43 of the 1000-generation run had any point outside (≤ 2 points). | unchanged |
| Mumford3 | (36.6586, 4496.80) | The 6 runs of the first operator experiment | superseded; `docs/demand_guided_operators.md` reports with it |
| Mumford3 | **(38.1715, 5013.80)** | All 1513 final-front points of the 40 runs before this round (both comparisons, the ablation, the 1000-generation run) | requested widening |
| Mumford3 | **(45.4944, 7536.10)** | Every front point of every generation of every run, including the four long runs below | recommended from now on |

All three Mumford3 points follow the same rule: 1.1 × the worst ATT and TRT inside their coverage.

The 10-seed operator comparison of `docs/demand_guided_operators.md` was re-scored with the widened point (38.1715, 5013.80); its conclusions do not change.
- random vs demand: HV p = 1.00.
- demand_restricted: HV −3.6% instead of −4.8%, Holm p = 0.0005 against both other variants.
- No front point falls outside.

## 1. 1000-generation runs

Reproduce:

```
python tools/convergence.py --name mandl --routes 6 --min-len 2 --max-len 8 --gens 1000 --seed 1 \
    --hv-ref 16.3474,249.70 --out results/convergence/mandl
python tools/convergence.py --analyze results/convergence/mumford3_p100_s1 --hv-ref 38.1715,5013.80
```

**The Mumford3 curve was recomputed from a rerun.** The earlier run stored only HV against the old point. `tools/convergence.py` now saves every generation's front (`fronts.json`), so HV can be recomputed for any reference point.

The seed-1, pop-100 run of section 2 makes the identical search for its first 1000 generations. Recomputed with the old point, those generations reproduce the earlier curve exactly, as do the best values, front sizes and evaluation counts. The Mumford3 column below is that run's first 1000 generations, scored against the widened point.

| | Mandl (6 routes, 2–8 stops) | Mumford3 (60 routes, 12–25 stops), widened ref | Mumford3, covering ref |
|---|---|---|---|
| 50-gen HV gain first < 0.1% | gen **259** | **not reached** in 1000 gens | gen 509 (a dip, see section 3) |
| ... and stays < 0.1% from | gen **725** | not reached | not reached |
| 50-gen HV gain over gens 900–1000 | ≤ 0.04% (0.005% at gen 1000) | 0.39–1.03% | 0.15–0.79% |
| HV at gen 100 / 200 / 500, as % of gen 1000 | 98.0 / 99.1 / 99.7 | 82.4 / 88.3 / 94.1 | 89.4 / 92.7 / 96.2 |
| Points outside the box, gens 0–1000 | ≤ 2, only up to gen 43 | 0 | 0 |
| Best ATT (its TRT), gen 1000 | 10.260 (184) | 29.187 (4558) | same |
| Best TRT (its ATT), gen 1000 | 63 (13.516) | 2455 (34.701) | same |

### Mandl

HV gains drop below 0.1% per 50 generations at generation 259. They then cross back above it several times: 0.14–0.18% around generations 350–375, 0.12% at 475 and 0.12% at 700.

These late gains come from rare jumps at the front's extremes, not from steady progress:
- ATT at TRT 63 stays at 14.283 from generation 250 to 650, then drops to 13.516 by generation 700.
- Best ATT goes from 10.281 to 10.260 between generations 425 and 950.

Such a jump moves HV by only about 0.1%, so the HV criterion barely registers improvements at the ends of the front. Ten 200-generation runs did better at both ends (10.192 and 13.480, `docs/demand_guided_operators.md`), so on Mandl several seeds beat one long run.

## 2. Mumford3: population 200 vs 100 at equal evaluations

Setup:
- Population 200 × 2000 generations against population 100 × 4000 generations, seeds 1 and 2. Both give 400k offspring.
- The runs reach about 390k **unique** evaluations each (388,808 / 390,182 for pop 100; 390,353 / 389,353 for pop 200), so the budgets are equal in evaluator calls too.
- The four runs ran concurrently with 2 workers each, so their wall-clock times are comparable with each other (5195–5447 s) but not with earlier runs.

Reproduce:

```
python tools/convergence.py --name mumford3 --routes 60 --min-len 12 --max-len 25 --pop 100 --gens 4000 --seed 1 \
    --workers 2 --hv-ref 38.1715,5013.80 --out results/convergence/mumford3_p100_s1
python tools/convergence.py --name mumford3 --routes 60 --min-len 12 --max-len 25 --pop 200 --gens 2000 --seed 1 \
    --workers 2 --hv-ref 38.1715,5013.80 --out results/convergence/mumford3_p200_s1
#   (same for --seed 2)
python tools/convergence.py --compare results/convergence/mumford3_p100_s1 results/convergence/mumford3_p100_s2 \
    results/convergence/mumford3_p200_s1 results/convergence/mumford3_p200_s2 --hv-ref 45.4944,7536.10
```

HV at equal offspring counts (each cell: seed 1 / seed 2):

| Offspring | Pop 100 (gen) | Pop 200 (gen) | HV pop 100, covering ref | HV pop 200, covering ref | HV pop 100, widened ref | HV pop 200, widened ref |
|---|---|---|---|---|---|---|
| 50k | 500 | 250 | 78323 / 79113 | 78243 / 78394 | 20247 / 20498 | 20286 / 20469 |
| 100k | 1000 | 500 | 81393 / 82222 | 80960 / 81653 | 21522 / 21749 | 21542 / 21946 |
| 200k | 2000 | 1000 | **84978 / 86412** | 83993 / 84194 | 22839 / 23387 | 22741 / 23050 |
| 300k | 3000 | 1500 | **87210 / 87600** | 86590 / 86074 | 23757 / 23777 | 23827 / 23731 |
| 400k | 4000 | 2000 | **89642 / 88387** | 87452 / 87346 | 24784 / 24205 | 24233 / 24265 |

Front extremes and size (each cell: seed 1 / seed 2):

| Offspring | Best ATT, pop 100 | Best ATT, pop 200 | Best TRT, pop 100 | Best TRT, pop 200 | Front size, pop 100 | Front size, pop 200 |
|---|---|---|---|---|---|---|
| 100k | 29.187 / 28.910 | 29.276 / 29.353 | 2455 / 2463 | 2486 / 2420 | 100 / 100 | 116 / 123 |
| 200k | 28.696 / 28.581 | 28.832 / 28.989 | 2301 / 2203 | 2388 / 2349 | 100 / 100 | 195 / 198 |
| 400k | **28.367 / 28.384** | 28.510 / 28.571 | **2020 / 2113** | 2213 / 2220 | 100 / 100 | 200 / 200 |

Points outside the widened box at 400k: pop 100 has 21 / 20 and pop 200 has 36 / 22, all at the passenger end (TRT > 5014) or the operator end (ATT > 38.17). This is why the two references disagree: the widened box cuts off much of the late passenger end, where pop 100's lead is largest.

**Interpretation**
- At an equal budget, pop 100 is at least as good as pop 200. Under the covering reference its median HV is ahead at every checkpoint (+0.5% at 50k, +0.6% at 100k, +1.9% at 200k, +1.2% at 300k, +1.9% at 400k), and it is ahead at both extremes at 400k. Under the widened reference the two are level.
- With two seeds per arm this is a direction, not a significant result.
- Pop 200 keeps twice as many trade-off solutions and a steadier front. Pop 100's front fills the population at generation 411 (seed 1) and 335 (seed 2). After that, crowding truncation drops non-dominated points, and HV falls from one generation to the next in 650 and 744 of 4000 generations. For pop 200 the front fills at generations 816 and 889, and HV falls in 36 and 26 of 2000 generations.
- If the thesis needs a dense final front (e.g. ≥ 100 alternatives to choose from), pop 200 is the better choice at no measurable cost. If the extremes and HV per evaluation matter, keep pop 100.

## 3. The 0.1%-per-50-generations criterion on the long runs

| Run | Widened ref: first < 0.1% | Widened ref: stays below from | Covering ref: first < 0.1% | Covering ref: stays below from |
|---|---|---|---|---|
| pop 100, seed 1 (4000 gens) | 1830 | 3999 | 509 | never |
| pop 100, seed 2 (4000 gens) | 2093 | 3929 | 913 | 3578 |
| pop 200, seed 1 (2000 gens) | 1648 | 1960 | 780 | 1902 |
| pop 200, seed 2 (2000 gens) | 1786 | never | 920 | 1966 |

The criterion does not give a usable stopping generation for Mumford3, for three reasons:
- **It depends on the reference point.** The covering box gives more weight to the region both fronts already cover, so relative gains are smaller and the threshold is reached roughly 1000 generations earlier.
- **HV is not monotone at pop 100.** After the front saturates, a single 50-generation window can show a small or negative gain (pop 100 seed 2 ends at −0.01%), so "first below 0.1%" is often a dip, not convergence.
- **The extremes keep improving to the last generation.** Between generations 3000 and 4000, pop 100's best TRT improves from 2181 to 2020 (seed 1).

The "stays below from" generation near the end of each run is the most defensible reading: Mumford3 has slowed to under 0.1% per 50 generations only after about 2000 (pop 200) to 3600–4000 (pop 100) generations, i.e. around 400k offspring.

## 4. Comparison with John, Mumford & Lewis (2014), Table 2, Algorithm B

JML14 report the best of 20 runs × 200 generations at pop 200: 40k offspring per run, 0.8 M in total.

| Instance | | JML14 | Ours, 1 × 1000 gens (0.1 M) | Ours, best of 4 runs × 400k offspring |
|---|---|---|---|---|
| Mandl | Best ATT (TRT) | 10.25 (212) | 10.260 (184) | – (best of 10 × 200 gens: 10.192 (214)) |
| | Best TRT (ATT) | 63 (13.48) | 63 (13.516) | – (best of 10 × 200 gens: 63 (13.480)) |
| Mumford3 | Best ATT (TRT) | 29.50 (6320) | 29.187 (4558) | **28.367** (6698), pop 100 seed 1 |
| | Best TRT (ATT) | 2301 (36.12) | 2455 (34.701) | **2020** (38.901), pop 100 seed 1 |

Comparing extremes alone is weak, because the two ends are different trade-offs. The stronger test is dominance: **every one of the four 400k runs has points that dominate both JML14 extremes.**

| Run (400k offspring) | Points dominating 29.50 @ 6320 (example) | Points dominating 2301 @ 36.12 (example) |
|---|---|---|
| pop 100, seed 1 | 40 (28.421 @ 6299) | 22 (31.953 @ 2292) |
| pop 100, seed 2 | 39 (28.415 @ 6240) | 22 (32.800 @ 2291) |
| pop 200, seed 1 | 94 (28.538 @ 6244) | 22 (32.460 @ 2298) |
| pop 200, seed 2 | 94 (28.581 @ 6230) | 21 (32.435 @ 2295) |

At 200k offspring, pop 100 seed 2 already beats both extremes (28.581 and 2203).

At JML14's own per-run budget of 40k offspring (pop 100 generation 400, pop 200 generation 200), the picture is split:
- The passenger end is level: best ATT 29.42–29.78 against their 29.50.
- The operator end is clearly behind: best TRT 2579–2611 against their 2301.

JML14's values are the best of 20 runs and ours of 4, so at equal per-run budget their Algorithm B is ahead at the operator end. The advantage at 400k comes from running much longer, not from better operators. The fair summary: with 0.4 M offspring in a single run, half of JML14's total budget, this NSGA-II reaches and dominates their published extremes on Mumford3.

## Budget recommendation

- **Mandl:** 10 seeds × 200–300 generations at pop 100. Longer single runs mainly buy rare jumps at the extremes, which more seeds deliver more reliably.
- **Mumford3:** about 400k offspring per run, i.e. pop 100 × 4000 or pop 200 × 2000 generations. That is where HV growth falls under 0.1% per 50 generations and both JML14 extremes are dominated. Pop 100 gives equal or better HV and extremes; choose pop 200 for a denser, more stable front.
- **Cost:** a 400k run takes about 1.5 h with 2 workers while 4 runs share 12 cores, or roughly 35–45 min alone with 12 workers (estimate from the earlier 0.46 s/generation).
- **Statistics:** use more seeds (≥ 5 per arm) and the covering reference (45.4944, 7536.10) for any test, and do not use the 0.1% criterion as an automatic stopping rule on Mumford3.

## Tooling notes

`tools/convergence.py` subclasses `NSGA2` for logging only and never changes the search:
- `--cache-limit` (default 100k) bounds the evaluation cache. Unbounded, four 400k runs would have needed about 4–5 GB each. Evaluation is deterministic, so evicted route sets are simply re-evaluated to the same result. Verified on Mandl with a 500-entry cache: 300 generations bit-identical in every logged column, including the unique-evaluation count, at about 3% extra time.
- `--analyze DIR --hv-ref A,T` recomputes a run's curve for another reference point from `fronts.json`.
- `--compare` prints runs side by side at equal offspring counts.
