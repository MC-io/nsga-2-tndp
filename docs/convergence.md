# Convergence: one long run per instance

One run per instance: 1000 generations, pop 100, seed 1, `--operators random`.

Hypervolume is computed every generation against the **fixed** reference points of `docs/demand_guided_operators.md`:
- Mandl: (ATT 16.3474, TRT 249.70).
- Mumford3: (ATT 36.6586, TRT 4496.80).

**Criterion:** the relative HV gain over the previous 50 generations, (HV(g) − HV(g−50)) / HV(g−50) < 0.1%. For each instance I report the generation where this first happens, and the generation from which it holds for the rest of the run.

Reproduce:

```
python tools/convergence.py --name mandl --routes 6 --min-len 2 --max-len 8 --gens 1000 --seed 1 \
    --hv-ref 16.3474,249.70 --out results/convergence/mandl
python tools/convergence.py --name mumford3 --routes 60 --min-len 12 --max-len 25 --gens 1000 --seed 1 \
    --workers 0 --hv-ref 36.6586,4496.80 --out results/convergence/mumford3
```

`tools/convergence.py` only adds logging to NSGA-II; it does not change the search. Two checks confirm this:
- Mandl at generation 200 equals the 200-generation regression run: 10.281 @ 177, 63 @ 14.588, front of 48.
- Mumford3 at generation 100 equals seed 1 of the 10-seed comparison: 30.307 @ 3165, HV 11012.2.

## Results

| | Mandl (6 routes, 2–8 stops) | Mumford3 (60 routes, 12–25 stops) |
|---|---|---|
| 50-gen HV gain first < 0.1% | gen **259** | **not reached** in 1000 gens |
| ... and stays < 0.1% from | gen **725** | not reached |
| 50-gen HV gain at the end | 0.005% (gen 1000) | 0.52–0.90% over gens 900–1000 |
| HV at gen 100 / 200 / 500, as % of gen 1000 | 98.0 / 99.1 / 99.7 | 79.9 / 86.8 / 93.4 |
| Best ATT (its TRT), gen 1000 | 10.260 (184) | **29.187** (4558) |
| Best TRT (its ATT), gen 1000 | 63 (13.516) | 2455 (34.701) |
| Best-passenger d0 / d1 / d2 / d_un | 95.83 / 4.05 / 0.13 / 0.00 | 34.94 / 60.57 / 4.49 / 0.00 |
| Front size at gen 1000 | 74 | 100 (= pop size since gen 411) |
| Run time / unique evaluations | 67 s / 83,322 | 461 s (12 workers) / 97,284 |

### Mandl

HV gains drop below 0.1% per 50 generations at generation 259. They then cross back above it several times: 0.14–0.18% around generations 350–375, 0.12% at 475 and 0.12% at 700.

These late gains come from rare jumps at the front's extremes, not from steady progress:
- ATT at TRT 63 stays at 14.283 from generation 250 to 650, then drops to 13.516 by generation 700.
- Best ATT goes from 10.281 to 10.260 between generations 425 and 950.

Such a jump moves HV by only about 0.1%, so the HV criterion barely registers improvements at the ends of the front.

### Mumford3

Mumford3 is far from converged at 1000 generations. HV still grows 0.5–0.9% per 50 generations, close to linearly, and both extremes keep improving: best ATT goes from 29.553 at generation 500 to 29.187 at 1000, best TRT from 2574 to 2455.

Two effects limit what this run shows:
- **The front fills the population.** From generation 411 the whole population (100) is non-dominated, so crowding truncation decides what survives. A larger population, such as the literature's 200, is the obvious thing to test.
- **The front outgrows the reference box.** From generation 687 the passenger end lies beyond the reference TRT of 4496.8, so it is not counted. At generation 1000, 3 front points lie outside the box, including the best-ATT solution (29.187 @ 4558), so the HV figures slightly understate late progress.

## Comparison with John, Mumford & Lewis (2014), Table 2, Algorithm B

JML14 report the best over 20 runs × 200 generations at pop 200, i.e. 0.8 M evaluations. Ours is **one run** of 1000 generations at pop 100, i.e. 0.1 M offspring.

| Instance | | JML14 | Ours, 1 × 1000 gens | Ours, best of 10 × 200 gens (`docs/demand_guided_operators.md`) |
|---|---|---|---|---|
| Mandl | Best ATT (TRT) | 10.25 (212) | 10.260 (184) | 10.192 (214) |
| | Best TRT (ATT) | 63 (13.48) | 63 (13.516) | 63 (13.480) |
| Mumford3 | Best ATT (TRT) | 29.50 (6320) | **29.187** (4558) | 29.877 (3560), 10 × 100 gens |
| | Best TRT (ATT) | 2301 (36.12) | 2455 (34.701) | 2717 (32.484), 10 × 100 gens |

- **Mandl:** the long run matches JML14 to within 0.01 in ATT, at a lower TRT, and is 0.036 behind at the operator end. Ten 200-generation runs do better than one 1000-generation run at both ends: 10.192 and 13.480. On Mandl, restarts with different seeds find the rare extreme solutions more reliably than running one seed for longer.
- **Mumford3:** the long run **beats JML14's best ATT** (29.187 vs 29.50), at a lower TRT (4558 vs 6320), using 1/8 of the evaluations. It is still 154 minutes behind at the operator end (2455 vs 2301), and that end was still improving, by 20 TRT in the last 50 generations.

The usual caveats apply: these are front extremes, from a single seed.

## Budget recommendation

- **Mandl:** 200–300 generations reach 99.1–99.3% of the 1000-generation HV. More generations mainly buy rare jumps at the extremes, which multiple seeds deliver more reliably. A standard of 10 seeds × 300 generations would be ample.
- **Mumford3:** at least 1000 generations, and probably several thousand. Even then the 0.1% criterion is not in sight; the gain rate would have to fall 5–9×. Before spending that budget, test pop 200: the population is saturated with non-dominated solutions from generation 411.
- Both conclusions rest on a single seed per instance. A second seed per instance would show how much the convergence generation varies.
- When runs extend the Mumford3 front past TRT 4496.8, a wider fixed reference is needed for future comparisons. Changing it makes HV values incomparable with `docs/demand_guided_operators.md`.
