# Stop 43 report: statistics

2026-12-12. Predictions: docs/stop-43-predictions.md (commit ec5b77d, before any code). No amendment.
Verdicts: data/statistics/judge.json. Sources: docs/sources.md rows 886 to 897.

## Result

6 of 6 held, on the first build, with no change to any tool and no slip to record.

| | Prediction | Result |
|---|---|---|
| T1 | The 23 polytopes' corners as spherical designs; the link to stop 35's gravity | held (23 rows) |
| T2 | Cramer and Rao: the normal mean, the exponential rate, Cauchy's median | held (4) |
| T3 | The bootstrap's standard error; the percentile interval's coverage | held (2) |
| T4 | Dice shaped as the five solids and Pearson's statistic | held (5) |
| T5 | The German tank problem | held (1) |
| T6 | Marchenko and Pastur's law for a sample covariance | held (1) |

What each check is worth. T1 is exact in the sense that matters: below the strength every Gegenbauer
sum is below 8e-17, and the first one that is not zero is 0.0075 (120-cell) or larger; for the five
solids a second method, averaging every monomial, gives the same strengths. The join to stop 35 is
an identity I had not seen before this stop: the far field of a solid's gravity differs from a point
mass first at the degree where its corners stop being a design. T2 to T6 are statistical; every
tolerance was met with room (the worst: Cauchy's efficiency 0.7% from 8/pi^2 where 5% was allowed;
the dice variances within 0.8% where 3% was allowed). T3 (b) was only an inequality (below 93.5%) and
came out at 90.3%.

No self-test was run before the build.

## What was built (data/statistics/)

- designs (23), cramer_rao (4), dice (5).
- build_log.json holds the bootstrap, the German tank and the Marchenko-Pastur figures.

## The pieces, in plain terms

The corners as a sample of the sphere. The corners of a regular polytope, pushed out to the sphere,
average low-degree polynomials exactly as the whole sphere does. Up to degree 2 for every simplex,
3 for every cross-polytope and cube, 5 for the icosahedron, dodecahedron and 24-cell, and 11 for the
600-cell and the 120-cell. The 120 corners of the 600-cell can stand in for the sphere when
integrating any polynomial up to degree 11. The same number decides how soon a solid's gravity
betrays its shape: one degree later (stop 35).

How well can a parameter be known. With ten normal observations the mean's variance is 0.1, the
least Cramer and Rao allow. For an exponential rate the best unbiased estimator has variance 1/8,
above the bound 1/10. For Cauchy's law, which has no mean, the median still works, at 81% of the
bound's efficiency.

The bootstrap. Resampling a sample of 30 gives the mean's standard deviation as the plug-in formula
does, to 0.3%. But its 95% percentile interval for the mean of 20 skewed values caught the truth only
90% of the time.

Dice. A fair 4-, 6-, 8-, 12- or 20-sided die rolled 60 times gives Pearson's statistic averaging
k - 1, with variance 2(k - 1)(59/60), as the exact formula says, not the 2(k - 1) of the textbook
limit.

Counting tanks. If 15 serial numbers are seen out of 1,000, the largest plus a fifteenth of it less 1
estimates the total without bias, with a standard deviation of 62.

Random covariance. The sample covariance of 500 independent unit variables observed 2,000 times has
eigenvalues not all near 1 but spread from 0.26 to 2.25. That is Marchenko and Pastur's (1 -+ 1/2)^2,
and their histogram follows the law to 0.006.

## Joins to earlier stops

- Stop 20's 23 polytopes (stop 1's corners); stop 35's far-field exponents; stop 1's face counts for
  the dice.

## Not predicted, read from the data

- The first non-zero Gegenbauer sum, a measure of how far each set is from being one degree better:
  0.556 (tetrahedron), 0.583 (octahedron), 0.259 (cube), 0.440 (icosahedron), 0.136 (dodecahedron),
  0.143 (24-cell), 0.077 (600-cell), 0.0075 (120-cell).
- The bootstrap interval's coverage, 90.3% +- 0.7%.
- The sample covariance's smallest and largest eigenvalues sit 0.007 and 0.002 inside the law's edges.

## Limits

1. Designs of the regular polytopes only; strengths found up to 13.
2. One sample size and one law for each statistical check.
3. Not found in a source (rows 888, 889, 891, 893): the strengths of the simplices, cubes,
   dodecahedron, 24-cell, 600-cell and 120-cell, the link to gravity, the exponential estimator's
   variance, the bootstrap identity. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop43.build   # about 3 seconds; needs the data of stops 1, 20, 35
    uv run python -m atlas.stop43.judge
