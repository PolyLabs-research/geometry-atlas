# Stop 43: statistics. Predictions

Written 2026-12-12 before any stop-43 code existed. Expected numbers: data/expected/stop-43.json. From memory
and hand reasoning. Every number below was produced by a script from the formula beside it (recalled
constants are marked), and I read the script's output before committing. Nothing of stop 43 had been
computed. Tables read in full and used here: stop 20's list of 23 polytopes, stop 35's gravity table
(the exponents of the far field), stop 1's solids (their face counts for dice).

## What will be built

1. The corners of the 23 polytopes as designs on the sphere.
2. Fisher information and Cramer and Rao's bound.
3. The bootstrap.
4. Dice shaped as the five solids, and the chi-square statistic.
5. The German tank problem.
6. Eigenvalues of a sample covariance (Marchenko and Pastur).

## Predictions

- T1. A set of points on the unit sphere is a t-design if it averages every polynomial of degree up to t as
  the whole sphere does; its strength is the largest such t (tested by the sums over pairs of Gegenbauer
  polynomials, which all vanish up to t, Delsarte, Goethals and Seidel; and, for the five solids, by
  averaging every monomial). The corners, centred and scaled: strength 2 for every simplex, 3 for every
  orthoplex and every cube, 5 for the icosahedron, the dodecahedron and the 24-cell, 11 for the 600-cell and
  the 120-cell (the last three recalled). For the five solids the strength is one less than stop 35's far-field
  exponent of gravity, rounded: 2 (tetrahedron), 3 (octahedron), 3 (cube), 5 (icosahedron), 5 (dodecahedron).
- T2. (a) Samples of 10 from a normal law with variance 1: the mean's variance is 0.1, the Cramer-Rao bound
  (200,000 samples; within 2%). (b) From an exponential law with rate 1: the unbiased estimator 9/(sum of the
  10) has variance 1/8, above the bound 1/10 (within 2%). (c) Cauchy's law: the median of 1,001 has variance
  pi^2/(4 n), so its efficiency against the bound 2/n is 8/pi^2 = 0.810569 (20,000 samples; within 5%).
- T3. (a) For a sample of 30 from an exponential law, the standard deviation of the mean over 100,000
  resamples is sqrt(s^2/n) with s^2 the mean squared deviation (within 1%). (b) The 95% percentile interval
  for the mean of 20 such values (2,000 resamples) covers the true mean less often than 93.5% of the time
  (2,000 samples).
- T4. Fair dice with 4, 6, 8, 12, 20 faces (stop 1's solids), 60 rolls, 100,000 experiments each: the
  chi-square statistic has mean k - 1 (within 4 standard errors) and variance 2(k - 1)(1 - 1/n) (within 3%):
  5.9000, 9.8333, 13.7667, 21.6333, 37.3667.
- T5. Serial numbers 1 to 1,000, 15 drawn without replacement: m + m/k - 1 (m the largest) is unbiased (mean
  within 4 standard errors of 1,000) with variance (N - k)(N + 1)/(k(k + 2)) = 3866.608 (within 2%;
  200,000 draws).
- T6. 2,000 observations of 500 independent standard normal variables: the sample covariance's eigenvalues
  lie in [0.23, 2.30] (Marchenko and Pastur's edges 0.2500 and 2.2500), their mean is 1
  and their mean square 1 + 500/2000 = 1.25 (each within 0.01), and their distribution is within 0.02 of
  Marchenko and Pastur's in the largest difference of distribution functions.

## Borrowed theorems

Delsarte, Goethals and Seidel; the designs of the regular polytopes (Goethals and Seidel; Bannai); Fisher,
Cramer and Rao; Efron's bootstrap; Pearson; the German tank estimator; Marchenko and Pastur.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated.
