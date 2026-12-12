# Stop 52 report: numerical analysis

2026-12-12. Predictions: docs/stop-52-predictions.md (commit 036874f, before any code). No amendment.
Verdicts: data/numerics/judge.json (first run: data/numerics/judge_first_run.json). Sources: docs/sources.md rows 1051 to 1068.

## Result

4 of 6 held. N2 and N5 FAILED and are kept, both on bounds I wrote without deriving them (imprecision 42):
- N2: conjugate gradients did stop after exactly stop 41's number of distinct eigenvalues on all 23 graphs (residual below
  2e-13), but I also said the residual one step earlier stays above 1e-4; on the 120-cell it was already 3.6e-6.
- N5: the leapfrog's errors drop by 4.02, 4.01, 4.00 per halving and its energy error stays put, and Runge-Kutta 4's energy
  drifts tenfold from period 100 to 1,000 as predicted; but RK4's error ratios were 19.5, 17.9, 17.0, still approaching 16,
  and I had put the last two within 10%.
- N4 held after a reported fix of my judge: the first run demanded that the grid's largest Lebesgue value not exceed the
  value at x = 1 by more than 1e-12, a tolerance the prediction did not state. On four of 200 rows it did, by 2e-12 to
  1e-11. Checked exactly with fractions, the cause is that the floating-point nodes are not quite symmetric, so the value
  at x = -1 is 1.7e-12 larger than at +1 (n = 80); the check now allows 1e-9 relative.
- Before the commit I caught that N1's first threshold (misses by more than 1e-6) was wrong: 12-point Gauss-Legendre misses
  x^24 by only 1.8e-7.

| | Prediction | Result |
|---|---|---|
| N1 | Gauss-Legendre exact to 2n - 1; stop 43's 23 polytopes exact on the sphere to their strengths, and no further | held (35) |
| N2 | Conjugate gradients stop after stop 41's count of distinct eigenvalues, not one step before | FAILED (23) |
| N3 | Newton order 2, secant order the golden ratio; Newton basins a third each | held (4) |
| N4 | Chebyshev interpolation of Runge's function decays like rho^(-n); Lebesgue constants within Rivlin's bounds | held (254), after a judge fix |
| N5 | Kepler orbit: RK4 order 4, leapfrog order 2, leapfrog energy bounded, RK4 energy drifting | FAILED (2,008) |
| N6 | Hilbert matrices: kappa_1(H_3) = 748, growth ratio near (1 + sqrt 2)^4 | held (15) |

What each check is worth. N1 (b) is a second, independent route to stop 43's design strengths (monomials instead of
Gegenbauer sums): all 23 agree, exact to 1.6e-15 up to the strength and missing by at least 7.6e-5 one degree above. N2's
main claim is sharp: the residual falls from at least 3.6e-6 to below 2e-13 in one step, exactly at stop 41's counts, even
for the 120-cell's 27. N3 in 600-digit arithmetic: Newton's order 2.000000, the secant's 1.61811 against 1.61803. N4:
decay 0.198578 per degree against ln rho = 0.198690. N6 in exact fractions up to n = 61.

## What was built (data/numerics/)

- gauss_legendre (12), sphere_rules (23), conjugate_gradients (23, with every residual), orders (Newton and secant, every
  step), interpolation (54), lebesgue (200), kepler_order (8), kepler_energy (2,000), hilbert (15); build_log.json.

## The pieces, in plain terms

- Quadrature: averaging a function over a few well-chosen points. The corners of stop 43's polytopes, used as sample points
  on a sphere, give exact averages of every polynomial up to their strength: the 600-cell's 120 corners up to degree 11.
- Conjugate gradients solve a linear system in steps; on a polytope's network they finish in exactly as many steps as the
  network has distinct vibration frequencies (stop 41), because each step can only remove one frequency.
- Newton's method doubles the number of correct digits each step; the secant method multiplies them by the golden ratio.
- Interpolating Runge's bump through evenly spaced points goes wild as the degree rises (error 100,000 at degree 40);
  through Chebyshev points it converges, losing a factor 1.22 of error per degree, fixed by where the function's poles sit.
- Stepping a planet round its orbit: Runge-Kutta 4 is accurate but slowly loses energy; the leapfrog is cruder but keeps
  the energy error from growing over 1,000 orbits.
- Hilbert matrices are the classic badly conditioned matrices: each size up multiplies the condition number by about 34.

## Joins to earlier stops

- Stop 43's design strengths (a second route), stop 41's and stop 20's distinct eigenvalue counts, stop 28's Kepler orbits,
  stop 33's golden ratio (the secant order), stop 1's corners for every graph and sphere rule.

## Not predicted, read from the data

- The secant order estimates oscillate around the golden ratio: 1.6167, 1.6186, 1.6178, 1.6181.
- Equally spaced interpolation errors of Runge's function: 1.9, 60, 2,388, 104,668 at degrees 10, 20, 30, 40. Chebyshev:
  1.5e-2, 5.4e-6, 1.9e-9 at degrees 20, 60, 100.
- The Chebyshev Lebesgue offset falls from 0.97294 (n = 1) to 0.96252 (n = 200), just above Rivlin's limit 0.962523.
- Hilbert 1-norm condition numbers: 27, 748, 28,375 for n = 2, 3, 4; 8.4e89 at n = 60.

## Limits

1. Monomial checks only up to one degree above each strength.
2. One right-hand side per graph for conjugate gradients; one shift (0.01).
3. One test function for convergence orders; one Kepler eccentricity (0.6).
4. Lebesgue constants only for Chebyshev points of the first kind.
5. Not found in a source (rows 1052, 1054, 1059, 1061, 1068): the Gauss remainder, the sphere's monomial averages, the
   basin shares, the Bernstein-ellipse rate, kappa_1(H_3). All are covered by computation.

## Reproduce

    uv run python -m atlas.stop52.build   # about 3 seconds; needs the data of stops 1, 41 and 43
    uv run python -m atlas.stop52.judge
