# Stop 4: series and summability. Predictions

Written 2026-12-10 before any stop-4 code existed. Expected numbers: data/expected/stop-04.json.
From memory. This stop is kept small on purpose: its link to stop 3 is thin (3 cross-references,
all about summability on groups).

## What will be built

The expansions of stop 3 are infinite series, and an infinite series need not converge. Summability
is the study of when it does, and of averaging methods that make it behave. Three things are measured
on the spheres of dimension 1 to 6 (dimension 3 is the group SU(2), where the expansion is the
character expansion of stop 3):

1. Size of the kernels. For plain partial sums and for Cesaro averages of order delta, the
   L1 norm of the kernel at N = 16 to 512 (the "Lebesgue constant": bounded norm means the method works
   for every continuous function).
2. Sign of the kernels (a non-negative kernel cannot overshoot).
3. One test function: the indicator of a cap of radius pi/3. Its partial sums near the jump (Gibbs
   overshoot) and at the centre of the cap (Pinsky's phenomenon), up to N = 1024.

The number of harmonics of each degree is taken from stop 3's table where it has the sphere.

## Predictions

- S0. Stop 3's harmonic dimensions equal the ones used here, for every sphere and degree both have.
- S1. Plain partial sums: the norm grows like N to the power (n-1)/2 on the n-sphere for n >= 2 (fitted
  exponent within 0.07). On the circle it grows like (4/pi^2) ln N: doubling N adds 0.2809 (within 0.005).
- S2. Cesaro averages of order delta: fitted exponent max((n-1)/2 - delta, 0), within 0.07. So the
  norm is bounded exactly when delta is above the critical index (n-1)/2; at the critical index it grows
  like a logarithm.
- S3. The Cesaro kernel of order n is non-negative for every N tested. At order n-1 it takes negative
  values for some N. (Less sure of the second half.)
- S4. Gibbs: on the circle and the 2-sphere, the largest value of the partial sums near the jump tends
  to 1.0894899 (within 0.002 and 0.01 at N = 512).
- S5. At the centre of the cap, the error of the partial sums has size N to the power (n-3)/2: it dies
  out on the circle and the 2-sphere, keeps oscillating without dying on the 3-sphere, and grows from
  dimension 4 (fitted exponent within 0.15).
- S6. Heat (Abel-type) summation, which damps degree k by exp(-t k(k+n-1)) with stop 3's eigenvalues,
  has a non-negative kernel of total mass 1.

## Borrowed theorems

Fejer (1900); Lebesgue constants; Kogbetliantz on Cesaro means of Laplace series (critical index, and
positivity at order n); the Wilbraham-Gibbs constant; Weyl on the Gibbs phenomenon on the sphere;
Pinsky's phenomenon.

## What would count as a failure

A fitted number outside its stated tolerance. Tolerances are fixed here. A check on no rows fails.

## Amendment 1 (2026-12-10, written after the first judge run, before the new run)

What happened: S2 failed on one row of 30. On the 6-sphere at the critical index (delta = 2.5) the
norm was to grow like a logarithm, which I tested as "each doubling of N adds the same amount, within
25%". From N = 64 to 512 the three doublings added 0.101, 0.118, 0.130: a ratio of 1.29. The 5-sphere
passed at 1.18. S2 stays failed as registered.

Diagnosis (a reading after the fact, not a result): the amounts are still climbing towards a constant,
more slowly in higher dimension, so N = 512 is too early there.

New prediction S2b, for all six spheres at their critical index, extending N to 1024 and 2048:
- the two new doublings (512 to 1024, 1024 to 2048) add amounts within 10% of each other;
- the amount added keeps rising, but by less at each step, over the last three steps.

If S2b fails, the logarithm claim for the higher spheres is not supported by this data.
