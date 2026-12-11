# Stop 29 report: functional analysis

2026-12-11. Predictions: docs/stop-29-predictions.md (commit 7f65184, before any code; amendment 1, three
corrected decimals, commit 2eba9fc, before any code). Verdicts: data/functional/judge.json. Sources:
docs/sources.md rows 592 to 614.

## Result

5 of 5 held. No prediction's content was changed. The judge's first run did not say so: it marked F3
failed, through a test of my own (slip c below).

| | Prediction | Result |
|---|---|---|
| F1 | The 23 regular polytopes as unit balls: polars, volume products, radius ratios, facets through a corner | held (23 rows) |
| F2 | Khinchin's inequality by exact enumeration; central slices of the unit cube | held (18) |
| F3 | Best constants on [0, 1]: norm of u against norm of u'; largest value of u | held (19), after my check was replaced twice |
| F4 | Tight frames from the polytopes, equiangular lines, Hilbert's determinants, Muntz's distances | held (52) |
| F5 | Lebesgue constants of Fourier sums and of interpolation; Runge's example | held (12) |

Three slips of mine, on the record (imprecision 22). None changed what was predicted.

a. Three decimals in the committed text stood beside correct formulas but were wrong: sqrt 5 (115/192)
   is 1.339312, not 1.339292; the second Muntz distance is 0.113479, not 0.113487; sqrt(coth 1) rounds
   to 1.1458775, not 1.1458776. Found by evaluating the formulas again, noted as amendment 1 before any
   code. This is the second stop running with a mis-typed decimal; from now on I take every decimal
   in a predictions file from the machine, not from hand arithmetic.
b. My tool rounded the equations of a hull's facets to 8 decimals. That moved the polar's corners by
   2e-8, and for the 600-cell the polar of the polar came out with wrong points. Seen in the first
   build's output; the rounding is now used only to tell facets apart.
c. The kernel in F3 (c). I first used one polynomial basis on [0, 1]. The kernel K(., x) has a kink at
   x, and the basis had not converged inside the interval: 1.0764 at the middle against the predicted
   1.0820. I then added |y - x| times polynomials; that basis is nearly dependent and was good to
   1.5e-8 only. The judge's first run marked F3 failed on a test I had added (agreement on 201 points
   to 1e-8), while the two numbers the prediction states held (to 3e-12 at the ends and 5e-10 at the
   middle). The third method, polynomials on each side of x joined continuously, agrees with the
   closed form to 9e-16 on all 201 points. All three sets of errors are in the build log.

What each check is worth. Recalled values met by computation: Khinchin's constant, Ball's sqrt 2, the
four diagonal slices, Hilbert's determinants, the first Fourier Lebesgue constant and the limit 0.9894,
the Chebyshev constant 2.90. One recalled value was a little off: I remembered 10986.53 for 21 equally
spaced points and the computation gives 10986.71, inside my tolerance of 0.5. Worked out by hand before
the build: the simplex's volume product, the facets through a corner, the best constants sqrt(x(1 - x))
and sqrt(coth 1), the tight-frame constants. F1 (b) to (d) test theorems against stop 1's coordinates
and stop 6's ball volumes; F4 (c) is exact arithmetic.

No self-test was run before the build.

## What was built (data/functional/)

- polar_bodies (23). khinchin (5), cube_slices (9), random_slices (4).
- string_constants (3), sup_constants (5), h1_kernel (11).
- frames (23), lines (21), hilbert_determinants (5), muntz_distances (3).
- fourier_lebesgue (6), interpolation_lebesgue (6).

## The pieces, in plain terms

A norm is a way of measuring size, and its unit ball is a shape. Measuring by the largest coordinate
gives the cube; by the sum of the coordinates, the cross-polytope; by Pythagoras, the round ball.
Functional analysis is the study of such shapes when the number of dimensions is large or infinite.

Duals. Every norm has a dual norm, whose unit ball is the polar body. For a polytope the polar is the
dual polytope: the cube's is the cross-polytope, the dodecahedron's the icosahedron, and the simplex
and the 24-cell are their own. Taking the polar twice gives the shape back (to 3e-14). The volume of
a body times the volume of its polar does not depend on scale. It is 4^d/d! for the cube and
cross-polytope, the conjectured least value for symmetric bodies, and the square of the ball's
volume at most. The other symmetric regular polytopes lie between: 14.08 for the icosahedron and
dodecahedron (between 10.67 and 17.55), 16 for the 24-cell and 22.06 for the 600-cell and 120-cell
(between 10.67 and 24.35). How far a body is from round is the ratio of the smallest ball round it to
the largest inside: d for the simplex and sqrt d for the cube and cross-polytope, the worst cases
John's theorem allows; 1.258 for the icosahedron, 1.080 for the 600-cell.

The cube sliced. Cut the unit cube through its centre by a flat sheet in any direction. The slice is
never smaller than 1 and never larger than sqrt 2, in any number of dimensions. Along a face it is 1;
across two opposite edges sqrt 2; perpendicular to the long diagonal 1.2990 (a hexagon) in three
dimensions, 4/3, 1.3393, 1.3472 in four, five and six. Among 4,000 random directions the slices ran
from 1.0006 to 1.3996. Khinchin's inequality is the same fact in other clothes: the average size of a
sum of numbers with random signs is at least 1/sqrt 2 of its root-mean-square.

Best constants. How large can a function on [0, 1] be compared with its slope? If it vanishes at both
ends its norm is at most 1/pi times the norm of its derivative; if only at one end, 2/pi; both numbers
are stop 24's. Its largest value is at most half the norm of the derivative, and at the point x at
most sqrt(x(1 - x)): the tent function with its peak at x is the extreme case. Without end conditions,
measuring the function and its slope together, the largest value is at most 1.1459 times the norm, and
the extreme case sits at an end.

Frames. The corners of every regular polytope, as vectors from the centre, form a tight frame: any
vector can be rebuilt from its inner products with them as if they were an orthonormal basis, up to one
constant. Six lines through the corners of the icosahedron all meet at the same angle (cos = 0.4472),
the most that three dimensions allow, and they reach Welch's bound; so do the cube's four diagonals and
every simplex. The dodecahedron's ten lines do not.

Distances between powers. In the space of functions on [0, 1] the powers 1, x, x^2, ... are nearly
parallel: the determinant of their inner products is 1/266716800000 already for five of them. How far
x^m lies from the span of other powers is an exact product; x is at distance 0.1135 from the span of
1, x^4, x^16, x^64, x^256 and can never be reached with such thinly spread powers, while from 1, x^2,
..., x^12 it is at distance 0.0008 (Muntz).

Unbounded families. The n-th Fourier sum is a bounded operation on continuous functions, but its
bound grows like (4/pi^2) log n: 1.436, 2.223, 3.139, 4.070 for n = 1, 10, 100, 1000. That is why some
continuous function has a divergent Fourier series. Polynomial interpolation is far worse at equally
spaced points: the bound is 10,987 for 21 points, against 2.90 at Chebyshev's points, and Runge's
function 1/(1 + 25 x^2) is then missed by 59.8 instead of 0.015.

## Joins to earlier stops

- Stop 1: the coordinates and f-vectors of the 23 regular polytopes. Stop 6: volumes of unit balls.
- Stop 22: its seven sets of states are tight frames (first frame potential = 1/dimension, to 4e-16).
- Stop 24: 1/pi^2 and 2/pi, the Volterra matrix, the string's kernel on the diagonal.

## Not predicted, read from the data

- The 24-cell's volume product is 16 to ten digits.
- Lines through opposite corners: the tesseract's 8 and the 24-cell's 12 meet at 60 and 90 degrees
  only; the 600-cell's 60 at 36, 60, 72 and 90 degrees; the cross-polytopes' are orthogonal.
- Random slices of the cube bunch up as the dimension grows: mean 1.193, 1.231, 1.260, 1.277 in
  dimensions 3 to 6, with the largest seen falling from 1.400 to 1.344.
- Khinchin over 100,000 random vectors in 8 dimensions: means from 0.7487 to 0.9955.
- The Fourier constant minus (4/pi^2) log(2n + 1): 0.99074, 0.98991, 0.98953, 0.98946, 0.989432,
  0.9894313 for n = 1, 2, 5, 10, 100, 1000.
- Lebesgue constants for 5, 11, 21 points: 2.21, 29.9, 10986.7 equally spaced; 1.99, 2.49, 2.90
  Chebyshev. Runge errors: 0.438, 1.916, 59.82 against 0.402, 0.109, 0.0153.
- The distance from x^5 to the cubics is 0.011965.

## Limits

1. Finite dimensions and one interval. No weak topologies, no distributions, no Banach algebras; the
   Banach-Mazur distance between the cube and the cross-polytope was not computed.
2. The volume products of the four other symmetric polytopes are computed, not predicted as numbers.
   Mahler's bound is a theorem in three dimensions only; in four it is a conjecture that these
   examples satisfy.
3. "Circumradius over inradius" equals John's ratio only because the regular polytopes' best
   ellipsoids are balls; no ellipsoid was optimised.
4. Slices: 9 named directions and 4,000 random ones; the bounds 1 and sqrt 2 are met, not proved.
5. Lebesgue functions are maximised on a grid of 2,000 points between neighbouring nodes.
6. Not found in a source (rows 595, 598, 603, 604, 613): the simplex's volume product, the limit for
   equal coefficients, the two best constants for the largest value, the figure for 21 equally spaced
   points.

## Reproduce

    uv run python -m atlas.stop29.build   # about 4 seconds; needs the data of stops 1, 6, 20, 22, 24 and the tools of stops 24, 25
    uv run python -m atlas.stop29.judge
