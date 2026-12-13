# Stop 25 report: integral equations

2026-12-11. Predictions: docs/stop-25-predictions.md (commit fe28962, before any code).
Verdicts: data/integraleq/judge.json. Sources: docs/sources.md rows 473 to 511.

## Result

6 of 7 held. J6 failed on one clause and is reported as failed. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| J1 | The string's kernel: Fredholm determinants (from stop 24's traces, from the trapezoid rule, from the Legendre matrices), the resolvent, the alternative, Neumann's series | held (165 rows) |
| J2 | Nystrom's method on a smooth and a kinked kernel; Love's equation | held (24) |
| J3 | Abel: the half-integral, equal descent times on the cycloid, projections of spheres, inversion | held (70) |
| J4 | The double layer on an ellipse (spectrum, Dirichlet's problem); the single layer on spheres of dimension 1 to 6 | held (121) |
| J5 | Symm's equation on the regular polygons: capacity, conformal radius, corner exponents | held (12) |
| J6 | Capacity of the five regular solids: the cube's value, bounds, two orderings, face-centre density | **failed** (21): one ordering is wrong |
| J7 | Half-line equations: the value at the wall for three kernels and for Toeplitz matrices; Chandrasekhar's H-function and Hopf's constant | held (30) |

The failure. J6 (c) said that the capacity divided by the surface radius sqrt(S/(4 pi)) rises in the
order tetrahedron, cube, octahedron, dodecahedron, icosahedron. It does not: the values are 0.9611,
0.9561, 0.9703, 0.9725, 0.9828. The tetrahedron stands above the cube. The gap (0.005) is far beyond
the uncertainty of the numbers (about 0.0001). I had marked this ordering as a guess from roundness; the guess was
wrong at its sharpest end. The other clauses of J6 held: the cube's capacity 0.660674 (recalled 0.6607;
the literature has 0.6606782), all four bounds for all five solids, the ordering by the volume radius
(1.1732, 1.0650, 1.0552, 1.0192, 1.0140), the ratio below 1 for all five, and the face-centre density
below the mean.

Two slips of mine in the code, on the record (imprecision 18). Neither touched a prediction. (a) In the
half-line equation I wrote the kernel's mass beyond the last cell as 1 - K where K was meant; I found it
on re-reading, before the first run. (b) In the integral that gives the H-function from its symbol I
formed 1 - w (1 - x^2/3 + ...), which rounds to 0 for w = 1 and tiny x; the first build stopped there on
the logarithm of 0, after its first six parts had run. Rewritten as (1 - w) + w (x^2/3 - ...).

One place where the build does not follow the wording of the predictions. J3 (b) said the descent times
would be found "by integrating the motion". The table's times are the integral of ds/v along the curve,
by quadrature. For the five cycloid rows the equation of motion was also integrated step by step; the two
agree to 4e-12.

What each check is worth. Recalled digits met by computation: Love's four values (J2 c), the cube's
capacity (J6 a), H(1) = 2.9078 and Hopf's constant 0.710446 (J7 c). Worked out by hand before the build:
the determinant coefficients from stop 24's traces, the sine formula for the trapezoid determinant, the
residual sqrt 2/(2 pi), the ellipse's eigenvalues, the constant B(1/2, d/2) of the projections, the
solution for the exponential kernel, the first entry 1/sqrt(G(1 - w)) for Toeplitz matrices. J5 tests a
recalled Gamma-function formula against a numerical solution, and stop 19's conformal radii (from the
Schwarz-Christoffel map) against a wholly different method. J6 b tests two recalled inequalities. Most
of J1, J3 and J4 are theorems: what they test is my code and the tables of stops 6 and 24.

Before the build (after the predictions were committed) the self-test showed only that the tools work:
the potential of a triangle against brute-force quadrature (15 digits, at six points), the logarithmic
integral over a segment (15 digits), the Legendre functions, the cutting of a triangle, and the symmetry
groups of the five solids (24, 48, 48, 120, 120 elements). It also showed that stop 1's coordinates have
edge 2, not 1; the build scales them to edge 1 and checks the circumradius against stop 1's table.

## What was built (data/integraleq/)

- fredholm_coefficients (4), trapezoid_inverse (3), trapezoid_determinants (12), fredholm_determinants
  (12), resolvent (12), alternative (2), neumann (120).
- nystrom_smooth (8), nystrom_kinked (12), love (4).
- abel_powers (12), abel_squared (3), descent_times (11), abel_projections (24), abel_inversions (20).
- ellipse_spectrum (27), ellipse_dirichlet (16), sphere_single_layer (78).
- polygon_capacity (10), segment_capacity (2).
- solid_capacity_levels (16), solid_capacities (5).
- half_line (6), half_line_exponential (8), toeplitz_wall (4), h_function (9), h_moments (3).

## The pieces, in plain terms

An integral equation asks for a function that appears under an integral sign. This stop takes the four
classical kinds and ends on the atlas's own shapes.

Fredholm's theory on a string. The kernel G of stop 24 (the response of a stretched string to a push at
one point) gives the equation u - c G u = f. Fredholm's determinant is a function of c that vanishes
exactly where the equation breaks down. Its first coefficients come straight from stop 24's traces: 1,
-1/6, 1/120, -1/5040, the beginning of sin(sqrt c)/sqrt c. With the trapezoid rule the kernel's matrix is
exactly the inverse of the second-difference matrix, and its determinant is exactly sin(n t)/(n sin t);
the true determinant is the limit. At c = 4 pi^2 the equation is singular: with right side 1 it still has
a solution, with right side x it has none, and the best one can do misses by sqrt 2/(2 pi) = 0.2251.
Neumann's series (substitute the equation into itself again and again) converges only below c = pi^2; at
c = 12 its terms grow 100,000-fold over 60 steps although a perfectly good solution exists.

Nystrom's method replaces the integral by a quadrature rule. On a smooth kernel 8 Gauss points give 15
digits. On the string's kernel, which has a kink on the diagonal, 64 Gauss points give 4 digits: the rule's
high order is wasted. Love's equation, for two charged discs facing each other one radius apart, has a
smooth kernel and gives u(0) = 0.6574115, u(1) = 0.7557181 with the plus sign and 1.9190320, 1.6396952
with the minus sign.

Abel. A bead slides down a curve; the time taken from each height is an integral with the square root of
the remaining height underneath: Abel's equation. Asking for the same time from every height gives the
cycloid. Computed: from five heights the time is pi, to 4e-12. On the circle that fits the cycloid at
the bottom the time grows with the start: 3.1476, 3.2672, 3.7081 from 10, 45 and 90 degrees. Down the
straight chord it is 4 from every point, as Galileo found. Applying Abel's operator twice is pi times
plain integration: a square root of stop 24's Volterra operator. The same operator, in another dress,
projects a round body onto a line: it carries the weight function of the d-sphere to that of the
(d+1)-sphere, and the constant is the ratio of the spheres' areas from stop 6 (pi, 2, pi/2, 4/3, ...).
The first of these says that the area of an ordinary sphere is spread evenly along its axis.

Layer potentials. A harmonic function inside a curve can be written as the potential of a layer of
dipoles on the curve; the layer's density solves an integral equation of the second kind. On an ellipse
with half-axes a, b the operator's eigenvalues are 1/2 and the pairs +-(1/2)((a - b)/(a + b))^k: for (2, 1)
they are 0.5, 0.1667, 0.0556, 0.0185, 0.0062; for a circle all but the first vanish. Solving Dirichlet's
problem this way, the error at four inside points falls from 1e-2 with 16 boundary points to 6e-15 with
128. On the unit d-sphere a layer of charge following a harmonic of degree l produces that harmonic
again, times 1/(2l + d - 1): 1, 1/3, 1/5 on the ordinary sphere.

Symm's equation on the polygons. Charge placed on a conducting polygon arranges itself so that the
potential is constant; the constant gives the polygon's capacity. For the regular n-gons of stop 1 the
computed capacity matches sin(pi/n) Gamma(1/n)^2/(2 pi Gamma(2/n)) to 3e-10: 0.7305 for the triangle,
0.8346 for the square, 0.9786 for the 12-gon (circumradius 1). The same matrix with another right side
gives the conformal radius of the inside, and that matches stop 19's value from the Schwarz-Christoffel
map to 2e-9. In between lies the radius of the disc of equal area, for every n. Near a corner the charge
piles up like the distance to the power -2/(n + 2).

The five solids. The same idea one dimension up: charge on the surface of a solid, constant potential,
capacity. With edge 1 and the unit ball as 1:

| | capacity | over volume radius | over surface radius | over mean-curvature radius | face centre over mean |
|---|---|---|---|---|---|
| tetrahedron | 0.35682 | 1.1732 | 0.9611 | 0.7823 | 0.56 |
| cube | 0.66067 | 1.0650 | 0.9561 | 0.8809 | 0.62 |
| octahedron | 0.50946 | 1.0552 | 0.9703 | 0.8668 | 0.64 |
| dodecahedron | 1.24647 | 1.0192 | 0.9725 | 0.9432 | 0.70 |
| icosahedron | 0.81587 | 1.0140 | 0.9828 | 0.9366 | 0.74 |

The capacity always lies between the radius of the ball of equal volume and the mean-curvature radius.

Half-lines. On a half-line an equation with a kernel depending on x - y cannot be solved by Fourier's
transform alone; Wiener and Hopf's factorisation does it. One consequence is universal: with right side
1, the solution at the wall is 1/sqrt(1 - w) and far inside 1/(1 - w), whatever the kernel. Computed for
three kernels at w = 0.5 and 0.9: 1.41421 and 3.1623 at the wall (to 2e-5), 2 and 10 inside. Stop 24's
Toeplitz matrices are the same thing in steps: there the first entry is 1/sqrt(G (1 - w)), with G
Szego's limit of the ratio of determinants. Chandrasekhar's H-function is the factor itself for light
scattered in a deep atmosphere; solved from its own nonlinear equation and computed from the
factorisation it agrees to 4e-15. For pure scattering its first moment is 2/sqrt 3, H(1) = 2.907811, and
the ratio of its second moment to its first is Hopf's constant 0.7104460896.

## Joins to earlier stops

- Stop 1: the regular polygons (areas) and the five regular solids (coordinates, circumradii).
- Stop 6: Gegenbauer polynomials and areas of spheres (Funk and Hecke; the constants of the projections).
- Stop 19: conformal radii of the regular polygons from the Schwarz-Christoffel map.
- Stop 24: the traces 1/6, 1/90, 1/945; the Volterra and Green's matrices; Toeplitz matrices and Szego's limit.

## Not predicted, read from the data

- The surface-radius ratio does not follow roundness (the failed clause). Nor does the mean-curvature
  ratio: 0.7823, 0.8809, 0.8668, 0.9432, 0.9366. By that measure the cube beats the octahedron and the
  dodecahedron beats the icosahedron. Only the volume ratio is ordered as guessed.
- The capacities of the tetrahedron, octahedron, dodecahedron and icosahedron (0.35682, 0.50946,
  1.24647, 0.81587) were not found in a source. The cube's extrapolated value is within 4e-6 of the
  literature's. For the tetrahedron, the slowest to converge, one finer level (36,864 panels) moves the
  extrapolated value from 0.356817 to 0.356803.
- The capacity's error falls with the panel size h like h to the power 1.17, 1.37, 1.37, 1.49, 1.58
  (tetrahedron to icosahedron). My reasoning after the fact: charge at an edge with outside angle B goes
  like the distance to the power pi/B - 1, which would give 2 pi/B = 1.24, 1.33, 1.44, 1.48, 1.62.
- The corner exponent -2/(n + 2) holds for every n from 3 to 12, to 1e-4 (predicted for 3, 4, 6 only).
- Symm's equation with 600 graded panels per half side gives the capacity to 3e-10; I had asked for 1e-4.
- With the trapezoid rule on the kinked kernel 65 points are 20 times more accurate than 64 Gauss
  points (3.2e-6 against 6.3e-5): the trapezoid rule has its points on the kink.
- Face-centre charge density over the mean rises with roundness: 0.56, 0.62, 0.64, 0.70, 0.74.
- For walks with steps +-1 and +-2 the first entries are 1.4416373485 and 3.4889875100, with
  G = 0.9623165293 and 0.8214878992.
- H(1) = 1.2512595634 and 1.8500985168 for w = 0.5 and 0.9; the moment ratio is 0.6744561, 0.6899767,
  0.7104461 for w = 0.5, 0.9, 1.

## Limits

1. Linear equations with one exception (the H-function). No singular integral equations with Cauchy
   kernels (the airfoil equation), no Riemann-Hilbert problems, no integro-differential equations, no
   Volterra equations of the second kind beyond the Abel operator.
2. The capacities of four solids rest on my computation alone. Constant panels on uniform meshes, three
   levels (up to 61,440 panels) and one extrapolation; I would trust the fourth decimal, and the
   tetrahedron's check supports that (1.4e-5). The density at a face centre is read from the panel nearest
   to it on the finest mesh.
3. Polygons: the regular ones only, by their symmetry (one half side is solved). The corner exponent is
   a fit over 60 panels between 1e-5 and 1e-3 of the side.
4. Half-line equations: constant values on 672 cells growing from the wall, the solution taken as
   1/(1 - w) beyond x = 80. Good to 2e-5, not more. The Toeplitz matrices have size 2,000.
5. Dirichlet's problem on one ellipse with one boundary function; no corners there (on a polygon the
   double-layer operator is no longer compact).
6. Not found in a source (rows 475, 480, 487, 496, 498, 502, 504, 506, 509, 511): Love's four values,
   H(1), the capacity of a segment, Symm's equation as such, that min(x, y) is V V*, my derivations for
   the projections, the exponential kernel and the Toeplitz wall value, the triangle formula (tested
   against quadrature), the convergence rule.
7. The ordering in J6 (c) was a guess and half of it failed; nothing here explains why the tetrahedron
   stands above the cube in the surface ratio.

## Reproduce

    uv run python -m atlas.stop25.build   # about 52 seconds; needs the data of stops 1, 6, 19, 24
    uv run python -m atlas.stop25.judge
