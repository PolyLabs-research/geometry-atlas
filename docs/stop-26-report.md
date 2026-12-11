# Stop 26 report: ordinary differential equations

2026-12-11. Predictions: docs/stop-26-predictions.md (commit 51d0040, before any code; amendment 1 in
9da6803, before any code; amendment 2 in b745ee0, after the build's first part).
Verdicts: data/ode/judge.json. Sources: docs/sources.md rows 512 to 540.

## Result

5 of 7 held as committed. D2 and D6 failed and are reported as failed.

| | Prediction | Result |
|---|---|---|
| D1 | Sturm-Liouville: the string with a potential, stop 6's Gegenbauer equations, interlacing zeros, the Airy levels | held (187 rows) |
| D2 | The hypergeometric equation followed round its singular points: eigenvalues, the groups of Schwarz's triangles, the elliptic integral | **failed** (8): a wrong statement about stop 13's table. The amended clause D2b held |
| D3 | Mathieu's band edges at q = 1 and q = 0.1; the steadied upside-down pendulum | held (12) |
| D4 | Picard's iterates, blow-up times, an equation without uniqueness | held (23) |
| D5 | Van der Pol: amplitude, period for small and large damping, stiffness | held (7) |
| D6 | A boundary layer against its matched approximation | **failed** (3): under the committed wording and under amendment 1 |
| D7 | Curves from curvature: helix, Euler's spiral, logarithmic spiral | held (16) |

The two failures, both mine (imprecision 19).

D6. As committed it said that the largest gap between the exact solution and the matched approximation,
divided by e, changes by less than 10% between e = 0.01, 0.001 and 0.0001. After the commit and before any
code I reworked the estimate by hand and found about 13%; amendment 1 put values in its place: 2.348,
2.667, 2.712 (to 2%, 0.5%, 0.5%). The build gives 2.4192, 2.6738, 2.7124. So the committed clause fails
narrowly (10.8% against 10%), and the amended one fails at e = 0.01 (3.1% off, against 2%) while holding
at the other two (0.26%, 0.03%). My first-order estimate is not good to 2% when the layer is as wide as
0.01. The other clauses of D6 held (a collocation solver agrees with the exact formula to 3e-13; the
outer solution alone is wrong by 2.718 at the wall).

D2. Clause (b) said the three polyhedral orders are half the orders 24, 48, 120 "of stop 13's binary
groups". Stop 13's table has the groups of order 24 and 120 but not the one of order 48: I had read only
the head of that table while planning. The build stopped on the missing row before any monodromy had been
computed. Amendment 2, registered then, joins instead to stop 1's reflection groups of the tetrahedron,
octahedron and icosahedron (24, 48, 120), and to stop 13 where it has the group; that clause (D2b) held.
The mathematics of D2 held in full: the groups have 12, 24, 60 elements, the dihedral ones 6, 8, 10, the
(1/2, 1/3, 1/7) case more than 2,000; every eigenvalue is right to 2e-12; the elliptic case has traces
2, 2, -2 with both matrices unipotent and not the identity.

One code slip (also in imprecision 19): my helper for van der Pol's equation assumed three zero
crossings in every run, and the build stopped in the short stiffness run. Fixed; no number changed.

What each check is worth. Recalled digits met by computation: the Airy zeros, the five Mathieu band
edges at q = 1, the two blow-up points 2.003147 and 1.986352. Recalled formulas met by computation: the
Mathieu series in q, van der Pol's period for small and for large damping (the large-damping constant is
three times the Airy zero), the helix's radius and pitch, the end point of Euler's spiral. D2 (b) tests
Schwarz's list against monodromy matrices obtained by integrating the equation round circles, and
counts the group by closure: nothing of the polyhedra is put in. D1 (b) tests stop 6's eigenvalues and
polynomials. D4 (a), D7 (c) and most of D1 (a) are theorems or exact calculations.

No self-test was run before the build.

## What was built (data/ode/)

- string_levels (40), gegenbauer_levels (78), interlacing (66), airy_levels (3).
- monodromy (7), elliptic_monodromy (1).
- mathieu_edges (8), mathieu_stability (4).
- picard (13), blow_up (6), nonuniqueness (4).
- van_der_pol (5), stiffness (2). boundary_layer (3). curves (16).

## The pieces, in plain terms

Sturm and Liouville. A string with an extra restoring force q(x) vibrates at frequencies whose squares
are the eigenvalues L of -u'' + q u = L u. Without q they are n^2 pi^2. With q = e^x each is shifted by
nearly the average of q: the shift is 1.6728 for the first, 1.7179 for the tenth, 1.7182 for the
twentieth, against e - 1 = 1.7183. The n-th mode has n - 1 nodes, always. The polynomials of stop 6
solve equations of the same family, with eigenvalues l(l + d - 1) on the d-sphere, and the zeros of
neighbouring degrees interlace in all 66 pairs. On a half-line with a linear force the levels are the
zeros of the Airy function: 2.33810741, 4.08794944, 5.52055983.

Going round a singular point. A solution of the hypergeometric equation, followed along a loop round
z = 0 or z = 1, comes back as a combination of solutions: a 2 x 2 matrix. For most parameters the two
matrices generate an infinite group. For Schwarz's special triples they generate a finite one, and up
to scalar factors it is the rotation group of a regular solid: 12 elements for (1/2, 1/3, 1/3), 24 for
(1/2, 1/3, 1/4), 60 for (1/2, 1/3, 1/5): half the orders of stop 1's reflection groups. The solutions
are then algebraic functions. For (1/2, 1/3, 1/7) the count passes 2,000 without closing. The equation
of the elliptic integral K gives two matrices of trace 2 that are not the identity, the signature of a
logarithm at each singular point.

Periodic coefficients. Mathieu's equation is a pendulum whose pivot is shaken. Stability is decided by
the trace of the matrix carrying a solution across one period. For q = 1 the stable bands end at
a = -0.4551386, -0.1102488, 1.8591081, 3.9170248, 4.3713010. The first band reaches below a = 0: an
upside-down pendulum (a = -0.3), unstable at rest, is stable when shaken at q = 1.

Existence and blow-up. Picard's iteration builds the solution by repeated integration; for y' = y it
produces the exponential series term by term. A solution can cease to exist: y' = x^2 + y^2 from 0
becomes infinite at x = 2.0031473594, y' = x + y^2 at 1.9863527074. Each is also the first zero of a
linear equation's solution (Riccati's substitution), and the two routes agree to 2e-13. And a solution
need not be unique: for y' = sqrt|y| both 0 and t^2/4 start from 0; starting from 1e-12 instead of 0
changes the value at t = 2 from 0 to 1.000002.

A limit cycle. Van der Pol's oscillator settles on one closed orbit whatever the start. Its amplitude
stays near 2 (2.0001 to 2.0143 over damping from 0.1 to 1000). Its period goes from 6.287111 at m = 0.1
(2 pi (1 + m^2/16) to 1e-6) to 1614.401 at m = 1000, where the formula
(3 - 2 log 2) m + 3 (2.33810741) m^(-1/3) is right to 4 parts in a million. At m = 100 an explicit method
needs 18,563 steps where an implicit one needs 1,318.

A boundary layer. In e y'' + y' + y = 0 the small e multiplies the highest derivative; the solution
follows e^(1-x) except in a layer of width e at the wall, where it drops to 0. The matched formula is off
by 2.42 e, 2.67 e, 2.71 e for e = 0.01, 0.001, 0.0001: proportional to e in the limit, with a factor that
creeps up to 2.718.

Curves from curvature. Constant curvature 1 and torsion 1/2 give a helix of radius 0.8 advancing
2.5132741 per turn. Curvature equal to arc length gives Euler's spiral, winding in to
(0.8862269, 0.8862269). Curvature 1/s gives the logarithmic spiral.

## Joins to earlier stops

- Stop 1: the reflection groups of the tetrahedron, octahedron, icosahedron (orders 24, 48, 120).
- Stop 6: Gegenbauer polynomials and their eigenvalues l(l + d - 1).
- Stop 13: the binary groups of order 24 and 120 (not 48, which stop 13 lacks).
- Stop 22: the radial solver (the Airy levels). Stop 24: the string's eigenvalues 1/(n^2 pi^2).

## Not predicted, read from the data

- The upside-down pendulum at a = -0.3 is stable only in a window: the trace is 5.77, 4.28, -0.09, -7.09
  for q = 0, 0.5, 1, 1.5. Too little shaking and too much both fail.
- The second coefficient of van der Pol's period, read as (period - (3 - 2 log 2) m) m^(1/3), is 6.34,
  6.81, 6.95 for m = 10, 100, 1000. It approaches 7.014 (three Airy zeros). One source found in the check
  quotes 2 pi = 6.283 there; the data exclude that.
- The period at m = 1 is 6.663287, at m = 10 19.078370, at m = 100 162.837071.
- The boundary layer's largest gap sits at x = 5.8 e, 8.4 e, 10.9 e: it moves outward like log(1/e).
- The group of the elliptic integral's equation also passes 2,000 elements.
- The shift of the string's levels with q = e^x: 1.6728, 1.7083, 1.7168, 1.7179, 1.7182 for n = 1, 2, 5,
  10, 20.
- Non-uniqueness, from starts 1e-12, 1e-8, 1e-4: values 1.000002, 1.00020001, 1.0201 at t = 2, each
  (1 + sqrt(start))^2.
- Euler's spiral with the correction term is within 1e-3 of its end point at s = 10 and 1.4e-5 at s = 40.

## Limits

1. Second-order equations and small systems. No Painleve equations, no irregular singular points or
   Stokes lines, no delay equations, no chaos (that is stop 27).
2. Monodromy for the hypergeometric equation only, with two generators and a count by closure up to
   2,000 elements. "More than 2,000" is what was computed, not "infinite". Stop 19's Riemann surfaces
   were not joined.
3. Mathieu: five edges at one q, three at another, by root-finding on the trace. The recalled digits
   agree with scipy's library to 1e-8 but were not found in a text source.
4. Van der Pol at five dampings; the implicit runs have tolerance 1e-9. Stiffness is shown by one
   comparison of step counts.
5. The boundary layer is one equation with a known exact solution; my estimate of its error was wrong
   twice (see D6).
6. Not found in a source (rows 517, 522, 529, 540): the rule for the Airy zeros, the traces of the
   elliptic case, the blow-up point 1.986352, the logarithmic spiral's curvature.

## Reproduce

    uv run python -m atlas.stop26.build   # about 6 seconds; needs the data of stops 1, 6, 13 and the tools of stop 22
    uv run python -m atlas.stop26.judge
