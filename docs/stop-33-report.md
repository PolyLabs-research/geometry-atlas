# Stop 33 report: difference and functional equations

2026-12-11. Predictions: docs/stop-33-predictions.md (commit 318ae08, before any code; every number in it
from a script). No amendment. Verdicts: data/funceq/judge.json. Sources: docs/sources.md rows 703 to 731.

## Result

6 of 6 held. No prediction was changed.

| | Prediction | Result |
|---|---|---|
| E1 | Lucas's numbers and stop 32's polygon spaces; walks on the five solids from stop 20's eigenvalues | held (15 rows) |
| E2 | Conway and Coxeter's friezes: every triangulation, the converse, the regular polygons | held (208) |
| E3 | Recurrences of period 5, 6, 8, 9; Lyness's kept quantity; the pentagon recurrence and Rogers's dilogarithm | held (12) |
| E4 | The pentagram map on regular polygons, pentagons and hexagons | held (11) |
| E5 | Schroeder, Chebyshev, Abel, the gamma function, Cauchy's equation and its stability | held (62) |
| E6 | Bernoulli's numbers, Euler and Maclaurin's formula, sums of powers, Stirling's numbers | held (35) |

Two slips of mine, on the record (imprecision 26). Neither touched a prediction.

a. A tolerance in my judge. For F(x+1) = x F(x) the judge first allowed 3e-11 where E5 (d) says 1e-12. I
   saw it on re-reading the judge after its first run and set it to 1e-12; the errors are 4e-15.
b. An example that broke. To show a cycle of the pentagon recurrence I started it at (1, 2); that orbit
   passes through 0, where the rule divides by zero, and the first build stopped there. I replaced the
   example. E3 (c) should have said that starts whose orbit meets 0 have no orbit; the 100 random
   starts tested all have period 5.

What each check is worth. Worked out by hand before the build and met by computation: the walk counts
on the solids (to 20,352,865 for the icosahedron) and the lengths of their recurrences, the four
periods, the kept quantity of Lyness's recurrence, the scale of the pentagram map on regular polygons,
the series of Schroeder's function, the three places where the altered gamma functions stop being
log-convex, the wild values 915 and -956 of an additive function near 0, the remainder in Euler and
Maclaurin's formula. Recalled and met: Conway and Coxeter's theorem with its counts (and 1, 1, 3, 4,
12 up to symmetry), the value pi^2/2 of the five-term relation, the pentagram map on pentagons and
hexagons. Loose: Abel's constant was given a window of 1.3 to 2.0 (it is 1.768); the periods are shown
on 100 random starts each, not proved. E6 (d) and half of E1 (a) are identities of whole numbers that
could hardly fail.

No self-test was run before the build.

## What was built (data/funceq/)

- lucas_open_sets (10), closed_walks (5).
- friezes (195: every triangulation of the 4- to 8-gon with its frieze), frieze_counts (5),
  polygon_diagonals (8).
- periodic_recurrences (5), lyness (3), rogers (4).
- pentagram_regular (8), pentagram_random (12), pentagram_invariants (30).
- schroeder (4), chebyshev (36), abel (6), gamma_variants (3), cauchy_wild (13).
- bernoulli (13), euler_maclaurin (4), power_sums (10), stirling (8).

## The pieces, in plain terms

Recurrences read off the shapes. The polygon spaces of stop 32 have 18, 47, 123, ... open sets: each
is three times the one before less the one before that, the Lucas numbers L(2n). On the graph of a
solid, the number of ways to walk t steps from a corner and be back obeys a rule of the same kind,
and the rule is fixed by the eigenvalues stop 20 found: for the cube 1, 0, 3, 0, 21, 0, 183, ... with
w(t+4) = 10 w(t+2) - 9 w(t); for the dodecahedron 1, 0, 3, 0, 15, 6, 87, ... with a rule six terms long.
The rule is exactly as long as the list of distinct eigenvalues: 2, 3, 4, 4, 6.

Friezes. Write a row of numbers under a polygon, one per corner, and build further rows by the rule
row(k+1) = a row(k) - row(k-1). For most choices the rows wander off. If the numbers count the
triangles at each corner of a triangulation of the polygon, every row is a positive whole number, the
last rows are all 1 and all 0, and the pattern starts again turned over: checked for all 195
triangulations of the square to the octagon. Conversely, of the 78,125 sequences tried for the
heptagon exactly the 42 from triangulations close. The regular polygon gives a frieze too, not of
whole numbers: its rows are the diagonals measured by the side, and the rule is Ptolemy's theorem.

Recurrences that repeat. x(n+1) = (1 + x(n))/x(n-1) returns after 5 steps whatever positive numbers it
starts from; x(n)/x(n-1) after 6; (1 + x(n) + x(n-1))/x(n-2) after 8; |x(n)| - x(n-1) after 9. Change
the 1 in the first to 2, 3 or 1/2 and the return is lost, though one quantity is still kept for ever.
The pentagon recurrence x(n+1) = (1 - x(n))/x(n-1) has period 5, and Rogers's dilogarithm summed over
its five values is always pi^2/2: Abel's five-term relation. Its constant solution is 1/phi, the
side of stop 1's pentagon over its diagonal, which gives L(1/phi) = pi^2/10.

The pentagram map. Join every corner of a polygon to the next but one; the crossings form a new
polygon inside. A regular n-gon comes back regular, smaller by cos(2 pi/n)/cos(pi/n) (0.382 for the
pentagon, 0.577 for the hexagon) and turned by pi/n. For any convex pentagon the new one is the old
one seen in perspective; for any convex hexagon that is true after two steps and not after one (50
random polygons each). For heptagons it is not true after any of 1 to 6 steps.

Equations for a function. Schroeder's equation s(f(x)) = 4 s(x) for f(x) = 4x(1 - x) has the solution
arcsin(sqrt x)^2, found here three ways: as a power series solved term by term (x + x^2/3 + 8x^3/45 +
4x^4/35 + ...), as a limit of backward iterates, and in closed form. It gives a function h with
h(h(x)) = 4x(1 - x), a square root of the logistic map under composition, good from 0 to 0.80.
Chebyshev's polynomials compose by multiplying their indices. For x - x^2 the iterates fall like 1/n,
with 1/x_n = n + log n + 1.768. The gamma function satisfies F(x+1) = x F(x), and so does
Gamma(x)(1 + e sin 2 pi x) for every e; what singles Gamma out is that its logarithm is convex, and
the others fail that, the sooner the larger e: at x = 1.25, 3.25, 26.25 for e = 0.1, 0.01, 0.001.
Cauchy's equation f(x+y) = f(x) + f(y) has, besides the straight lines, solutions such as
f(a + b sqrt 2) = a, which takes the values 915 and -956 on numbers between 0 and 0.01 and whose graph
meets every cell of a 20 by 20 grid. A function that satisfies the equation only up to an error stays
near a true solution: for x + 0.3 sin x the error is at most 0.7794 and the distance 0.3.

Differences. Bernoulli's numbers come from a recurrence (B_12 = -691/2730); with them the sum 1 + 1/2 +
... + 1/n is log n + gamma + 1/(2n) - 1/(12 n^2) + ..., and what is left after four corrections is
1/(240 n^8) to within 2% at n = 10; sums of k-th powers are polynomials (exact for k up to 10).
Differences of x^n at 0 give Stirling's numbers, which add up to 1, 2, 5, 15, 52, 203: the numbers of
stop 32's topologies in which every open set is closed.

## Joins to earlier stops

- Stop 1: corners of the regular polygons (diagonals, the pentagram map) and of the five solids (graphs).
- Stop 20: eigenvalues of the solids' graphs.
- Stop 32: open sets of the polygon spaces; counts of partition topologies.

## Not predicted, read from the data

- The walks' rules: tetrahedron w(t+2) = 2 w(t+1) + 3 w(t); octahedron w(t+3) = 2 w(t+2) + 8 w(t+1);
  cube w(t+4) = 10 w(t+2) - 9 w(t); icosahedron w(t+4) = 4 w(t+3) + 10 w(t+2) - 20 w(t+1) - 25 w(t);
  dodecahedron w(t+6) = 2 w(t+5) + 10 w(t+4) - 16 w(t+3) - 25 w(t+2) + 30 w(t+1).
- The largest number in any frieze of the 4-, 5-, 6-, 7-, 8-gon is 2, 3, 5, 8, 13: Fibonacci's numbers.
- The pentagram map keeps two products of cross ratios taken round the polygon (my version of
  Schwartz's corner invariants): constant to 1e-14 over 4 steps for 3 heptagons and 3 octagons. One
  step shrinks random pentagons, hexagons and heptagons to 0.39, 0.60, 0.71 of their size on average.
  Hexagons are also back after four steps. The closest a heptagon came to itself in 6 steps was 0.037.
- Schroeder's series goes on 128/1575, 128/2079. The square root of the logistic map fails beyond
  0.80: the error is 0.035 at 0.81 and 0.88 at 1.
- The 13 numbers a + b sqrt 2 between 0 and 0.01 (a, b up to 1,000) have a^2 - 2 b^2 equal to 1, -2,
  -1, 2, 7, -4, 1, 8, -9, -2, 7, -16, -7.
- Euler and Maclaurin's remainder times 240 n^8: 0.9343, 0.9823, 0.9955, 0.9993 at n = 5, 10, 20, 50.

## Limits

1. The periods, the pentagram statements and the dilogarithm relation are checked on random cases (50
   or 100 each), exactly or to rounding; none is proved here.
2. Friezes to the octagon, the converse to the heptagon and only for entries up to n - 2.
3. "Projectively equivalent" is tested to 1e-8 of the polygon's size; hexagons after one step missed
   by at least 0.17.
4. The corner invariants are my recollection of Schwartz's; their formulas were not source-checked.
5. One wild solution of Cauchy's equation, on numbers a + b sqrt 2 only.
6. Nothing on stability of difference equations, oscillation, q-differences or equations in several
   variables.
7. Not found in a source (rows 707, 710, 711, 712, 716, 720, 722, 725, 731): the sign change of the
   frieze's solutions, periods 6 and 9, Lyness's kept quantity, the pentagram scale, Abel's constant,
   the gamma variants' formula, the sine bound, the trace formula. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop33.build   # about 1 second; needs the data of stops 1, 20, 32 and a tool of stop 32
    uv run python -m atlas.stop33.judge
