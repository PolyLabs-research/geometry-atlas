# Stop 41 report: systems theory and control

2026-12-12. Predictions: docs/stop-41-predictions.md (commit ddb42a6, before any code). No amendment.
Verdicts: data/control/judge.json. Sources: docs/sources.md rows 861 to 872.

## Result

5 of 6 held. S1 failed on one clause and is kept as failed. No prediction was changed after it was
committed.

| | Prediction | Result |
|---|---|---|
| S1 | Consensus on the 23 graphs at stop 20's rate; the best uniform step | FAILED (23 rows) |
| S2 | Steering a network: from one corner, and the fewest corners | held (28) |
| S3 | Routh's table, Kharitonov's polynomials, the share of stable polynomials | held (10,203) |
| S4 | The inverted pendulum and its regulator | held (5) |
| S5 | The loop K/(s + 1)^3: critical gain, Nyquist's count, margins | held (1) |
| S6 | Kalman's filter for a random walk: Fibonacci and the golden ratio | held (22) |

The failure. S1 (a) says the spread of x' = -L x falls at stop 20's rate lambda_2, measured between
t = 10/lambda_2 and 20/lambda_2, to 1e-3. Twenty-one of the 23 graphs met that, 17 of them within 2e-9. The 7- and
8-orthoplex missed, by 1.2e-3 and 6.3e-3; the 5- and 6-orthoplex came close (2e-4, 7e-4). I chose the
window thinking the next eigenvalue would be about twice lambda_2. For the orthoplexes the only other
eigenvalue is close to it (14 and 16 for the 8-orthoplex), so in my window that mode had not died out.
An unjudged column computes the same window from the start vector's split over the eigenvalues and
reproduces every measured rate to 1e-9. So the measurement was right, and it was the rule of
measurement that could not carry the tolerance. S1 (b) held.

Slips of mine, on the record (imprecision 34).

a. Caught before committing. Reading the prediction script's output, I saw that the best step
   cannot be measured for simplices (lambda_2 = lambda_max: one step already gives agreement) and that
   a fixed window of steps would underflow for the fast graphs. I reworded the clause. Rereading it,
   I corrected a miscount (five simplices; there are six, with the tetrahedron and the 5-cell). All
   before anything was computed.
b. A crash in the build: a search on a phase angle that wraps at -pi. Replaced by the zero of the
   imaginary part.

What each check is worth. Exact: the Krylov ranks in whole numbers (up to 600 corners), the Riccati
iterates as fractions, Routh's table against computed roots on 10,000 polynomials, the regulator's
matrices against hand algebra. Independent: the consensus rates from the matrix exponential against
stop 20's eigenvalues; the steering sets found by the eigenvector test, then confirmed by an exact
Kalman rank. Statistical: the shares of stable polynomials (within 1.9 standard errors), Kalman's
error variance (0.6222 against 0.6180, 1.5 standard errors). Could have failed and held: that 3, 3, 3,
5, 5 corners suffice for the five solids (it was my guess that some set of the largest multiplicity
would work).

No self-test was run before the build.

## What was built (data/control/)

- networks (23), fewest_corners (5), kharitonov (200), stable_share (4), pendulum (4), riccati (21).

## The pieces, in plain terms

Agreement on a network. Put a number at each corner of a polytope and let each corner move towards its
neighbours. All numbers approach the average, and the slowest disagreement dies at the rate of stop
20's second eigenvalue: 0.146 for the 120-cell, 0.764 for the dodecahedron, 2 for every hypercube, up
to 14 for the 8-orthoplex. Done in steps, the best step size contracts the disagreement by 0.958 per
step on the 120-cell, 0.75 on the dodecahedron, 0.5 on the cube. On a simplex (every corner joined to
every other) one well-chosen step reaches the average. Steps a little too long make the numbers swing
further apart each time.

Steering a network. Push one corner and watch how much of the network you can steer: exactly as many
independent directions as the graph has distinct eigenvalues (2 for any simplex, 4 for the cube, 27
for the 120-cell). The symmetry hides the rest. To steer everything you need at least as many corners
as the largest multiplicity: 3 for the tetrahedron, octahedron and cube, 5 for the icosahedron and
the dodecahedron. Such sets exist: 4 of the 4 triples on the tetrahedron, 8 of 20 on the octahedron,
32 of 56 on the cube, 192 of 792 fives on the icosahedron, 4,224 of 15,504 on the dodecahedron. No
smaller set works.

Stability of polynomials. Routh's table of the coefficients alone agreed with the roots for all 10,000
random polynomials. Interval families whose four Kharitonov polynomials were stable had no unstable
member among a thousand sampled. Of monic polynomials with coefficients drawn from [0, 1], all
quadratics, a quarter of the cubics, 1/48 of the quartics and about 1 in 2,000 quintics are stable.

The pendulum. A pendulum balanced upside down, with the feedback from the regulator (both gains
1 + sqrt 2), returns upright from any of the tried releases up to 3 radians, its motion dying like
e^-t and e^-(sqrt 2) t.

A feedback loop. With three equal lags the loop K/(s + 1)^3 is stable up to K = 8. Its curve crosses
the negative axis at frequency sqrt 3, at -K/8. For K = 12 it winds twice round -1, and there are two
unstable roots. At K = 4 the gain margin is 2 and the phase margin 27.14 degrees.

Estimating a wandering value. Track a random walk through noisy readings, both with variance 1.
Kalman's filter's uncertainty goes 1, 3/2, 8/5, 21/13, 55/34, ...: every other ratio of Fibonacci's
numbers, closing on the golden ratio 1.618. It weighs each new reading by 1/phi = 0.618, and its errors
after each update have variance 1/phi.

## Joins to earlier stops

- Stop 20: the eigenvalues of all 23 graphs, their counts and multiplicities.
- Stop 1: the corners (graphs rebuilt here). Stop 33: the length of the shortest recurrence of the
  walks was the same count of distinct eigenvalues.

## Not predicted, read from the data

- How many sets of the fewest corners steer: 4 of 4, 8 of 20, 32 of 56, 192 of 792, 4,224 of 15,504.
- The share of stable monic quintics with coefficients in [0, 1]: 0.00048 (+- 0.00002).
- The orthoplexes' measured rates: 6.00026, 8.0016, 10.0067, 12.0138, 14.0878 for lambda_2 = 6 to 14.
- At K = 12 the Nyquist curve winds -2 times (counted anticlockwise): two clockwise encirclements.
- The pendulum is within 1e-8 of upright at t = 20 from every start tried.

## Limits

1. Consensus with equal weights on the polytopes' graphs only; no delays, no directed graphs.
2. Steering sets searched only for the five solids.
3. Kharitonov tested on sampled members, not proved; families built round stable polynomials.
4. One pendulum, one loop, one filter.
5. Not found in a source (rows 862, 864, 868, 871): the best step, the single-corner rank, the shares
   1/4 and 1/48, the loop's numbers. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop41.build   # about 3 seconds; needs the data of stops 1, 20
    uv run python -m atlas.stop41.judge
