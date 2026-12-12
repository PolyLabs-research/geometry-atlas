# Stop 51, amendment 1 (2026-12-12): Lovasz's theta minimised by ternary search

Written after the first judge and before any amended comparison. I6 stays FAILED as committed.

## What was seen

I6 predicted theta (the least largest eigenvalue of J + x A over x) to 1e-9 for four odd cycles and the five Platonic
graphs. The build used scipy's bounded scalar minimiser (Brent) and gave values off by 1e-9 to 2.6e-8: cycle 5
2.236067991 against sqrt 5 = 2.236067977, octahedron 2.000000026 against 2, cube 4.000000001, and so on. The
function minimised is the largest of finitely many straight lines in x, with its minimum at a kink, where Brent's
parabolic steps do not converge fast; the stopping rule ended above the tolerance I had promised. The independence
numbers (cycles 2, 3, 4, 5; Platonic 1, 2, 4, 3, 8; the pentagon's strong square 5) all came out as predicted.

## I6b (amended minimiser, same graphs, same quantity)

The same function of x minimised by ternary search on [-n, 0] for 200 steps (each keeps two thirds of the interval;
the function is convex, being the largest eigenvalue of a matrix linear in x). Predicted: the theta values of I6 to
1e-9, and each at least the graph's independence number.
