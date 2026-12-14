# Winter's Question 3.20 in dimensions 3 and 4: report

2026-12-14. Michael: "Agree, go".
- Predictions: docs/symmetry/snubs-predictions.md, commit 7c79557, before any code.
- Data: data/symmetry/snubs_checks.json.
- Script: scripts/certify_snubs.py, about 1.3 seconds.

## Result: U2, S1, S2, S3 all held

| | Check | Result |
|---|---|---|
| U2 | {p} x {p} duoprisms: lambda_2 = 2 - 2cos(2 pi/p), multiplicity 4, eigenspace = coordinates, p = 3..20 | held (residual 1e-15) |
| S1 | snub cube | held |
| S2 | snub dodecahedron | held |
| S3 | snub 24-cell | held |

For each snub, all of the following hold, in exact arithmetic:
- (a) The uniform polytope has equal edges, a certified and closed hull, edges = G+, and the predicted f-vector.
- (b) The theta_2-realization satisfies A X = theta_2 X, with rank d.
- (c) Exact inertia gives multiplicity exactly d, and theta_2 is the second largest eigenvalue.
- (d) The realization's hull is certified, its edges are G+, and it has the same faces as the uniform polytope.

| | group | field of the uniform polytope | theta_2 (minimal polynomial) | multiplicity | f-vector | faces / cells |
|---|---|---|---|---|---|---|
| snub cube | B3+ (24) | Q(t), t tribonacci | 1 + sqrt7 (t^2 - 2t - 6) | 3 | (24, 60, 38) | 6 squares, 32 triangles |
| snub dodecahedron | H3+ (60) | Q(xi), degree 6 | phi + sqrt(6 + sqrt5) = 4.4879 (t^4 - 2t^3 - 13t^2 + 4t + 19) | 3 | (60, 150, 92) | 12 pentagons, 80 triangles |
| snub 24-cell | D4+ (96) | Q(sqrt5) | 2 + 2 sqrt7 (t^2 - 4t - 24) | 4 | (96, 432, 480, 144) | 24 icosahedra, 120 tetrahedra |

Read, not predicted:
- None of the three uniform polytopes is itself theta_2-spectral. The theta_2-point is not a multiple of the uniform point: the
  cosines of the angles are 0.9967, 0.9977 and 0.9995, far from 1. By Schur's lemma, being theta_2-spectral would require
  them to be proportional. So each snub is like Winter's truncated tetrahedron: combinatorially equivalent to a theta_2-spectral
  polytope without being one.
- For H3+ the characteristic polynomial of T factors over Q(sqrt5) as (t + 1)(t^2 - (1 + sqrt5) t - (9 + sqrt5)/2).
- Run time: 1.3 seconds for all three.

One fix during the work, before any verdict:
- The script first asserted that theta_2 generates a field of degree 6 (it has degree 4) and stopped.
- Its formula for sqrt5 from f(theta_2) = 0 holds in either case, so the assertion was replaced by an exact check that the
  recovered sqrt5 squares to 5 and is positive.
- No check was changed.

## What it means

Combining these with earlier results gives a complete answer in dimensions 3 and 4:
- Theorem A covers every Wythoffian polytope of an irreducible group.
- Proposition C(a) covers the grand antiprism.
- U2 covers the duoprisms {p} x {p}.
- S1-S3 cover the three snubs.

By the classification (Conway and Guy 1965, proved complete by Möller 2004; Archimedean solids in dimension 3), these are all the
irreducible convex uniform polytopes of dimension at most 4. So:

**Every irreducible convex uniform polytope of dimension at most 4 is combinatorially equivalent to a theta_2-spectral polytope.**

This answers Winter's Question 3.20 in these dimensions. It is computer-assisted with exact arithmetic for the four
non-Wythoffian cases, and rests on the classification for completeness.

In dimension 5 the classification is open. All 104 known convex uniform 5-polytopes except the grand antiprism prism are
Wythoffian, and that prism has reducible symmetry. So every known irreducible case is covered by Theorem A.

## Fact and assumption

- **Computed exactly:** S1-S3 (no floating point in any decision). U2 is floating point, but the spectrum is explicit and the
  proof is one line.
- **Read in the sources** (local Wikipedia 2026-08 and Winter's thesis):
  - the classification and its completeness proof (Möller 2004);
  - the wording of Question 3.20, with "irreducible" meaning the symmetry group;
  - the snub dodecahedron's coordinates.
- **From memory, classical:** the list of Archimedean solids.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/certify_snubs.py   # about 1.3 seconds
