# Stop 18 report: several complex variables and analytic spaces

2026-12-10. Predictions: docs/stop-18-predictions.md (commit 13ba1db, before any code; amendment 1 in
commit 03b28a2, before the build). Verdicts: data/analytic/judge.json. Sources: docs/sources.md rows 287 to 302.

## Result

5 of 6 held: four of the five original predictions and the amendment. Z2 failed and is recorded as failed.

| | Prediction | Result |
|---|---|---|
| Z1 | Simple singularities: Milnor = Tjurina = nodes of the diagram; weighted degrees times h = exponents minus 1; four other singularities | held (16 + 4) |
| Z2 | Bergman kernels of ball and bidisc; J = 9 pi^2/2 and 4 pi^2; on the egg J differs by more than 1% at two named points | FAILED on the egg clause; the rest held |
| Z2b | (amendment) On the egg, J is constant along w = 0, rises along z = 0 and approaches the ball's value | held |
| Z3 | Theta series of E8 and D4; j at the nine class-number-1 points; class polynomials; e^(pi sqrt 163) | held (12 shells, 62 discriminants) |
| Z4 | Genus of plane curves; Hodge numbers of surfaces of degree 1 to 6; independence of the equation | held |
| Z5 | Domains of convergence from coefficients of degree 400, within 0.01 | held (largest error 0.0081) |

The failure. I predicted that on the egg |z|^2 + |w|^4 < 1 the invariant J would differ by more than 1%
between the origin and each of (0.5, 0) and (0, 0.5). At (0.5, 0) it is identical: the egg can be moved
onto itself so that the origin goes to any point of the disc w = 0, which I had not thought about. At
(0, 0.5) it differs by 0.69%. This showed in the self-test of the tools; I left the prediction as it
was and registered Z2b before the build, knowing those three numbers. Z2b is therefore not blind.

What each check is worth. Z1's link to the exponents, Z3 (b) to (d) and Z1's two non-homogeneous
examples were open and specific. Z4 and Z5 follow from theorems once the constructions are right; Z5's
tolerance was nearly reached. Besides the egg values, the self-test showed five of Z1's singularities,
five values of j and two Hilbert functions before the build.

## What was built (data/analytic/)

- singularities (20 rows). bergman (33 rows: kernel and J at points of the three domains), bergman_norms (9).
- lattice_theta (12), class_polynomials (62 rows, coefficients as whole numbers).
- hodge_numbers (14). convergence (36).

## The pieces, in plain terms

Singular points. Near a singular point of a surface f = 0, the Milnor number counts how many ordinary
singular points it breaks into when the equation is nudged. For the 16 simple singularities it equals the
number of nodes of the diagram that stops 2, 13 and 14 attached to them. More: weighting the variables so
the equation has degree 1, the degrees of a basis of the algebra, multiplied by the Coxeter number, are
the exponents of the reflection group of the same name minus 1. For E8: 0, 6, 10, 12, 16, 18, 22, 28
against the exponents 1, 7, 11, 13, 17, 19, 23, 29 of stop 1.

Domains. In one complex variable every simply connected domain (other than the plane) is the disc in
disguise. In two variables this fails at once. The Bergman kernel of a domain gives a number J at each
point that no holomorphic change of coordinates can alter. On the ball J = 9 pi^2/2 = 44.41 everywhere; on
the bidisc J = 4 pi^2 = 39.48 everywhere. So the two are different domains (Poincare, 1907). The egg sits
between: J = 43.86 on the disc w = 0, rising to 44.41 towards the boundary point (0, 1).

Automorphic functions. Stop 7 counted the vectors of each length in the lattices E8 and D4; the counts
are divisor sums (240, 2160, 6720, ... = 240 times the sum of cubes of divisors). The function j, evaluated
at the points that stop 7's quadratic forms define, gives whole numbers when the class number is 1, and in
general the roots of a polynomial with whole-number coefficients of degree the class number, for example
x^2 + 191025 x - 121287375 for discriminant -15. Computed with 250 digits.

Compact complex manifolds. For a smooth surface of degree d in 3-space, the Hodge numbers are dimensions
of pieces of the Jacobian ring (stop 14's kind of object): degree 3 gives h11 = 7, the rank of stop 13's
lattice for the plane blown up at 6 points; degree 4 gives (1, 20), the K3 surface.

## Joins to earlier stops

- Stop 1: exponents and Coxeter numbers of 16 groups. Stops 13 and 14: the equations, Groebner bases.
- Stop 7: shells of E8 and D4; the reduced forms and class numbers of 62 discriminants.
- Stop 12: genus 3 of the quartic curve. Stop 13: rank 7 of the blow-up lattice; Klein's quartic.

## Not predicted, read from the data

- Counted over the whole plane and not only at the origin, x^4 + y^5 + x^2 y^3 has 14 critical points with
  multiplicity and x^5 + y^5 + x^2 y^2 has 16: the extra ones lie away from the origin.
- The class numbers of the 62 discriminants go up to 13; the largest coefficient computed has 150 digits or so,
  and every coefficient is within 1e-199 of a whole number.
- e^(pi sqrt 163) = 262537412640768743.99999999999925007...

## Limits

1. Singularities only of hypersurfaces given by polynomials; local numbers are computed by cutting off at a
   high degree, not in a ring of power series.
2. Three domains, all with circular symmetry in each variable, where monomials are orthogonal. No general
   domains, no d-bar equation, no pseudoconvexity tests, no Hartogs extension.
3. Automorphic functions only for the full modular group, through j and two theta series.
4. Hodge numbers only for hypersurfaces; Griffiths's theorem is borrowed and the build computes the ring.
5. Z2 and Z5 are numerical (double precision, with the tolerances stated in the predictions).

## Reproduce

    uv run python -m atlas.stop18.build   # about 20 seconds; needs data/coxeter, data/numbers
    uv run python -m atlas.stop18.judge
