# Stop 17 report: field theory and polynomials

2026-12-10. Predictions: docs/stop-17-predictions.md (commit af8d373, before any code).
Verdicts: data/fields/judge.json. Sources: docs/sources.md rows 272 to 286.

## Result

5 of 5 predictions held, F4 only after one of my own checks was replaced (below).

| | Prediction | Result |
|---|---|---|
| F1 | 19 polynomials: factor degrees modulo primes are the cycle types of the stated group, with matching frequencies; discriminant a square exactly for groups of even permutations | held (2,260 primes each; largest deviation 0.013 against an allowed 0.04) |
| F2 | Period polynomials split into equal degrees given by an order; cyclotomic polynomials likewise; the 105th is the first with a coefficient -2 | held (59 period polynomials, 17,778 factorisations) |
| F3 | Finite fields: fixed sets of powers of x -> x^p are subfields of size p^gcd(d, n); one subfield per divisor | held (14 fields) |
| F4 | 2 cos(2 pi / n) has degree phi(n)/2; 24 constructible polygons up to 100 sides; the 17-gon formula; stop 1's polygon groups | held (see below) |
| F5 | Group orders; solvable except S5, A5, S6, S7 and the group of order 168; A5 against stop 10 | held |

The replaced check. The judge's first run marked F4 as failed for 15 values of n from 59 up. The
degrees were correct for every n; what failed was a check I had added, evaluating the polynomial at
2 cos(2 pi / n) in floating point. For degree up to 48 and coefficients up to 10^9 that is rounding noise
(residuals up to 18, far below the possible rounding error). The check is now an exact identity
between polynomials, x^m P(x + 1/x) = the n-th cyclotomic polynomial, which holds for all 98 values.
The prediction was not changed; the episode is listed in docs/sources.md (imprecision 9).

What each check is worth. F1 was the open one: 19 groups stated from memory, and a wrong one would have
shown at once in the factor types. F2 (a) is an explicit law tested 17,778 times. F3 and F5 follow
from structure theorems and test the tables. Four of F1's polynomials and several other numbers were seen
in a self-test of the tools after the predictions were committed.

## What was built (data/fields/)

- galois_groups (19) and factor_types (89 rows: for each polynomial and factor type, the number of primes
  and the share in the group).
- period_polynomials (59), cyclotomic_polynomials (120).
- finite_fields (14), finite_field_subfields (52).
- polygons (98: n = 3 to 100).

## The pieces, in plain terms

Seeing a Galois group without solving anything. Reduce the polynomial modulo a prime and factor it.
The degrees of the factors are the cycle lengths of one symmetry of the roots. Over 2,260 primes the
polynomial x^7 - 7x + 3 shows only five patterns, in these proportions:

| factor degrees | 1+1+1+1+1+1+1 | 2+2+1+1+1 | 3+3+1 | 4+2+1 | 7 |
|---|---|---|---|---|---|
| share of primes | 0.005 | 0.121 | 0.337 | 0.256 | 0.281 |
| share of the group of order 168 | 1/168 = 0.006 | 21/168 = 0.125 | 56/168 = 0.333 | 42/168 = 0.250 | 48/168 = 0.286 |

That group is the symmetry group of stop 5's seven-point plane; an unrestricted degree-7 polynomial
(x^7 - x - 1) shows all 15 patterns of S7.

Solvable or not. An equation can be solved by radicals exactly when its group can be taken apart in
commutative steps. Of the 19 groups, five cannot: S5, A5, S6, S7 and the group of order 168. So
x^5 - x - 1 has no solution by radicals, while x^5 - 5x + 12 (group of order 10) has.

Ruler and compass. A regular n-gon can be drawn exactly when the number 2 cos(2 pi / n) has degree a
power of 2. Up to 100 sides that holds for 24 values of n. For stop 1's polygon groups the degree is 1
exactly for the three crystallographic ones (3, 4 and 6 sides).

## Joins to earlier stops

- Stop 7: the finite fields and the count of irreducible polynomials; prime tests.
- Stop 5: the seven-point plane, whose 168 symmetries are one of the 19 groups.
- Stop 10: the 120 quaternions, whose orders give A5's 1, 15, 20, 24 elements of orders 1, 2, 3, 5.
- Stop 1: 10 polygon groups and their crystallographic flag.

## Not predicted, read from the data

- The factor degrees alone prove irreducibility for 18 of the 19 polynomials (all but x^4 + 1, which
  factors modulo every prime) and for 84 of the 98 polynomials of 2 cos(2 pi / n).
- The period polynomial of degree 7 for p = 29 is x^7 + x^6 - 12x^5 - 7x^4 + 28x^3 + 14x^2 - 9x + 1.
- The largest deviation between a frequency and a group share is 0.013 (for x^6 - x - 1).

## Limits

1. The Galois groups are stated, then tested by statistics over primes below 20,000; a test of this
   kind cannot tell apart two groups with the same shares of cycle types. Irreducibility is taken
   from the literature where the factor degrees do not show it.
2. No splitting fields are built, no subfield lattices of number fields, no explicit solutions by radicals
   beyond the 17-gon.
3. Finite fields up to 729 elements; period polynomials for primes up to 43.
4. Nothing on transcendence, differential fields, real closed fields or valuations.

## Reproduce

    uv run python -m atlas.stop17.build   # about 80 seconds; needs data/combinatorics, data/numbers, data/coxeter, data/topology
    uv run python -m atlas.stop17.judge
