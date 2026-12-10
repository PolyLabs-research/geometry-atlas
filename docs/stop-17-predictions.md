# Stop 17: field theory and polynomials. Predictions

Written 2026-12-10 before any stop-17 code existed. Expected numbers: data/expected/stop-17.json. From memory
and hand reasoning.

Field theory asks how the roots of a polynomial can be permuted without disturbing arithmetic (the Galois
group), and what that says about solving the equation. A Galois group can be seen without finding a
single root: modulo a prime the polynomial breaks into factors, and their degrees are the cycle lengths of
one permutation in the group; over many primes every kind of permutation shows up as often as it occurs
in the group (Dedekind, Frobenius, Chebotarev).

## What will be built

1. For 19 polynomials of degree 3 to 7: the factor degrees modulo every prime below 20,000, set against the
   cycle types of the group I state for each from memory. The groups themselves are built as permutations
   (the one of order 168 from stop 5's seven-point plane).
2. Subfields of cyclotomic fields: for primes p up to 43 and every divisor e of p - 1, the polynomial of
   degree e whose roots are Gauss's periods, computed exactly; and how it factors modulo other primes.
   Cyclotomic polynomials up to n = 120.
3. Finite fields with p^n elements (14 of them, from stop 7's tables): their subfields, found as the
   elements fixed by powers of the map x -> x^p.
4. Regular polygons: the minimal polynomial of 2 cos(2 pi / n) for n = 3 to 100, and which polygons can be
   drawn with ruler and compass.
5. Which of the 19 groups are solvable (which equations can be solved by radicals).

## Predictions

- F1. Groups: x^3 - 2: S3; x^3 - 3x + 1: cyclic of order 3; x^4 - x - 1: S4; x^4 + 8x + 12: A4; x^4 - 2: dihedral
  of order 8; x^4 + x^3 + x^2 + x + 1: cyclic of order 4; x^4 + 1: the four-group; x^5 - x - 1: S5;
  x^5 + 20x + 16: A5; x^5 - 2: the affine group of order 20; x^5 - 5x + 12: dihedral of order 10; the period
  polynomial of degree 5 for p = 11: cyclic of order 5; x^6 - x - 1: S6; x^6 + x^5 + ... + 1: cyclic of
  order 6; x^6 - 2: dihedral of order 12; x^7 - x - 1: S7; x^7 - 7x + 3: the group of order 168; x^7 - 2:
  the affine group of order 42; the period polynomial of degree 7 for p = 29: cyclic of order 7.
  For each: every factorisation type seen is a cycle type of the group; every cycle type making up at
  least 1% of the group is seen; each frequency is within 0.04 of the type's share in the group; and the
  discriminant is a perfect square exactly when the group has only even permutations (the cyclic groups
  of orders 3, 5, 7, the four-group, A4, A5, the dihedral group of order 10 and the group of order 168).
- F2. (a) Every period polynomial has whole-number coefficients, and modulo a prime l (other than p and not
  dividing its discriminant) it splits into factors all of one degree d, the smallest d for which l^d lies
  in the subgroup defining the periods. (b) The n-th cyclotomic polynomial modulo l (l not dividing n) has
  all factors of degree the order of l modulo n, for n up to 60 and l below 200. (c) All coefficients of
  cyclotomic polynomials are -1, 0 or 1 for n below 105; the 105th has a coefficient -2.
- F3. In each of the 14 finite fields with p^n elements: the elements fixed by x -> x^(p^d) number p^gcd(d, n)
  and form a subfield; so there is one subfield for each divisor of n; the map x -> x^p has order n; and
  the number of elements whose smallest subfield has p^d elements is d times stop 7's count of irreducible
  polynomials of degree d.
- F4. The minimal polynomial of 2 cos(2 pi / n) built from the cyclotomic polynomial has degree phi(n)/2.
  The polygons with 3 to 100 sides that can be drawn with ruler and compass (degree a power of 2) number
  24: 3, 4, 5, 6, 8, 10, 12, 15, 16, 17, 20, 24, 30, 32, 34, 40, 48, 51, 60, 64, 68, 80, 85, 96.
  16 cos(2 pi / 17) = -1 + sqrt 17 + sqrt(34 - 2 sqrt 17) + 2 sqrt(17 + 3 sqrt 17 - sqrt(34 - 2 sqrt 17)
  - 2 sqrt(34 + 2 sqrt 17)). Stop 1's polygon groups are crystallographic exactly when that degree is 1.
- F5. Orders 6, 3, 24, 12, 8, 4, 4, 120, 60, 20, 10, 5, 720, 6, 12, 5040, 168, 42, 7. All are solvable
  except S5, A5, S6, S7 and the group of order 168. A5 has 1, 15, 20, 24 elements of orders 1, 2, 3, 5,
  the same as stop 10's group of 120 quaternions with q and -q identified.

## Borrowed theorems

Dedekind's theorem on factorisation modulo primes; Chebotarev's density theorem; Gauss on periods and on
the 17-gon, Wantzel on the converse; the structure of finite fields; Galois's criterion for solvability
by radicals. The irreducibility of the polynomials is taken from the literature where the factor
degrees alone do not show it.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. For F1, a polynomial whose group I
misremembered fails as a whole.
