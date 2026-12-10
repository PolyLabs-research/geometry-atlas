# Stop 14: commutative algebra. Predictions

Written 2026-12-10 before any stop-14 code existed. Expected numbers: data/expected/stop-14.json. From memory
and hand reasoning.

Commutative algebra studies rings of polynomials and their quotients: generators, relations, how many
independent elements there are in each degree. Every ring here comes from an object of an earlier stop.

## What will be built

1. Invariant rings. For each of the 12 kinds of subgroup of the 600-cell's group acting on two variables:
   actual invariant polynomials, found degree by degree by linear algebra, a smallest set of generators,
   and all relations among them. Arithmetic is done in a large prime field that contains square roots of
   5 and of -1 (two different primes), not in the complex numbers; for groups of order prime to p the
   count of invariants per degree is the same.
2. Face rings. For stop 1's shapes whose faces are simplices (polygons, simplices and orthoplexes up to
   dimension 5, the icosahedron): the ring with one variable per vertex in which a product of variables
   is zero unless its vertices lie on a common face; then the quotient by the coordinate functions, and
   multiplication by the sum of the variables in it.
3. Orbits. For 11 Weyl groups (up to order 1,152): the points of one orbit, and how many independent
   polynomial functions of degree at most n there are on it.
4. Groebner bases (Buchberger's algorithm, written here): for the ideal of the elementary symmetric
   polynomials; to recount the points of stop 13's curves; to find a relation by elimination.
5. Free resolutions of the face rings, through Hochster's formula: Betti numbers from the homology of
   the parts of the complex spanned by each set of vertices.

## Predictions

- R1. Generators are found in exactly these degrees: 1, 1 for the trivial group; 2, n, n for the cyclic group
  of order n >= 2; 4, 4, 6 / 4, 6, 8 / 4, 10, 12 for the groups of orders 8, 12, 20; 6, 8, 12 for order 24;
  12, 20, 30 for order 120. The number of invariants in each degree equals stop 13's Molien coefficient.
  With degrees a, b, c: there is no relation below degree r = a + b + c - 2, exactly one in degree r, and in
  each higher degree checked the relations number as many as the products of generators of degree
  (that degree - r): all relations are multiples of the one. For the trivial group there is none.
- R2. For each shape of dimension d: the quotient of the face ring by the d coordinate functions has
  dimension h_j in degree j, the h-vector (1, n - 2, 1 for the n-gon; all ones for a simplex; binomial
  coefficients for an orthoplex; 1, 9, 9, 1 for the icosahedron), equal to stop 5's where stop 5 has the
  shape. Multiplication by the (d - 2j)-th power of the sum of the variables, from degree j to degree
  d - j, has full rank h_j for every j <= d/2.
- R3. On one orbit of each group the number of independent functions of degree at most n grows, degree
  by degree, by stop 5's number of group elements of length n (for A1 to A5, B2 to B4, D4, G2, F4).
- R4. (a) The reduced Groebner basis (lexicographic order) of the ideal of the elementary symmetric
  polynomials in n variables has leading terms x1, x2^2, ..., xn^n, for n = 2 to 5; the monomials outside
  the leading ideal, counted by degree, are stop 5's counts by length for A(n-1); the power sums give
  the same reduced basis (n = 2 to 4). (b) For curves of stop 13 over 5, 7, 11, 13 elements, adding the
  field equations x^p - x and y^p - y gives an ideal whose quotient has dimension equal to the number of
  points not at infinity. (c) Eliminating x and y from X - xy, Y - x^n, Z - y^n leaves X^n - YZ, n = 2 to 6.
- R5. Betti numbers of face rings (over the field with 2 elements): 1, 1 for a simplex's surface; binomial
  coefficients C(d, i) for the orthoplex of dimension d (2 to 6); for the n-gon, 1, then
  i (n - i - 2) / (n - 1) x C(n, i + 1) for i = 1 to n - 3, then 1 (n = 4 to 12); for the icosahedron a
  symmetric list of length 10 beginning 1, 36. For every shape the alternating sum by degree is
  h(t) (1 - t)^(n - d), and the resolution has length n - d (n vertices, dimension d).

## Borrowed theorems

Molien, Klein (R1); Stanley and McMullen: the face ring of a polytope's surface, its quotient and the hard
Lefschetz property (R2); Chevalley and Borel: the functions on a free orbit of a reflection group (R3);
Buchberger (R4); Hochster (R5).

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails.
