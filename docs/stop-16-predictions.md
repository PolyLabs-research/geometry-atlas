# Stop 16: nonassociative rings and algebras. Predictions

Written 2026-12-10 before any stop-16 code existed. Expected numbers: data/expected/stop-16.json. From memory
and hand reasoning.

Here even (ab)c = a(bc) is given up. Three families matter most: Lie algebras (ab = -ba and the Jacobi
identity), the octonions (an 8-dimensional number system), and Jordan algebras (ab = ba and one identity
of degree 4). Stop 2 listed 31 simple Lie algebras by their diagrams only; here every one of them is
built as an actual multiplication table.

## What will be built

1. The 26 classical algebras of stop 2 (A1 to A8, B2 to B8, C3 to C8, D4 to D8) as matrices with ab - ba:
   a basis, the table of brackets, the Killing form, and the roots read off the diagonal matrices.
2. E6, E7, E8 from their root lattices with a rule of signs (Frenkel and Kac).
3. The octonions by doubling the quaternions; their derivations (the linear maps obeying Leibniz's rule),
   which form a Lie algebra.
4. Integral octonions: the 30 lattices between the whole-number octonions and their halves that have the
   shape of E8 (one for each way of placing the Hamming code on the 8 coordinates), tested for being
   closed under multiplication.
5. Jordan algebras of 3 by 3 Hermitian matrices over the reals, the complex numbers, the quaternions and
   the octonions; their derivations; and the Lie algebras spanned by derivations and multiplications by
   trace-free elements.

## Predictions

- L1. For each of the 26: the dimension and the number of roots are stop 2's; the simple roots give
  stop 2's Cartan matrix (which tells B from C); the Killing form is a multiple of trace(XY): 2n for
  n by n matrices of trace 0, N - 2 for the N by N orthogonal algebra, 2n + 2 for the 2n by 2n symplectic
  algebra; that is, 2, 1, 2 times stop 2's dual Coxeter number for types A, B and D, C.
- L2. E6, E7, E8: dimensions 78, 133, 248; the Jacobi identity holds (all triples of basis elements for E6
  and E7, 300,000 random triples for E8); the Killing form on the diagonal part is 24, 36, 60 times
  stop 2's Cartan matrix (twice the dual Coxeter number), is non-zero between each root vector and its
  opposite, and zero between all other pairs of root vectors.
- L3. The octonions: the norm is multiplicative; x(xy) = (xx)y and (yx)x = y(xx) always; the 7 triples of
  imaginary units that multiply to one another form stop 5's Fano plane; exactly 168 ordered triples of
  distinct imaginary units fail (ab)c = a(bc), those not on a line. Their derivations: dimension 14,
  closed under ab - ba, rank 2, Killing form negative definite; by stop 2's table this is G2.
- L4. Exactly 7 of the 30 lattices are closed under multiplication. The one built from the 7 lines
  together with the real unit (Kirmse's) is not among them. Each of the 7 has 240 elements of norm 1,
  forming the root system E8 (stop 2's Cartan matrix).
- L5. The Jordan algebras have dimensions 6, 9, 15, 27, satisfy the Jordan identity on random elements and
  are not associative. Their derivations have dimensions 3, 8, 21, 52 and ranks 1, 2, 3, 4; together
  with multiplication by trace-free elements they span Lie algebras of dimensions 8, 16, 35, 78 and
  ranks 2, 4, 5, 6. The algebra of dimension 52 is F4, and the one of dimension 78, which acts on the
  27-dimensional Jordan algebra without an invariant subspace, is E6: among stop 2's algebras of that
  dimension and rank only E6 has a representation of dimension 27 in stop 3's table. The derivations of
  dimension 21 act on a 14-dimensional space, which picks C3 over B3 the same way.

## Borrowed theorems

The classification of simple Lie algebras (to name an algebra from its dimension, rank and a module);
Frenkel and Kac (the signs); Cartan, Chevalley, Schafer, Tits and Freudenthal (derivations of octonions
and of Jordan algebras; the magic square); Coxeter, and Conway and Smith (integral octonions).

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails.
