# Stop 24: operator theory. Predictions

Written 2026-12-11 before any stop-24 code existed. Expected numbers: data/expected/stop-24.json. From memory
and hand reasoning. While planning I read the earlier stops' tables (stop 20's graph spectra, stop 19's
polynomials, stop 6's Gegenbauer polynomials) and computed the sizes of the zeros of stop 19's polynomials,
to choose matrix sizes; nothing else of stop 24 had been computed.

Linear operators and their spectra: the spectral theorem on the atlas's graphs, compact integral
operators, Toeplitz operators and the index, the numerical range, Jacobi matrices under perturbation, and
the transfer operator of the continued-fraction map.

## What will be built

1. For the vertex graphs of stop 20's 23 regular polytopes: minimal polynomials, spectral projections,
   functions of the Laplace matrix, the heat semigroup and product formulas.
2. The Volterra operator of integration on [0, 1] (as an exact matrix in the Legendre basis) and the
   Green's operator of minus the second derivative.
3. Toeplitz matrices: with stop 19's polynomials as symbols, with symbols of prescribed winding number,
   shifts, real symbols, and the determinants of the symbol exp(c(z + 1/z)).
4. The numerical range of cyclic shifts, Jordan blocks and 2 x 2 matrices.
5. Jacobi matrices: the free one, rank-one perturbations, and those of stop 6's Gegenbauer polynomials.
6. The transfer operator of the Gauss map x -> fractional part of 1/x, by collocation.

## Predictions

- O1. (a) For each of the 23 graphs the Laplace matrix L has a minimal polynomial of degree equal to stop
  20's number of distinct eigenvalues (the powers I, L, ..., L^(k-1) are independent, L^k is not); the
  matrices P = product over the other eigenvalues m of (L - m)/(e - m) are symmetric projections,
  mutually orthogonal, adding up to the identity, with trace stop 20's multiplicity. (b) For the 600-cell
  the projection of the character chi has entries (chi(1)/120) chi(x^-1 y), with stop 13's table (to 1e-9).
  (c) The sum of f(e) P over the eigenvalues equals the matrix function for exp(-0.3 L), for (L + 1)^-1
  and for the square root (whose square is L). (d) On the 600-cell exp(-tL) has non-negative entries
  and rows adding to 1, and its distance in norm from the projection on constants is exp(-(9 - 3 sqrt 5) t),
  at t = 0.1, 0.5, 1, 2. (e) On the tesseract, splitting L by the four directions of edges, exp(-L) is
  exactly the product of the four exponentials. On the icosahedron, with the edges split into the first
  15 and the last 15 of the sorted list, the error of n alternating steps falls as 1/n (slope within
  0.05 of -1 between n = 64 and 1,024) and that of the symmetric version as 1/n^2 (slope within 0.05 of -2).
- O2. (a) The Volterra operator has singular values 2/((2k - 1) pi), k = 1 to 10 (to 1e-8), so its norm
  is 2/pi. (b) Its powers satisfy: k! times the norm of V^k decreases for k = 1 to 12, stays at or below
  the Hilbert-Schmidt value sqrt(k / (2 (2k - 1))), and at k = 12 is within 0.02 of 1/2: the operator has
  no spectrum but 0. (c) The Green's operator with kernel min(x, y)(1 - max(x, y)) has eigenvalues
  1/(n^2 pi^2), n = 1 to 10 (to 1e-8); the traces of its first three powers, computed as integrals of
  the kernel, are 1/6, 1/90, 1/945, that is stop 19's zeta(2), zeta(4), zeta(6) divided by pi^2, pi^4, pi^6.
- O3. (a) For the 16 polynomials of stop 19 without zeros on the unit circle, the 1,000 x 1,000 Toeplitz
  matrix of the polynomial has exactly as many singular values below 1e-8 of its largest as stop 19
  counts zeros inside the circle (the winding number), and the next one is above 1e-6 of the largest.
  For the 3 cyclotomic polynomials the smallest singular value falls only by a factor between 2 and 16
  from size 250 to size 1,000. (b) For the symbols z^w (3 + z + 1/z), w = -3 to 3, the matrix of size 400
  has exactly |w| singular values below 1e-8 of its largest. (c) For the shift matrix J of size 100 the
  smallest singular value s of J - c has log s within 5% of 100 log|c|, for c = 0.5 and 0.8, although the
  only eigenvalue of J is 0. (d) The Toeplitz matrix of 2 cos t has eigenvalues 2 cos(k pi/(n+1)). For the
  symbol 2 cos t + cos 2t, with values from -1.5 to 3, all eigenvalues lie strictly between -1.5 and 3,
  and the gap from the largest to 3 shrinks by a factor between 12 and 20 from size 100 to size 400.
  (e) The determinant of the n x n Toeplitz matrix of exp(z + 1/z) (entries the Bessel values I_(j-k)(2))
  is within 1e-12 of e at n = 10. As a power series in c, the determinant for exp(c(z + 1/z)) is the sum
  of u(N) c^(2N)/(N!)^2 where u(N) is the number of permutations of N things with no increasing run of
  more than n, that is the sum of squares of stop 3's hook numbers over shapes with at most n rows:
  1, 1, 2, 5, 14, 42, 132 for n = 2 and 1, 1, 2, 6, 23, 103, 513 for n = 3 (exactly; n = 1 to 4, N up to 8).
- O4. (a) The numerical range of the cyclic shift on n points is the regular n-gon with corners at the
  n-th roots of unity, n = 3 to 12: its support function at 360 directions (to 1e-10), and its area that
  of stop 1's polygon scaled to circumradius 1. (b) That of the shift matrix J of size n is the disc of
  radius cos(pi/(n + 1)), n = 2 to 20. (c) That of a 2 x 2 matrix is the ellipse with foci at the
  eigenvalues and minor axis sqrt(trace(A*A) - |e1|^2 - |e2|^2) (20 random matrices). (d) For 100 random
  5 x 5 matrices the numerical radius w lies between half the norm and the norm, and w(A^k) is at most
  w(A)^k for k = 2 to 5.
- O5. (a) The free Jacobi matrix of size 50 (1 beside the diagonal) has eigenvalues 2 cos(k pi/51).
  (b) Adding b at the first diagonal place of the matrix of size 2,000 puts exactly one eigenvalue
  outside [-2, 2], at b + 1/b (to 1e-10), for b = 1.5, 2, 3, -2, and none for b = 0.5, 1, -1; the new
  eigenvalues interlace the old. (c) The Jacobi matrix of size n of the Gegenbauer weight has as
  eigenvalues the zeros of stop 6's polynomial of degree n, for the 6 sphere dimensions and n = 1 to 12
  (72 cases, to 1e-9).
- O6. The transfer operator f -> sum over n of f(1/(x + n))/(x + n)^2 has eigenvalues 1, -0.3036630029,
  0.1008845093 (to 1e-9) and -0.035496159 (to 1e-8); the eigenfunction for 1 is 1/(1 + x); the sum of all
  eigenvalues equals the sum over n of x_n^2/(1 + x_n^2), x_n = (sqrt(n^2 + 4) - n)/2, the fixed points
  (to 1e-9), and is 0.7711 (to 1e-4).

## Borrowed theorems

The spectral theorem and the functional calculus; idempotents of a group algebra; Trotter's and Strang's
product formulas; Schmidt's singular values; Hilbert-Schmidt and trace-class operators; the index theorem
for Toeplitz operators (Noether, Gohberg, Krein) and the splitting of singular values of their sections
(Roch, Silbermann, Boettcher); Szego's limit theorems and Gessel's identity; Toeplitz and Hausdorff's
convexity, the elliptical range theorem, Berger's power inequality; rank-one perturbation and
interlacing; Golub and Welsch; Kuzmin, Wirsing and Mayer on the Gauss map; Lidskii's trace theorem.

## What would count as a failure

Any entry of the JSON not reproduced. A check on no rows fails. Tolerances as stated; 1e-9 for exact
matrix identities unless said otherwise.
