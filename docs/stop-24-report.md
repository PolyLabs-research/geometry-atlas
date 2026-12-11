# Stop 24 report: operator theory

2026-12-11. Predictions: docs/stop-24-predictions.md (commit 110bb6a, before any code).
Verdicts: data/operators/judge.json. Sources: docs/sources.md rows 448 to 472.

## Result

6 of 6 held. No prediction was changed and no amendment was needed. The judge's first run did not say
so: it marked O1 failed for all 23 graphs, through two faulty checks of mine (slip d below).

| | Prediction | Result |
|---|---|---|
| O1 | 23 graphs: minimal polynomial, spectral projections, the 600-cell's projections from characters, functions of the Laplace matrix, heat semigroup, product formulas | held (41 rows) |
| O2 | The Volterra operator's singular values and the norms of its powers; the Green's operator and the zeta values | held (35) |
| O3 | Toeplitz matrices: small singular values count the winding number; shifts; real symbols; Szego's limit and Gessel's counts | held (78) |
| O4 | Numerical range: polygons, discs, ellipses, the power inequality | held (29) |
| O5 | Jacobi matrices: the free one, one eigenvalue pushed out at b + 1/b, Gegenbauer zeros | held (79) |
| O6 | The Gauss map's transfer operator: four eigenvalues, the eigenfunction 1/(1 + x), the trace | held (12) |

Four slips of mine in the methods, all on the record (imprecision 17). None touched a prediction.

a. Projections in double precision. I formed each spectral projection as a product of the matrices
   (L - m)/(e - m). For the 120-cell, with 27 eigenvalues some of them close together, that product is
   accurate only to 1e-3. Replaced: the minimal polynomial is now found in exact whole-number arithmetic
   for all 23 graphs, and the 120-cell's projections are computed with 70 digits, column by column.
b. A wrong assumption about coordinates. I took stop 1's 600-cell to sit where stop 10's 120 quaternions
   sit. It is the same shape turned differently, and the build stopped on a missing key. The comparison
   with the characters is now made on the graph of the quaternions themselves.
c. A false eigenvalue. The predictions named collocation as the method for the Gauss map. Collocation at
   Chebyshev points gives the four predicted eigenvalues, but also a fifth, 0.021, that drifts with the
   number of points and belongs to no eigenfunction, so its trace (0.792) is useless. Replaced by the
   operator's matrix on powers of (x - 1), with entries from zeta values to 80 digits. The collocation
   values are kept beside the new ones in the table.
d. Two faulty checks in the judge. I measured how well stop 20's eigenvalues are roots of the minimal
   polynomial by a relative residual, which is meaningless at the eigenvalue 0. And I took one random
   vector as a second witness for the polynomial's degree; a vector can miss a whole eigenspace, and for
   the cube it did (degree 3 where 4 is right). Replaced by one exact Newton step, and by the largest
   degree over three random vectors with entries from -50 to 50.

What each check is worth. O2 b (the Hilbert-Schmidt value sqrt(k/(2(2k - 1))) as a ceiling), O2 c (the
traces 1/6, 1/90, 1/945), O3 e (the limit e, and the identification of Gessel's counts with stop 3's hook
numbers) and O5 b (b + 1/b) were worked out by hand before the build and met by computation. O3 a and b
test a recalled theorem against stop 19's count of zeros, which was made by a different method (winding
of the image curve). O6's four eigenvalues were recalled digits; the second is confirmed by a source, the
third and fourth rest on two methods agreeing to 1e-10. O1 a to d, O4 and O5 a, c are theorems; what they
test is the tables of stops 1, 6, 13 and 20 and my code.

Before the build (after the predictions were committed) the self-test showed only that the tools work:
the square of the Volterra matrix applied to 1, a 3 x 3 Toeplitz matrix, one Bessel series, one support
function, and the Legendre off-diagonal entries.

## What was built (data/operators/)

- spectral_projections (23 graphs), group_idempotents (9 characters), heat_semigroup (4 times),
  product_formulas (5 step counts).
- volterra_singular_values (10), volterra_powers (12), green_eigenvalues (10), green_traces (3).
- toeplitz_sections (19 polynomials of stop 19 and 7 symbols of prescribed winding), shift (2),
  real_symbols (2), szego_determinants (12), gessel (36).
- numerical_ranges (29). jacobi_perturbations (7), gegenbauer_jacobi (72). gauss_map (12).

## The pieces, in plain terms

An operator is a rule that turns one function, or one list of numbers, into another: a matrix is the
finite case. This stop is about what can be said of an operator from its spectrum, and what cannot.

The spectral theorem on the atlas's graphs. Each of the 23 regular shapes gives a matrix L (how a quantity
on the corners flows along the edges). L satisfies one polynomial equation of smallest degree, and that
degree is the number of distinct eigenvalues stop 20 found: 2 for every simplex, 3 for every
cross-polytope, 27 for the 120-cell. The polynomial has whole-number coefficients: for the icosahedron
x^4 - 16x^3 + 80x^2 - 120x. From it come the projections on the eigenspaces, and from those any function
of L: the heat flow exp(-tL), the inverse of L + 1, a square root. On the 600-cell the projections can be
written down without any eigenvector, from stop 13's character table of the binary icosahedral group:
entry (x, y) is (chi(1)/120) chi(x^-1 y). Heat on the 600-cell spreads to the even distribution at the
rate 9 - 3 sqrt 5 = 2.29 set by the smallest non-zero eigenvalue: after time 2 it is 1% from even.

Product formulas. If L = A + B and A, B do not commute, exp(-(A + B)) is not exp(-A) exp(-B). Taking n
small alternating steps repairs it, with error falling as 1/n; the symmetric arrangement falls as 1/n^2.
Measured on the icosahedron: slopes -1.008 and -2.0000. On the tesseract the four directions of edges
commute and the product is exact.

An operator with no eigenvalue. The Volterra operator integrates a function from 0 to x. It has no
eigenvalue at all and its spectrum is the single point 0, yet it is not small: its norm is 2/pi. What
shows the empty spectrum is the powers: the norm of V^k is close to 1/(2 k!), far faster than any
geometric decay. Its singular values 2/((2k - 1) pi) hold to 8e-17. Its relative, the Green's operator of
a vibrating string, has eigenvalues 1/(n^2 pi^2), and the traces of its powers are the integrals of its
kernel: 1/6, 1/90, 1/945. That is Euler's zeta(2), zeta(4), zeta(6) again, reached in stop 19 through
the primes and here through a string.

Toeplitz matrices and the index. A Toeplitz matrix has the same entry along each diagonal; the entries are
the Fourier coefficients of a function on the circle, the symbol. The infinite matrix can fail to be
invertible in a way no finite matrix can: it has an index, equal to minus the number of times the symbol
winds round 0. The finite sections remember it: of a 1,000 x 1,000 section, exactly as many singular
values collapse to zero as the winding number, and the rest stay away (the next one is at least 1.8% of
the largest). With stop 19's 16 polynomials as symbols the count equals stop 19's count of zeros inside
the unit circle, every time: 0, 1, 1, 0, 0, 2, 1, 0, 0, 2, 3, 0, 2, 1, 0, 2. The shift matrix is the
extreme case: its only eigenvalue is 0, but the matrix J - c is within c^100 of singular for every c
inside the unit disc. Eigenvalues of the finite sections say nothing about the infinite operator there.

Szego and counting. The determinants of the sections of exp(z + 1/z) converge to e (to 1e-15 at size
10). Expanded as a series in the strength c of the symbol, the determinant of size n counts
permutations whose longest increasing run is at most n: the Catalan numbers 1, 1, 2, 5, 14, 42, 132 for
n = 2, and 1, 1, 2, 6, 23, 103, 513, 2761, 15767 for n = 3. These equal the sums of squares of stop 3's
hook numbers over diagrams with at most n rows, in all 36 cases.

The numerical range. The set of values (Ax, x) over unit vectors x is always convex. For the cyclic shift
on n points it is the regular n-gon of stop 1 (area 3 exactly for the 12-gon); for the shift matrix of
size n, which has only the eigenvalue 0, it is a disc of radius cos(pi/(n + 1)); for a 2 x 2 matrix an
ellipse with the eigenvalues as foci. The spectrum alone cannot tell the first two apart from their
sizes: the numerical range can.

Jacobi matrices. A tridiagonal matrix is a chain: each site talks to its neighbours. The free chain has
eigenvalues filling [-2, 2]. Changing one end by b pulls exactly one eigenvalue out of the band, to
b + 1/b, but only when b is larger than 1 in size: a weak change at the end binds nothing. The same
matrices, with other entries, hold stop 6's Gegenbauer polynomials: their zeros are the eigenvalues, in
all 72 cases to 4e-14.

The Gauss map. Taking the fractional part of 1/x again and again produces the continued fraction of x.
The operator that carries a density of points one step forward has eigenvalue 1 with eigenfunction
1/(1 + x), Gauss's density, and then -0.3036630029, 0.1008845093, -0.035496159: the rates at which any
smooth density settles to Gauss's. The sum of all eigenvalues equals a sum over the map's fixed points,
0.771125523656 both ways.

## Joins to earlier stops

- Stop 1: the coordinates of the 23 shapes; the areas of the regular polygons.
- Stop 3: hook numbers of partitions, by stop 3's tool (Gessel's counts).
- Stop 6: zeros of the Gegenbauer polynomials.
- Stops 10 and 13: the 120 quaternions and the character table of the binary icosahedral group.
- Stops 17 and 19: the 19 polynomials, with stop 19's zeros inside the circle and winding numbers;
  stop 19's zeta(2k)/pi^(2k).
- Stop 20: the graphs' eigenvalues and multiplicities.

## Not predicted, read from the data

- The smallest singular value of J - c is (1 - c^2) c^100: the logarithms differ from 100 log c by
  -0.2876820725 and -1.0216512475, which are log 0.75 and log 0.36 to ten digits.
- For the three cyclotomic polynomials (zeros on the circle) the smallest singular value falls by 3.97,
  3.94, 3.94 when the size goes from 250 to 1,000: like 1/size.
- For the real symbol 2 cos t + cos 2t the gap to the maximum shrinks 15.66-fold from size 100 to 400
  (16 would be 1/size^2), and the gap at the maximum is twice the gap at the minimum (2.02, 2.006): the
  ratio of the symbol's curvatures there, 6 and 3.
- Szego's determinants approach e from below, and faster than geometrically: the shortfall is 0.44,
  0.052, 0.0034, 1.4e-4, 4.1e-6, 8.6e-8, 1.4e-9, 1.7e-11, 1.7e-13 for sizes 1 to 9.
- Gessel's counts for n = 4: 1, 1, 2, 6, 24, 119, 694, 4582, 33324.
- k! times the norm of V^k: 0.6366, 0.5688, 0.5449, 0.5331, 0.5262, 0.5217, 0.5185, 0.5161, 0.5143,
  0.5128, 0.5116, 0.5106. From k = 2 on it lies within 0.009 below the Hilbert-Schmidt value, within
  0.00012 at k = 12.
- Minimal polynomials: 24-cell x^5 - 34x^4 + 416x^3 - 2144x^2 + 3840x; the 120-cell's has degree 27 and
  the product of its 26 non-zero roots is 878,608,684,800. Stop 20's eigenvalues of the 120-cell moved by
  at most 1.8e-14 when refined to 70 digits.
- In the 5 x 5 random matrices w(A^k) stayed at least 2.7% below w(A)^k.
- Further eigenvalues of the Gauss map: 0.0128437904, -0.0047177775, 0.0017486751, -0.0006520209,
  0.0002441315, -0.0000916891, 0.0000345165, -0.0000130177. The source check then turned up a conjecture
  of Flajolet and Vallee (1995): the ratio of each eigenvalue to the next tends to minus the square of
  the golden ratio, -2.618. Looked at after the fact, not predicted: the ratios are -2.76, -2.72, -2.70,
  -2.68, -2.67, -2.66, -2.66, -2.65 for eigenvalues 5 to 12, and Alkauskas's refinement
  (1 + 1.102/sqrt n + d(n)/n) times the power of the golden ratio fits with d(n) settling from 0.43 to
  0.38. The golden ratio of stop 1's icosahedron, in the statistics of continued fractions.

## Limits

1. Finite matrices throughout. The infinite operators (Volterra, Green, Toeplitz, the Gauss map) appear
   as truncations: 400 Legendre functions, sections of size 250 to 1,000, 60 powers of (x - 1). No
   unbounded operators, no self-adjoint extensions, no continuous spectrum computed as such.
2. The 120-cell's projections were tested on columns, not as whole 600 x 600 matrices: the column of one
   corner for all 27 (eigen-equation, idempotence, completeness), 28 random pairs of the 351 for orthogonality,
   3 other corners for symmetry, and the traces as 600 times one diagonal entry. Its functions of L were
   formed from eigenvector projections, which agree with the 70-digit columns to 1.9e-15.
3. That the minimal polynomial annihilates the matrix is shown modulo three primes near a million, not
   over the whole numbers.
4. Toeplitz: polynomial symbols and two others. The collapsed singular values are seen as rounding-level
   zeros (1e-17 of the largest); their true exponential size was not resolved. No Fisher-Hartwig symbols,
   no block Toeplitz matrices, no Wiener-Hopf factorisation.
5. Pseudospectra only for the shift, at two points. Numerical range by support functions in 360 directions.
6. The Gauss map: the third and fourth eigenvalues, the value 0.7711 of the trace and my matrix formula
   were not found in a source (rows 469 to 471); they rest on two methods agreeing. Also not found
   stated on the lines read: the traces of the Green's operator as zeta values (454), the slow fall with
   zeros on the circle (457), the 1/size^2 rate (460), Gessel's identity as such (462), the disc of the
   shift matrix and the ellipse (464), b + 1/b (466). Those rest on my derivations and the computation.
7. No C*-algebras, no Fredholm theory beyond the index of Toeplitz operators, no semigroups beyond the
   heat flow, no invariant subspaces, no operator ideals beyond trace and Hilbert-Schmidt.

## Reproduce

    uv run python -m atlas.stop24.build   # about 11 seconds; needs the data of stops 1, 6, 13, 17, 19, 20 and the tools of stops 3, 10
    uv run python -m atlas.stop24.judge
