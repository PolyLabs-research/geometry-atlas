# An exact certificate for Observation C(a), the grand antiprism: predictions before any code

2026-12-13. Michael said "Back to the research". The review showed that Observation C (Winter's Question 3.19) rests on floating
point with no margin on non-edges. This study makes case (a), the grand antiprism, exact. One exact example is enough for the
negative answer. These predictions are written before scripts/certify_ga.py exists.

## Method (no floating point in any decision)

- **Arithmetic.**
  - Coordinates live in Q(sqrt5), the 600-cell's field.
  - The theta_2-eigenvectors live in K = Q(sqrt5)(sqrt Delta), for one Delta in Q(sqrt5) that is not a square.
  - Elements are tuples of Python Fractions.
  - Signs are decided exactly by comparing squares: for a + b sqrt5, and then for p + q sqrt Delta. No rounding is involved.
- **The shape.**
  - The 120 vertices of the 600-cell (circumradius 1), exactly.
  - Remove the great decagon in the plane of (1,0,0,0) and (phi/2, 1/2, 1/(2 phi), 0), and the decagon in the orthogonal plane.
  - G is the graph of 600-cell edges (squared length (3 - sqrt5)/2) among the remaining 100 vertices.
- **The theta_2-eigenspace without large linear algebra.**
  - X1 is the 100 x 4 coordinate matrix, X2 = A X1. If A X2 = a X1 + b X2 exactly, then span(X1, X2) is A-invariant.
  - Its eigenvalues are (b +- sqrt Delta)/2 with Delta = b^2 + 4a, and X_theta = (theta - b) X1 + X2 is an eigenvector matrix.
- **Multiplicity and rank.** Sylvester's law of inertia: count the eigenvalues of A above a rational t exactly, by fraction-free
  elimination of the integer matrix q A - p I (t = p/q).
- **The hull.**
  - The candidate facets come from a floating-point hull. Each one is then verified exactly: the normal n is in K^4 with
    <n, x> = 1 on its vertices, and <n, x> < 1 on every other vertex.
  - Completeness: each facet's 2-faces (its intersections with other verified facets in affine dimension 2) must form a closed
    surface. Every side of every 2-face must lie in exactly two of the facet's 2-faces. The facet-ridge graph of a polytope is
    connected, so this proves that no facet is missing.
  - Edges are the sides of 2-faces.
- **Izmestiev's entries.**
  - For each edge, the polar face is the polygon of the normals n_F of the facets around it, in the cyclic order given by
    their shared 2-faces.
  - Its area squared is the squared norm of the bivector (1/2) sum (y_i - y_0) ^ (y_{i+1} - y_0), which lies in K.
  - The squared entry is that area squared divided by |x_u ^ x_v|^2, also in K.

## Checks, with the expected result

- C1 (control: the shape):
  - 120 vertices of norm 1; the two removed sets have 10 vertices each;
  - 100 vertices remain, with 500 edges, degree 10.
- C2 (the eigenspace):
  - A X2 = a X1 + b X2 holds exactly for some a, b in Q(sqrt5), on all 400 entries;
  - Delta = b^2 + 4a is positive and not a square in Q(sqrt5);
  - theta_2 = (b + sqrt Delta)/2 is within 1e-6 of 10 - 1.771489 = 8.228511;
  - X_theta has rank 4 and satisfies A X_theta = theta_2 X_theta exactly.
- C3 (the multiplicity): for rationals t1 < theta_2 < t2 (both inequalities checked exactly), A - t1 I has exactly 5 positive
  eigenvalues and A - t2 I exactly 1. So theta_2 is the second largest eigenvalue of A, with multiplicity exactly 4.
- C4 (the hull of X_theta):
  - every candidate facet is verified exactly, and the closure test passes;
  - the f-vector is (100, 500, 720, 320);
  - the edge set equals G.

  So the realization is theta_2-spectral, exactly.
- C5 (control and combinatorial type):
  - the same certificate passes for the standard grand antiprism X1;
  - the facets of conv(X_theta) have the same vertex sets as those of conv(X1), under the identity labelling.

  So the theta_2-realization is combinatorially equivalent to the grand antiprism. That answers the face-lattice question left
  open in the note for this shape.
- C6 (non-constant Izmestiev entries): the squared edge entries of H(conv X_theta), exact in K, take at least two values. The
  max/min ratio of the entries is 1.569 +- 0.001, as in floating point.

If C2-C6 hold, then by Lemmas 6.1 and 6.2 no affine image of the theta_2-realization satisfies Winter's Theorem 3.14. That answers
Question 3.19 in the negative, with an exact, computer-checked proof.

## Read, not predicted

- The exact a, b and Delta.
- The minimal polynomial of theta_2 over Q.
- The number of distinct edge entries.
- The running time.
