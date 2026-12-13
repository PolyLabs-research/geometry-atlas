# Why simple shapes make the slowest spring vibration equal lambda_2: predictions before any code

2026-12-13. Michael: "Let's try and work out why simple shapes do that to vibrations". Written and committed before
scripts/vibrations_data.py exists. Data so far (docs/symmetry/spectral-report.md): the smallest nonzero eigenvalue mu of the spring
stiffness matrix K equals lambda_2 for every simple shape (d edges at each corner in d dimensions) except the 6 simplices; every
one of the 117 non-simple shapes computed has mu below lambda_2. Looked at before writing this: the spectra and slowest modes of
five simple shapes (truncated tetrahedron, cube, octahedron; A4:1100; B4:1100). For three of them the slowest mode is single,
fully symmetric and nearly radial, while lambda_2 has d independent patterns.

## The proposed explanation, in three pieces (my derivations)

Notation: R = rigidity matrix (one row per edge), K = R^T R, G = R R^T (same nonzero eigenvalues), L = Laplace matrix of the
corner graph, Gamma = Gram matrix of the unit vectors along the edges at one corner (all corners alike).

1. Symmetric movements. A field of movements that commutes with the reflection group (delta at g v = g delta at v) moves the two
   ends of every edge by mirror images, because every edge's ends are swapped by a reflection whose mirror is perpendicular to
   the edge. So their difference lies along the edge, the spring sees all of it, and K delta = (L x I) delta on such fields.
   Hence each eigenvalue of L on these fields is also a spring frequency.
2. A floor for simple shapes. |R^T y|^2 = sum over corners of y_v^T Gamma y_v for edge tensions y, so mu >= 2 gamma_min, the
   smallest eigenvalue of Gamma. When the weakest local tension pattern is the same on every edge of a kind, a symmetric tension
   reaches the floor, so mu = 2 gamma_min, and by piece 1 that number is a Laplace eigenvalue of a symmetric movement field.
3. Non-simple shapes have more edges than dimensions at a corner, so Gamma is singular (gamma_min = 0): no floor, and tensions can
   balance locally. Simplices have a floor (2 gamma_min = 1), but their weakest local pattern is lopsided (tensions summing to
   zero), not symmetric.

## Checks, with the expected result

V1. Piece 1, all 373 shapes: the symmetric movement fields form a space of dimension equal to the number of rings of the stored
construction; on it K delta = (L x I) delta (relative residual below 1e-9); each of its eigenvalues is an eigenvalue of L with
multiplicity at least d.

V2. Piece 2's floor is reached, all 83 simple shapes (simplices included): mu = 2 gamma_min (relative 1e-6). Less sure: the floor
is only a bound, reached here by my hand checks of four shapes.

V3. Which pattern reaches it: for the 77 simple shapes other than simplices, 2 gamma_min equals the smallest eigenvalue of L on the
symmetric movement fields, and that equals lambda_2; for the 6 simplices, 2 gamma_min is smaller than every such eigenvalue.

Each holds only if every case holds.

## Not predicted, left open

Why, for these shapes, no Laplace eigenvalue lies below the symmetric one (that is, why lambda_2 is the symmetric eigenvalue).
