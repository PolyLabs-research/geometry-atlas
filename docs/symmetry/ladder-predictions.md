# The ladder, stage 1: predictions

2026-12-14. Michael: "lets start climbing that ladder".

On the sphere the vibrations come in order of polynomial degree: constants, then the coordinates (degree 1), then the quadrics
(degree 2), and so on. Theorem A of the note says that a Wythoffian polytope's edge graph always gets the first rung right. This
stage builds the raw data object for the whole ladder: for every catalogue shape, every vibration and how much of it lives at
each polynomial degree. Written before any code was run on the catalogue.

## What is measured

- **Shapes.** The 373 catalogue shapes with stored coordinates (dimension 3 to 8, at most 5,000 corners), all Wythoffian
  polytopes of irreducible groups.
  - Corners are centred and scaled to the unit sphere.
  - Edges are the pairs at the smallest distance; their number is checked against the f-vector.
  - Laplacian with unit weights.
- **Frequencies.** The distinct eigenvalues 0 = λ⁽⁰⁾ < λ⁽¹⁾ < λ⁽²⁾ < … (equal within 10⁻⁷ relative). Rung j is the eigenspace
  E_j of λ⁽ʲ⁾, so rung 1 is the λ₂ eigenspace.
- **Layers.** P_k is the space of functions on the corners that are restrictions of polynomials of degree at most k. Layer k is
  P_k minus P_{k-1}: its orthogonal complement in P_k.
  - Layers are computed up to the degree where P_k holds every function, or up to the cap:
    - degree 14 in 3D, 13 in 4D, 10 in 5D, 9 in 6D, 8 in 7D, 7 in 8D;
    - every predicted degree below is within the cap.
- **Profile of an eigenspace.** Its energy in each layer: the squared norm of its projection, averaged over an orthonormal
  basis. The profile sums to 1.
  - Energies below 10⁻⁸ count as zero.
  - The eigenspace's **degree** is its highest layer with energy; its **lowest layer** is its lowest one with energy.
  - It is **pure** if all its energy is in one layer.

## Seen before this file

The quick unregistered check of 2026-12-14 (reported in the chat; its scripts are in /tmp/directions, not in the repository)
computed the degree of every eigenspace for 12 catalogue shapes:
- 3D: the cube, octahedron, icosahedron, dodecahedron, cuboctahedron, icosidodecahedron and truncated icosahedron;
- 4D: the 16-cell, tesseract, 24-cell, 600-cell and 120-cell.

Their lowest layers and profiles were not computed.

L2 below was suggested by one of them: the truncated icosahedron's λ₂ eigenspace has degree 5, the second exponent of H3.

## Predictions

**L1 (control: Theorem A).** In all 373 shapes, rung 1 has multiplicity exactly d.

**L2 (rung 1 follows the exponents of the group).** Setup:
- Take the construction by the shape's largest group W, with ringed set R.
- Aut_R is the set of diagram automorphisms that preserve R, and r′ is the number of Aut_R-orbits on R.
- The "even" exponents are those of W whose basic invariants Aut_R fixes:
  - all exponents if Aut_R is trivial;
  - the odd ones for A_n and E6, where the automorphism is −w₀;
  - for D_n, all but one copy of n−1 (the Pfaffian).

The prediction:
- (a) The degree of rung 1 is the r′-th smallest even exponent.
- (b) Rung 1's energy lies exactly in the layers numbered by the first r′ even exponents: positive in each of them, zero in
  every other layer.

The values for every shape were computed from group data alone by `scripts/ladder_predict.py` (no coordinates, no spectra) and are
committed with this file in `data/symmetry/ladder_predicted.json`:

| predicted degree | 1 | 2 | 3 | 4 | 5 | 7 | 9 | 11 |
|---|---|---|---|---|---|---|---|---|
| shapes | 92 | 34 | 135 | 31 | 64 | 8 | 2 | 6 |

The 92 shapes predicted at degree 1 are exactly the one-orbit shapes, the θ₂-spectral ones of Remark 4.2(b). One shape is not
predicted: the omnitruncated 24-cell (4d-0033, F4 with all rings). Its prediction depends on how the F4 diagram flip acts on the
invariants of degrees 6, 8 and 12, which I do not know.

Why I expect it:
- By Theorem A, rung 1 consists of the coordinate functions of P* = conv(W p*), that is, of the W-equivariant map with value p*
  at the base corner x₀.
- By Solomon's theorem, the equivariant polynomial maps form a free module over the invariants. Its basis is the gradients of the
  basic invariants, in degrees equal to the exponents. On one orbit the invariants are constant.
- So the equivariant maps of degree at most k, restricted to the corners, are spanned by the gradients of degree at most k.
- p* lies in Fix(W_J) and is fixed by Aut_R. A gradient that Aut_R reverses lands in the reversed part, orthogonal to p* (Schur
  orthogonality).
- If the gradients at x₀ are in general position, p* needs exactly the first r′ even ones.

Held if (a) and (b) hold for all 372 predicted shapes. Failures are listed. A degree lower than predicted would mean the gradients
at x₀ are not in general position, or that the shape has more symmetry than its largest group shows.

**L3 (rung 2 is the quadrics, at least in kind).** In every shape with at least three distinct frequencies, rung 2 has no energy
in layers 0 and 1, and positive energy in layer 2.
- This is a guess, not a consequence of any theorem.
- If it fails, something undercuts the quadrics: either a pattern built only from degree 3 and up (a bottleneck, like the
  288-cell's ±1 on its two 24-cells), or a second copy of the coordinate representation.
- Held if true for every such shape.

**L4 (control: Delsarte, Goethals and Seidel 1977).** Let s be the number of distinct inner products between distinct corners,
and t the design strength. In every shape with t ≥ 2s − 2, the corners carry a Q-polynomial association scheme whose idempotents
are the layers. So:
- every eigenspace is a layer, or a union of layers;
- the adjacency eigenvalue on layer k < s is θ_k = deg · G_k(α)/G_k(1), where:
  - G_k is the Gegenbauer polynomial for the sphere S^{d−1};
  - α is the inner product across an edge;
  - its multiplicity is dim Harm_k(ℝ^d);
- layer s takes the rest, with θ_s fixed by trace zero.

Held if, in every such shape, the computed frequencies and multiplicities equal deg − θ_k to 10⁻⁸, and every eigenspace is a union
of layers whose formula values coincide.

## Read, not predicted
- The ladder's height in each shape: the longest run of pure rungs of degrees 0, 1, 2, …, and the longest run of pure rungs with
  non-decreasing degree.
- Which shapes have the whole ladder in order, and where the others break.
- The number of pure rungs, and the profiles of the impure ones (blends).
- The omnitruncated 24-cell's rung-1 degree: 5, 7 or 11, which would show how the flip acts on the F4 invariants.
- Agreement across a shape's constructions.
  - 4d-0017, the rectified 24-cell, is predicted at degree 1 from F4 but at degree 3 from its B4 construction. The B4 value
    should be wrong, because its extra F4 symmetry pins p* down further.
- Layer dimensions, saturation degree, design strength and number of distances, per shape.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
