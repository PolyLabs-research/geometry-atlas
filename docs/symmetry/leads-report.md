# The two leads: report

2026-12-14. Michael: "the two leads."
- Predictions and the derivation: docs/symmetry/leads-predictions.md, commit 14ab918, before the checking code.
- Data: data/symmetry/leads_checks.json.
- Script: scripts/leads_checks.py, under a second. The exact parts use a small polynomial class over Q of their own, so there is
  no new dependency.

## Result: 11 of 11 held

| | Check | Result |
|---|---|---|
| A1 | exact identities for stars with k = 1 to 5 leaves, every cosine a symbol | held: T on the leaves, the center and u; the characteristic polynomial; the identity (iii) |
| A2 | k = 2: (T + I)(A_2 n_1 - A_1 n_2) = 0, and det(tI - T) = (t + 1)(t^2 - (4 - 8D) t + 16D^2 - 8D - 5) | held, as polynomial identities |
| B1 | the closed forms against the stored minimal polynomials of the icosahedron, snub cube, snub dodecahedron and snub 24-cell | held, exact (the icosahedron also against stop 20's stored spectrum) |
| B2 | D(D4) = D(B3) = D(G2) = 1/4; stored characteristic polynomials of T = (t - λ_k)^(k-1) times the plane's factor | held, exact |
| C1 | the actual Cayley graphs (12, 24, 60, 96 vertices): θ₂ equals the closed form, with multiplicity d | held: agreement to 2e-14; multiplicities 3, 3, 3, 4 |
| C2 | the fields from the eigenspace in (ii) and from the plane's θ₂-vector are eigenvectors of each graph | held: residuals at most 4e-15 |
| C3 | snub 24-cell: the θ₂-vector lies in the triality-fixed plane span{n2, n1 + n3 + n4} | held |
| C4 | the icosahedron's −1 drawing is an octahedron, each point hit twice | held |
| D1 | control, antiprisms n = 3 to 12: T has eigenvalues 0 and 2cos(2π/n) ± 2cos(π/n), so −1 appears only at n = 5 | held |
| D2 | control, folding paths (A5 -> B3, E6 -> F4) changes D, and the top eigenvalues of T are not proportional | held: ratios 3.2867... and 2.2686..., against exactly 2 for D4/B3 |
| D3 | control, 20 random real stars: θ(3) - 2θ(2) = 4D - 1 for both roots of the plane | held: worst error 5e-15 |

## Lead A: the −1 comes from the diagram's shape

Call a diagram a star if one center node is joined to k leaves and the leaves commute with each other.
- **The theorem.** In a star, the leaf combinations sum x_l n_l with sum x_l A_l = 0 form an eigenspace of T with eigenvalue
  (k^2 - k - 4)/2. The angles do not matter.
- **Rank 3.** Every irreducible rank-3 group (A3, B3, H3) is a star with two leaves (the middle node is the center). So k = 2
  gives −1 for all three 3D snubs.
- **D4.** It is a star with three leaves, and the same space carries the eigenvalue 1, twice.

How it works for k = 2. Take v = A_2 n_1 - A_1 n_2.
- The half-turn between the two leaves reverses v.
- The two rotations about the center, each with its inverse, add up to zero on v.
- So T v = −v.

What it looks like (the octahedron was predicted, the rest read). Draw each vertex w x_0 of the snub at w v:
- the icosahedron (the snub tetrahedron) gives an octahedron, each point twice;
- the snub cube gives a cube, each point three times;
- the snub dodecahedron gives an icosahedron, each point five times;
- the snub 24-cell's eigenvalue-1 space draws a 16-cell.

## Lead B: the factor 2 is "three leaves against two, at the same Gram determinant"

**The plane.** On the remaining plane span{n_c, ω_c}, T acts by a 2 x 2 matrix M(k, D). It depends only on the number of leaves k
and on the Gram determinant D = 1 - sum A_l^2.
- **Closed form.** θ₂ of every 3D snub is 2 - 4D + √(9 - 8D):
  - √5 for the icosahedron (D = 1/2);
  - 1 + √7 for the snub cube (D = 1/4);
  - φ + √(6 + √5) for the snub dodecahedron (D = 1/(4φ^2)).
- **More leaves.** M(k, D) = (k - 1) M(2, D) + (k - 2)((k - 5)/2 + 4D) I.

**Folding.** Folding a star's leaves keeps D, because the squared cosines at the center add. Two leaves at 60 degrees from the
center fold into one at 45 degrees: 1/4 + 1/4 = 1/2. So D4, B3 and G2 all have D = 1/4.

**Why exactly 2.** For D4, k = 3, so T on its plane is 2 x (B3's T on its plane) + (4D - 1) I, and 4D - 1 = 0. That gives the
exact factor 2, conjugates included.

**The folding guess was half right.**
- Folding explains why D4 and B3 share D.
- The factor itself is k - 1 = 2.
- The shift cancels only because D = 1/4. D3 shows the shift 4D - 1 at every other D.
- Folding paths, which are not stars, changes D and gives no proportionality (D2).

## Fact and assumption

- **Proved:** (i) to (iii) for star diagrams, in the reflection (Tits) representation, for any cosines. The proof is the derivation in
  the predictions file. It is also checked as exact polynomial identities for k = 1 to 5 (A1, A2). For k >= 4 the diagrams are not
  finite, but the algebra holds.
- **Exact against stored data (B1, B2).** These are the numbers that started the leads, so B confirms the formulas, not new data.
- **Floating point:** C1 to C4 on the actual graphs, and D1 to D3.
- **Taken from Proposition E and the certificates:** that θ₂ of these snub graphs is T's top eigenvalue. C1 confirms it directly on
  the graphs.
- **Not machine-checked for every k.** Theorem (i) to (iii) for all k would be a clean Lean target, with no `sorry` and the
  statements registered as Prop definitions first. It is not done here.

## Erratum (2026-12-14, found while writing the Lean statements)

leads-predictions.md (v) says that merging two orthogonal leaves with cosines a and b gives the cosine √(a^2 + b^2). The merged
leaf's cosine is (a + b)/√2, which equals √(a^2 + b^2) only when a = b.

Foldings merge leaves exchanged by a diagram symmetry, so a = b there. The conclusions above, and every check, stand: B2 computed
D directly. The correct statement is `FoldCosine` in lean/AtlasProofs/StarSnub.lean (docs/symmetry/lean-star-predictions.md).

## Read, not predicted

- **Path diagrams, which are not stars, have no forced eigenvalue in general.** Eigenvalues of T:
  - A4: ±√6 and 3 ± √13, because its diagram flip splits T;
  - B4: -2.1354, -0.8006, 2.9183, 8.0176;
  - F4: -2.4513, -0.3026, 2.2087, 8.5452;
  - H4: -1.9403, -0.8245, 3.0728, 8.9280.
- **The one antiprism with −1, n = 5,** is the icosahedron with two opposite vertices removed.
- **The m-gon (k = 1)** fits the same formula: 2cos(2π/m) = 2 - 4D, with D = sin^2(π/m).

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/leads_checks.py   # under a second
