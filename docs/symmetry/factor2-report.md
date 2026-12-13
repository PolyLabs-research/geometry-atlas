# Why the factor 2 is exact: report

2026-12-13. Michael: "Explains the exact factor of 2".
- Predictions and the derivation: docs/symmetry/factor2-predictions.md, commit 2df1f62, before the checking code.
- Data: data/symmetry/factor2_checks.json.
- Script: scripts/factor2_checks.py, about 10 seconds.

## Result: 4 of 4 held

| | Check | Result |
|---|---|---|
| F1 | closed form against the all-facets Izmestiev matrix, 20 random chamber points each of A4, B4, F4 and D4; cells around every edge type as assumed | held: worst relative error 5.7e-15 (absolute values, not just ratios); cells as assumed at all 80 points |
| F2 | the formula exactly, at the theta_2-drawings of A4+, B4+, F4+ (number field of the certificates), all 6 edge types | held |
| F3 | flip symmetry exactly at p*: a1 = a4, a2 = a3, b1 = b4, b2 = b3 for A4 and F4; fails for B4 | held |
| F4 | control: the reciprocal rule T_ij ~ a_i a_j/(b_i b_j) is wrong (error > 5% at every point) | held: its smallest error is 52% |

D4 had not been looked at before the predictions, and the formula holds there too. D4's "big" cell opposite the centre node is
itself a tetrahedron (its triple is A1 x A1 x A1); the derivation never needed the big cells to be large.

## The explanation

For a free orbit polytope Q = conv(W+ p) of a rotation group in rank 4, let T_ij be the sum of Izmestiev's entries over the edges
of type ij at one corner. Let a_i = <p, n_i> be the distance to wall i, and b_i = <p, omega_i>. Then

    T_ij = 4 a_k a_l / (b_k b_l |det(s_1 p, s_2 p, s_3 p, s_4 p)|),   {k, l} = the two nodes not in {i, j}.

So T_ij = (constant) x_i x_j with x_i = b_i/a_i. The proof takes five lines and has three ingredients:
- **The tetrahedral cells.** They are copies of the "reflection tetrahedron" with corners s_1 p, ..., s_4 p, which has exactly
  one edge of each type. In the dual basis sigma of those corners, its polar point is sum sigma_m.
- **The big cells.** The cell opposite node k lies in the hyperplane <omega_k, x> = b_k, because its rotations fix only the line
  of omega_k. Its polar point is omega_k/b_k, which works out to sum sigma_m - (2 a_k/b_k) sigma_k.
- **The edge's polar polygon.** It is the triangle of these three points: once when m_ij >= 3, twice (two mirror copies) when
  m_ij = 2. A corner has two edges of the first kind and one of the second, so the corner total is the same expression either
  way. It comes out as a wedge of two dual-basis vectors, and Jacobi's complementary-minor identity turns that into the
  determinant.

The factor 2 then follows in three steps:
- A4 and F4 have the diagram flip 1 <-> 4, 2 <-> 3. It is realized by an orthogonal map that commutes with the sum of the
  generators, so it fixes the slowest drawing.
- So a and b are symmetric (a1 = a4, a2 = a3, and the same for b), and the formula gives T12 = T13 = T24 = T34.
- A corner has two edges of type 12 (r12 and its inverse) but one of type 13 (r13 is an involution). So the per-edge entry of
  type 13 is twice that of type 12.

B4 has no flip, so its six entries all differ.

The formula is exact wherever its combinatorial assumption holds, and the factor 2 holds at any point the flip fixes, not only at
the theta_2-drawing. The looks showed this, with the factor 2 at every flip-fixed point tried. The assumption is about which cells
surround each edge: the reflection tetrahedra, plus the two big cells of the triples containing the edge's pair. It holds at every
point tested and is certified exactly at the theta_2-drawings, but it is a hypothesis of the (H) kind, not proved for every point.

The exact values at the theta_2-drawings:
- A4+: x = (1, 4/3, 4/3, 1) up to scale, so T14/T12 = 3/4 and T23/T12 = 4/3.
- F4+: x = (1, 2 - 1/sqrt2, 2 - 1/sqrt2, 1).

## Fact and assumption

- **Proved:** the formula, given the cell structure; the corollary (factor 2), given the formula, the flip symmetry and Theorem B.
- **Checked:** the cell structure at 80 random points in floating point; the formula's value exactly at the three
  theta_2-drawings.
- **Assumed:** the cell structure at untested points.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/factor2_checks.py   # about 10 seconds
