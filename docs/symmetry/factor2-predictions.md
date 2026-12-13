# Why the factor 2 is exact: an explanation and its checks, predictions before the checking code

2026-12-13. Michael: "Explains the exact factor of 2". In the exact certificates of the A4+ and F4+ examples (certificate-4d-report),
the largest Izmestiev edge entry (the edges of r13 and r24) was exactly twice the smallest (r12 and r34).

## What the looks showed (unregistered, floating point; scripts in /tmp, not kept)

1. The factor 2 is not special to the theta_2-drawing. It holds for every orbit polytope conv(W+ p) whose point p is fixed by the
   diagram flip. It fails for points that are not, and in B4, whose diagram has no flip.
2. In every orbit polytope tried (A4, B4, F4, random points), the per-corner totals T_ij (the sum of Izmestiev's entries over the
   edges of type ij at one corner) satisfy T12 T34 = T13 T24 = T14 T23 to 1e-15. Equivalently, T_ij = x_i x_j.
3. The fitted x_i equal b_i/a_i up to a common factor (log spread 1e-15), where:
   - a_i = <p, n_i> is the distance to wall i;
   - b_i = <p, omega_i>, with omega the dual basis of the unit normals.
4. Around an edge of type ij the cells are:
   - the two "big" cells for the triples {i, j, k} and {i, j, l}, where {k, l} is the complement of {i, j};
   - one tetrahedron if m_ij >= 3, two if m_ij = 2.

## The explanation (derived after the looks, before the checks below)

Work in the odd orbit, where the tetrahedral cells sit as Delta = conv(e_1, ..., e_4), e_m = s_m p. Let sigma be the dual basis
of e, so <e_m, sigma_n> = delta_mn.
- **The tetrahedron.** Its polar point is y_Delta = sum_m sigma_m.
- **The big cell opposite k.** It is the odd half of the orbit of the parabolic subgroup W_{[4] - k}. Its rotations fix only the
  line of omega_k, so it lies in the hyperplane <omega_k, x> = b_k, and its polar point is omega_k/b_k. Since s_m fixes omega_k
  for m != k, and <s_k p, omega_k> = b_k - 2 a_k, this polar point equals y_Delta - (2 a_k/b_k) sigma_k.
- **The polar polygon of the edge e_i e_j.** It is the triangle (y_Delta, y_k, y_l) when m_ij >= 3. When m_ij = 2 it is two
  congruent copies of that triangle, swapped by the involution r_ij. In both cases the per-corner total is
  T_ij = 2 area / |e_i ^ e_j| = |(2a_k/b_k) sigma_k ^ (2a_l/b_l) sigma_l| / |e_i ^ e_j|.
- **Jacobi's complementary minor identity.** For a basis and its dual, |sigma_k ^ sigma_l| = |e_i ^ e_j| / |det(e_1, ..., e_4)|.

Hence

    T_ij = 4 a_k a_l / (b_k b_l |det(s_1 p, s_2 p, s_3 p, s_4 p)|),    {k, l} = [4] - {i, j}.

This is the product form x_i x_j with x_i = b_i/a_i.

**The factor 2.** The diagrams of A4 and F4 have a flip f. It is realized by an orthogonal map O with O n_i = n_f(i). O commutes
with T, the sum of the rotations over the generators, because the set of generators is flip-invariant. theta_2 is a simple root
and p* lies in the open chamber, so O p* = p*. That gives a_1 = a_4, a_2 = a_3, b_1 = b_4 and b_2 = b_3, hence T12 = T13 and
T24 = T34. A corner has two edges of type 12 (r12 and its inverse) and one of type 13 (r13 is an involution), so w13 = 2 w12.
B4's diagram has no flip, so its six entries differ.

What the derivation assumes is the cell structure in item 4 of the looks, and that the tetrahedra and the big cells are facets.
That is hypothesis (H) territory. It was certified exactly at the seeds and the theta_2-drawings, but not proved for every point.

## Checks, with the expected result

- F1 (the formula, broadly, including a group I have not looked at). For A4, B4, F4 and D4, at 20 random points each in the open
  chamber (seeded), the formula is checked against the all-facets floating-point Izmestiev matrix. Every per-corner total T_ij
  agrees with relative error below 1e-8, and the cells around every edge type are as in item 4.
- F2 (the formula, exactly). At the theta_2-drawings of A4+, B4+ and F4+, in the exact arithmetic of certify_orbits, the squared
  exact entries satisfy (nu_ij w_ij)^2 = (4 a_k a_l / (b_k b_l det))^2 * c for one common constant c. The test is the ratios
  T_ij^2 / T_12^2 against (a_k a_l b_3 b_4 / (b_k b_l a_3 a_4))^2, exactly in K, for all 6 types. a and b are taken in the
  invariant metric, and the ratios do not depend on the coordinates.
- F3 (the flip, exactly). At p*, a_1 = a_4, a_2 = a_3, b_1 = b_4 and b_2 = b_3 hold exactly for A4 and F4, and fail for B4.
- F4 (control: the formula is specific). The reciprocal rule T_ij ~ a_i a_j / (b_i b_j), which pairs each type with its own nodes
  instead of the complementary ones, is wrong. At every random point of F1, its error exceeds 5% for some pair. If it fit as well,
  the derivation would not single out the complementary cells.

## Read, not predicted

- The constant c (the scale of Izmestiev's matrix in each coordinate system).
- Whether D4's cell structure differs (its triple {1, 3, 4} is A1 x A1 x A1, so its "big" cell is itself a tetrahedron).
