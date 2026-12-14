# The closed form of Izmestiev's matrix in every rank: report

2026-12-14.
- Predictions and the derivation: docs/symmetry/rankd-predictions.md, commit 5f8e6e2, before the checking code.
- Data: data/symmetry/rankd_checks.json.
- Script: scripts/rankd_checks.py, about 6 seconds.

## Result: 3 of 4 held; the control G4 FAILED, in a useful way

| | Check | Result |
|---|---|---|
| G1 | formula against vertex-local Izmestiev totals, 11 groups of rank 4-6, 4 random points each; 2d facets at a corner; (E) by the tangent cone | held: worst relative error 1.4e-14 (E6, 25,920 vertices); 2d facets everywhere; (E) everywhere |
| G2 | weights c_ij = T_ij/nu_ij make the orbit polytope the slowest drawing (A4, B4, F4, A5, D5; whole graphs) | held: multiplicity d, residual <= 1.4e-14, gap >= 1.1 |
| G3 | D4's plain weights lie in the family: the D4+ theta_2-drawing has equal per-edge Izmestiev entries | held: spread 2.4e-15 |
| G4 | control: in rank 3 the formula fails (> 5%) for the edge type with m_ij = 2 | FAILED: it holds there too (error <= 1.2e-15, B3 and H3) |

Groups in G1: A4, B4, D4, F4; A5, B5, D5; A6, B6, D6, E6.

## G4 failed: the formula also holds in rank 3

I predicted a failure because in rank 3 the big cell of a pair with m_ij = 2 is not a facet. It collapses to the edge itself. But
its would-be polar point omega_k/b_k still satisfies <e_i, y> = <e_j, y> = 1, so it lies on the polar segment of the edge. The
involution r_ij fixes omega_k, maps the polar line to itself and swaps the segment's endpoints, so it fixes only the segment's
midpoint. Hence omega_k/b_k is the midpoint. The segment is therefore twice [y_Delta, omega_k/b_k], which is exactly what the
formula uses.

So the formula holds for every rank d >= 3. The proof only needs the polar face of each edge to be the simplex
(y_Delta, omega_k/b_k : k not in {i, j}), or that simplex together with its image under r_ij. It does not need the big cells to
be facets. The prediction is kept as a failure. The extension to rank 3 rests on this short argument and on G4's own data, not on
a new registered check.

## What it means

**The formula.** For W irreducible of rank d >= 3, p in the open chamber, and Q = conv(W+ p) with the polar faces above:

    T_ij = 2^(d-1)/(d-2)! * prod_{k not in {i,j}} (a_k/b_k) / |det(s_1 p, ..., s_d p)|.

So T_ij is proportional to x_i x_j with x_i = b_i/a_i. In rank 4 this is the note's Proposition 6.3.

**Explicit weights.** For the weights c_ij = T_ij/nu_ij, Izmestiev's matrix of Q is proportional to mu I - L_c. By the argument
of Section 4, lambda_2(L_c) then has multiplicity exactly d with Q's coordinates as eigenspace (G2 checks this on whole graphs).
So each orbit polytope is the slowest drawing for explicit weights.

**Where bottlenecks can occur.** The explicit weights form a (d-1)-parameter family in the space of all weightings, which has
dimension C(d,2) - 1. On this family, lambda_2 is provably the symmetric eigenvalue. The bottleneck failures seen earlier can
only happen off it.

**Plain weights.** They lie in the family exactly when nu_ij = x_i x_j has a positive solution. That is always possible in rank
3. In rank >= 4, among finite Coxeter diagrams, it is possible only for D4, the only star (centre twice the leaves; G3 confirms
it at D4's theta_2-drawing). This explains three earlier findings:
- Corollary 5.3 (rank 3) works with plain weights.
- The snub 24-cell behaved like a Wythoffian polytope.
- A4, B4, F4 (and H4) needed exact certificates for the plain theta_2.

## Fact and assumption

- **Proved:** the formula, given the polar-face structure; the explicit-weights corollary, given the formula.
- **Checked, in floating point:** the polar-face structure at all points tested (2d facets at a corner, (E) by the tangent
  cone), and the formula's values at 44 points in ranks 4-6 and 6 points in rank 3.
- **Derived from the diagrams, not computed:** which diagrams admit plain weights in the family.
- **Not proved:** the polar-face structure for every point of every chamber. This is hypothesis (H) again.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/rankd_checks.py   # about 6 seconds
