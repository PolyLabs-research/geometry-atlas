# The star theorem in Lean: predictions before the proofs

2026-12-14. Michael: "great work, continue", after the leads report offered a Lean proof for any number of leaves.

The statements are in lean/AtlasProofs/StarSnub.lean, written as Prop definitions with no proofs, so no `sorry` is needed
(his rule). They use the definitions `IsStar`, `starT` and `starPlane`. This commit registers them, and the proofs come later as
`theorem name : Statement`.

| Lean statement | Claim in leads-predictions.md |
|---|---|
| `StarLeaf` | (i), on the leaves |
| `StarCenter` | (i), on the center |
| `StarEigenspace` | (ii): eigenvalue (k^2 - k - 4)/2 on {sum x_l n_l : sum x_l A_l = 0} |
| `StarMinusOne` | (ii) for k = 2: the −1 of the 3D snubs, with an explicit vector |
| `StarPlane` | (iii): T on span{n_c, u}, where u = n_c + w = D ω_c |
| `StarShift` | (iii): M(k, D) = (k - 1) M(2, D) + (k - 2)((k - 5)/2 + 4D) I |
| `StarClosedForm` | (iv) for k = 2: θ = 2 - 4D + √(9 - 8D) is an eigenvalue, with a nonzero eigenvector (when 0 < S < 1) |
| `SnubFactorTwo` | (vi): the same plane coefficients give θ for a two-leaf star and 2θ for a three-leaf star, both with S = 3/4 |
| `FoldCosine` | (v), corrected (see the erratum below) |

**The setting.** A unit center, orthonormal leaves, and <n_c, n_l> = -A_l, in a real inner product space. The number of leaves
k is arbitrary, and so are the real cosines, as long as such vectors exist.
- Not assumed: that the group is finite, that the cosines are positive, or that D > 0 (except where a statement says so).
- The snub operator is the note's: rotations about the center with their inverses, and half-turns between leaves once (i < j).
- Not formalized:
  - that these vectors are the simple roots of a reflection group;
  - that T's eigenvalues are eigenvalues of the snub graph (the argument with equivariant fields);
  - that θ is the graph's second-largest eigenvalue (Proposition E, and C1 of the leads report).

## Erratum, found while writing these statements

leads-predictions.md (v) says that merging two orthogonal leaves with cosines a and b gives the cosine √(a^2 + b^2). The merged
leaf's cosine is (a + b)/√2, and that equals √(a^2 + b^2) only when a = b.

Foldings merge leaves that a diagram symmetry exchanges, so a = b there. The conclusion, that D4, B3 and G2 all have D = 1/4,
therefore stands, and so does every check, since B2 computed D directly. `FoldCosine` states the correct version.

## Predictions

- **LS1.** All 9 statements are proved, with no `sorry` anywhere.
- **LS2.** At the closing commit, the 9 Prop definitions and the 3 definitions they use are textually unchanged from this commit.
- **LS3.** `#print axioms` lists only `propext`, `Classical.choice` and `Quot.sound`.
- **LS4.** leanchecker accepts the module. nanoda accepts the export of the 9 theorems together with the 13 earlier ones, and the
  axiom scan finds only the three standard axioms.
- **LS5.** No hypothesis beyond the star setting is needed (in particular no D > 0 and no finiteness), except where a statement
  says so. If a statement cannot be proved as registered, it is amended here first, and LS2 fails.

## Read, not predicted

- The length of the proofs and how long they take to write.
