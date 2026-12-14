# The star theorem in Lean: report

2026-12-14. Michael: "great work, continue".
- Predictions and the 9 statements: docs/symmetry/lean-star-predictions.md and lean/AtlasProofs/StarSnub.lean, commit ec2de9a,
  before any proof. The statements are Prop definitions, so no placeholder proof was ever written.
- Proofs: the same file, below the registered statements (about 230 lines).
- Every check: lean/check.sh. Its full run with all 22 theorems passed on 2026-12-14 (exit 0, results below), but that log was
  not kept: I stopped the rerun meant to store it because another job was holding the CPU at 98 C. data/symmetry/lean_check.log
  is still the earlier run (13 theorems), to be refreshed with lean/check.sh.

## Result: LS1 to LS5 held

| | Check | Result |
|---|---|---|
| LS1 | all 9 statements proved, with no `sorry` in any Lean file | held |
| LS2 | the 12 registered definitions are unchanged since ec2de9a, and each statement is proved by a theorem of exactly that type | held |
| LS3 | `#print axioms`: only `propext`, `Classical.choice`, `Quot.sound` | held: the same three for all 9 |
| LS4 | leanchecker replays the module; nanoda checks the export of all 22 theorems; the axiom scan finds only the three standard axioms | held: leanchecker replayed StarSnub with the other modules; nanoda checked 32,483 declarations (all 22 theorems and everything they depend on) with no errors; the Lean kernel accepted the same export; the scan found exactly the three |
| LS5 | no hypothesis beyond the star setting | held: `StarClosedForm` uses its registered 0 < S < 1 only for y ≠ 0 |

A look (not registered): a separate build of commit ec2de9a and the final build print the 12 star definitions fully elaborated
(`pp.all`) byte for byte identically, 145,355 bytes each.

## What is now proved, for every number of leaves k

- **(i)** T n_l = ((k^2 - k - 4)/2) n_l + 4(k - 1)A_l n_c + 4A_l w, and T n_c = (k(k - 1)/2 + 4S - 2k) n_c + 2(k - 1) w
  (`StarLeaf`, `StarCenter`).
- **(ii), the −1.** The leaf combinations with sum x_l A_l = 0 form an eigenspace with eigenvalue (k^2 - k - 4)/2, whatever the
  cosines (`StarEigenspace`). For two leaves the explicit vector A_1 n_0 - A_0 n_1 has eigenvalue −1 (`StarMinusOne`).
- **(iii), the plane.** T acts on span{n_c, u}, u = n_c + w = D ω_c, by M(k, D) (`StarPlane`), and
  M(k, D) = (k - 1) M(2, D) + (k - 2)((k - 5)/2 + 4D) I (`StarShift`).
- **(iv), the closed form.** For two leaves with 0 < S < 1, θ = 2 - 4D + √(9 - 8D) is an eigenvalue, with an explicit nonzero
  eigenvector in the plane (`StarClosedForm`).
- **(vi), the factor 2.** For a two-leaf and a three-leaf star with S = 3/4, the same plane coefficients give an eigenvector with
  eigenvalue θ for the first and 2θ for the second (`SnubFactorTwo`).
- **(v), corrected.** Merging two orthogonal unit leaves gives a unit vector with squared cosine (a + b)^2/2. That equals a^2 + b^2
  exactly when a = b (`FoldCosine`).

## How the proof goes

Everything rests on one identity. Let X be the sum of the leaf reflections. Orthogonal reflections commute, so the half-turns
between leaves add up to half of X^2 minus its diagonal, which gives

    T = s_c X + X s_c + (X^2 - k I)/2.

Four small facts then finish the job:
- X n_l = (k - 2) n_l;
- X n_c = k n_c + 2w;
- s_c n_l = n_l + 2A_l n_c;
- s_c w = w + 2S n_c.

What remains is linear algebra:
- T on n_l, n_c and w;
- (ii) by linearity;
- (iii) from T n_c and T w;
- the closed form, using √(9 - 8D)^2 = 9 - 8D;
- the factor 2, by substituting S = 3/4.

## The erratum

The derivation registered for the leads (leads-predictions.md (v)) said that the squared cosines of two merged leaves add. That
holds only when the two cosines are equal. I found this while writing the Lean statements, before any proof.
- Foldings merge leaves exchanged by a diagram symmetry, so their cosines are equal, and no conclusion or check changes.
- `FoldCosine` proves the correct statement, including the converse.
- The leads report carries the erratum.

## What is machine-checked and what is not

- **Checked:** the 9 statements, for every k and any real cosines for which such vectors exist, in any real inner product space.
- **Not checked:**
  - that these vectors are the simple roots of a reflection group (the setting is assumed);
  - that T's eigenvalues are eigenvalues of the snub graph (the standard argument with equivariant fields);
  - that θ₂ is T's top eigenvalue (Proposition E, and C1 of the leads report).

## The note

The result is now Proposition 7.2 of the note (page 12), with:
- the closed form;
- the factor 2, explained by folding and the vanishing shift;
- the −1 and its drawings.

The evidence table, the list of scripts and the Lean paragraph are updated, and the note is now 15 pages.

## Reproduce

    lean/check.sh   # about 2 minutes once mathlib's cache is in place
