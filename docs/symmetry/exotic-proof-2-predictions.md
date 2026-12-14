# Type B exotic Springer, proof attempt, part 2: predictions

2026-12-14. Michael: "Great work, continue". Written before any code for this step was run.

## Where part 1 left it (docs/symmetry/exotic-proof-report.md)

**Proved.**
- With no zero coordinate, the corners' graded ring is H̃_ν[X + qY; q²] (Theorem T1).
- It equals the exotic Lusztig–Shoji row (∅; ν) exactly for every ν with n ≤ 9.

**Open.**
- n = 10, where the computation overflowed: the registered check C2 is incomplete.
- The identity for every n.
- Shapes with a zero coordinate.

## This step

**D1 (finish C2 at n = 10).**
- The Lusztig–Shoji decomposition for W(B₁₀) is run over a prime field 𝔽_p (p = 2³¹ − 1) with a field type written for this step.
- The result is lifted to integers. The rows are polynomials with small nonnegative coefficients, so the lift is unique when every
  coefficient is below p/2.
- **The modular route is first validated:** B9 computed mod p must equal the exact Int128 result.
- **Prediction:** all 42 rows (∅; ν), ν ⊢ 10, equal T1's formula H̃_ν[X + qY; q²] exactly.

**D2 (the identity for every n, from the literature).** The proof to be written, its steps checked against the papers:
- Achar–Henderson's Proposition 4.6 writes each intersection cohomology complex of the enhanced nilpotent cone as a push-forward
  from pairs (x-stable subspace W, type-A data on W and V/W).
- At a point (0, x) with x of type τ, the fibre is the variety of x-stable subspaces. Its pieces with given types (κ of x|_W, π of
  x|_{V/W}) are counted by Hall polynomials g^τ_{κπ}.
- With Lusztig's type-A theorem (their Theorem 5.1) the stalk is a sum of products K̃_{μκ}K̃_{νπ} weighted by g^τ_{κπ}.
- The classical coproduct of modified Hall–Littlewood functions, H̃_τ[X + Z; s] = Σ g^τ_{κπ}(s) H̃_κ[X; s] H̃_π[Z; s], then turns
  their Theorem 5.2 into the identity, at s = t² and Z = tY.

The papers will be read for the exact statements and normalisations, and the corrigendum's effect checked. Where a step cannot be
confirmed it will be reported as unconfirmed. There is no numerical prediction here, but every normalisation must agree with D1
and part 1's C2 (n ≤ 10).

**D3 (zero blocks, data first).**
- For every ring set of B_n with a zero block and n ≤ 6 (56 ring sets, among them B6 shapes beyond the catalogue's 5,000
  corners), the corners' graded character is computed from Proposition T2. (n = 7 would need monomial bases of about 300,000
  columns, too large here.)
  - the orbit harmonics of the point sets Y_{[k]};
  - their decomposition under S_k × S_{n−k};
  - induction.
- That character is compared with the exotic row of the block rule's orbit ξ(ν, z).
- **Prediction:** they are equal in every case, for every character in every degree.
- **Control:** for the catalogue shapes with n ≤ 6 this reproduces exotic-proof C1's polytope characters through a different
  computation.

## Read, not predicted

- A closed formula for the zero-block characters, guessed from D3 (for example a Hall-type coproduct with the zero block treated
  separately), and whether it matches the exotic rows to n = 9.

## Amendments
Allowed only before the first full run, and recorded here with their reason.

**A1 (2026-12-14, before any D1 or D3 run). How D1 computes over 𝔽_p.**
- *Reason.* Chevie's routine divides polynomials by forming rational fractions and reducing them with integer-coefficient gcds
  (content and subresultant steps). Those have no prime-field version, so a field type cannot simply be passed through it.
- *Change.* The same decomposition is computed mod p = 2³¹ − 1 by evaluation and interpolation, in a new script
  (scripts/exotic_rows_modp.jl). The pieces:
  - Chevie's exact integer matrix M is evaluated at many values of q in 𝔽_p.
  - At each value, the same block decomposition is computed: block-unitriangular P, block-diagonal L, the same blocks in the same
    order. Any value where a block is singular is skipped.
  - Each entry q^{b_j}P[i, j] is interpolated as a Laurent polynomial with exponents in [−20, n² + 20], then checked at 30 further
    values.
  - Each coefficient is lifted to the integer of least absolute value.
- *Validation, wider than registered.*
  - Every entry of P for B3 to B9 is compared with Chevie's exact result, not only B9's rows.
  - An entry counts as computed only if it agrees at all 30 check values and lifts to integers.

**A2 (same time). D3's control.** Exotic-proof C1 covered only shapes without a zero block. The control for D3 is therefore the
z > 0 catalogue shapes' characters computed directly from their corners in X4′ (data/symmetry/exotic_characters.json).
