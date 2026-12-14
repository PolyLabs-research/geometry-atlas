# The ladder, stage 6: the order problem. Predictions

2026-12-14. Michael: "1,2 then 3"; this is option 3. Written before any stage-6 code was run.

## The question

Theorem A says rung 1 is always the coordinate representation V. What decides which representation vibrates next? Stage 1 showed
that polynomial degree does not settle it: there are blends and inversions. This stage measures candidate yardsticks against the
actual frequency order.

**Two exact facts frame it.**
- **The trace formula** (a theorem). Take a representation ρ that occurs m_ρ times on the corners. The mean of its m_ρ Laplacian
  frequencies is

      deg − (1/(m_ρ·|W|)) · Σ_w χ_ρ(w)·N(w),

  where N(w) is the number of corners that w moves to a neighbour. This is because the trace of A·P_w is N(w). So a representation
  occurring once vibrates at exactly this character inner product.
- **The edge Casimir.** For a representation ρ,

      c_E(ρ) = Σ over reflections t conjugate to some s_i, i ∈ R, of (1 − χ_ρ(t)/χ_ρ(1)).

  For the n-cube the Laplacian is exactly the sum of (1 − t) over the sign-change reflections, a central element, so its
  frequencies are the edge Casimirs. The full Casimir c(ρ) sums over all reflections. For the coordinate representation it is
  2N/d = h, the Coxeter number.

## What is measured

- **Shapes.** The 266 shapes of stage 2. The groups are built from their Coxeter matrices as in stage 2.
- **Representations.** For each group, the pool of distinct irreducible characters found as eigenspaces across all its shapes.
  The pool is complete if it has as many members as the group has conjugacy classes. Coverage will be reported.
- **For each shape and each pooled representation ρ that occurs on its corners:**
  - its lowest frequency λ_min, over eigenspaces whose character contains ρ;
  - its mean frequency by the trace formula, and by the eigenvalues;
  - m_ρ and dim ρ;
  - its lowest copy layer b_X, its full Casimir and its edge Casimir.
- Reflections are the class representatives with determinant −1 and trace d − 2. The edge classes are the classes of the simple
  reflections s_i, i ∈ R.

## Predictions

**O1 (V has the smallest Casimir).** In every group in scope, the coordinate representation has full Casimir exactly h. No
nontrivial pooled representation has a smaller one; ties are allowed. For B_n the 1-dimensional character that is −1 on sign
changes ties with V.

**O2 (control: the trace formula).** In every shape, each pooled representation's mean frequency by the trace formula equals the
mean of its eigenvalues, to 10⁻⁸.

**O3 (rung 2 by the edge Casimir).** In every shape, the representation with the second-lowest λ_min, after V, has the smallest
edge Casimir among the representations present other than the trivial one and V. Ties count as success.
- This is a bold guess. It is exact for the n-cubes and has no theory behind it elsewhere.
- Held if no exceptions.

## Read, not predicted
- **How well each yardstick orders all the representations of a shape**, by Kendall's τ between λ_min and each of:
  - the edge Casimir;
  - the full Casimir;
  - the lowest copy layer b_X;
  - the trace-formula mean.

  Which wins, and where.
- **Shapes where every representation occurs once.** There the trace formula gives the whole spectrum, and the order is the order
  of the inner products ⟨χ_ρ, N⟩.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
