# The ladder, stage 2: why ladders break. Predictions

2026-12-14. Michael: "continue", after stage 1 (docs/symmetry/ladder-report.md). Written before any stage-2 code was run.

Stage 1 found two things:
- The slowest vibration's polynomial degree is always an exponent of the group (L2, 372 of 372).
- Further up, ladders break at blends (impure rungs) and at inversions.

Stage 2 asks whether the same mechanism governs every rung. Here is the mechanism:
- By Chevalley's theorem the polynomials are the invariants times the coinvariant algebra.
- For an irreducible representation ρ of W, the ρ-covariants form a free module over the invariants. Its generators come in
  degrees e₁(ρ) ≤ … ≤ e_{dim ρ}(ρ), the fake degrees of ρ. For the coordinate representation these are the exponents.
- On the orbit X = W/W_J the invariants are constants, and ρ occurs m_ρ = dim (ρ*)^{W_J} times.
- Evaluating the generators at the base corner fills those m_ρ copies degree by degree.
- In general position the copies of ρ therefore sit in the layers numbered by its first m_ρ fake degrees.
- A vibration carrying ρ is a combination of these copies, so generically it spreads over all of them: pure exactly when
  m_ρ = 1.

A caution I know of, which may make N2 fail:
- In Springer theory the graded multiplicities of the orbit harmonics are Green-function values (in type A, Kostka–Foulkes
  polynomials). I have not checked that they always equal truncated fake degrees.
- If N2 fails, I expect the failures at representations far from the trivial one.

## What is measured

- **Shapes.** The 266 stage-1 shapes whose largest group has at most 51,840 elements: A3–A7, B3–B6, D5, D6, E6, F4, H3, H4.
  The 107 shapes of A8, B7, B8, D7, D8, E7 and E8 are left out, because their groups are too large to enumerate here.
- **Groups.** Each group is built from its Coxeter matrix:
  - unit simple normals from the Cholesky factor of the Gram matrix, and the group by closure;
  - conjugacy classes with their sizes;
  - the shape as the orbit of x₀ = Σ_{i∈R} ω_i, in the same frame.
- **Machinery** is the same as stage 1 (imported from scripts/ladder_data.py): edges, Laplacian with unit weights, frequencies,
  layers and the energy profile of each eigenspace.
- **Characters**, at one element of each class:
  - of every eigenspace E;
  - of every layer H_k;
  - of the permutation representation on the corners.
  Inner products are exact sums over classes, rounded to integers (each must be within 10⁻⁶ of one).
  - E is irreducible if ⟨χ_E, χ_E⟩ = 1.
  - Its representation's number of copies on the corners is m = ⟨χ_E, χ_perm⟩.
  - Its copies in layer k number ⟨χ_{H_k}, χ_E⟩.
- **Fake degrees** of an irreducible E come from Molien's formula, Π_i(1 − t^{d_i})·(1/|W|)·Σ_w χ_E(w)/det(1 − t w). It is
  evaluated on a circle of radius 0.95 and read off by FFT. The coefficients must be non-negative integers, within 10⁻⁴ of one,
  summing to dim E.
- **Symmetric ring sets.** A shape "has ring symmetry" if a diagram automorphism preserves its ringed set (aut_r > 1 in
  data/symmetry/ladder_predicted.json). There are 33 such shapes in scope: 24 of type A, 6 of E6, 3 of F4. N2 and N3 are about the
  233 shapes without one, where no parity rule applies.

## Predictions

**N1 (control).** The rebuilt shapes reproduce stage 1:
- the same frequencies (to 10⁻⁸) and multiplicities, and the same layer dimensions;
- the eigenspace characters sum to the permutation character;
- every ⟨χ_E, χ_E⟩ is a positive integer;
- the fake degrees of the coordinate representation are the exponents, and those of the trivial one are {0}.

Held if all of this holds in all 266.

**N2 (the fake-degree law: where every representation sits).** In the 233 shapes without ring symmetry, take each irreducible
representation ρ found as an eigenspace. Its copies sit in exactly the layers numbered by its first m_ρ fake degrees, counted with
multiplicity.
- In shapes whose layers stop at the cap, compare only the fake degrees up to the cap.
- This is L2 extended from the coordinate representation to every representation.
- Held if true for every such representation. Failures are listed with their group, representation dimension and shape.

**N3 (the blend law: why rungs blend).** In the same 233 shapes, every irreducible eigenspace has energy in exactly the layers
holding its representation's copies. So it is pure exactly when its representation occurs once on the corners. This is L2(b)
extended to every rung.
- Held if true for every irreducible eigenspace whose energy lies within the computed layers.

## Read, not predicted
- **Reducible eigenspaces:** how many, in which shapes, and whether they come from ring symmetry or from equal frequencies of
  different representations (as in stage 1's type-A rung 2).
- **The shapes with ring symmetry:** whether the parity rule of L2 extends to every representation.
- **Stage 1's inversions and blends, explained by representation.** For example, is the dodecahedron's late degree-3 rung a
  representation whose first fake degree is 3?
- **The representation ladder:** whether frequencies rise with each representation's lowest layer.
- **Representations that occur only inside reducible eigenspaces** (not tested by N2).

## Also in this stage (proved, not predicted)

The 600-cell's, 24-cell's and 16-cell's whole ladders, from the McKay graph:
- their corners are the binary icosahedral group, the binary tetrahedral group and Q8;
- their graphs are Cayley graphs with conjugation-invariant generators;
- so each eigenspace is a Peter–Weyl block ρ ⊗ ρ* with eigenvalue |S|·χ_ρ(s)/dim ρ;
- the degree of the block is the McKay distance of ρ from the trivial representation.

These spectra are already seen, so this part is a proof with an exact check, not a prediction.

## Amendments
Allowed only before the first full run, and recorded here with their reason.
