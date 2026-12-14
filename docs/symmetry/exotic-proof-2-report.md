# Type B exotic Springer, proof attempt, part 2: report

2026-12-14. Michael: "Great work, continue". Predictions: docs/symmetry/exotic-proof-2-predictions.md (commit cbaa930). Amendments A1
and A2 (commit 5bdac01) were made before any D1 or D3 run.

**Records**
- **Scripts:**
  - scripts/exotic_rows_modp.jl: D1, the exotic Lusztig–Shoji decomposition mod p;
  - scripts/exotic_proof_2.py: checks d1, d2, d3 and the reading d3read.
- **Data (data/symmetry):**
  - exotic_rows_modp.json and exotic_rows_modp_run.log;
  - exotic_proof_2.json (sections D1, D2, D3, D3_read) and one run log per check.
- **Sources read:**
  - Achar–Henderson, arXiv:0712.1079 (the PDF, pages 7–9 and 22–31, read directly);
  - their corrigendum, arXiv:1008.1117;
  - Liu–Shoji, arXiv:1501.05996;
  - abstracts and introductions listed under "Literature" below.

## Result

| | Check | Result |
|---|---|---|
| D1 | the exotic rows (∅; ν) for n = 10 equal T1's formula | **held**: 42 of 42 rows, every character, every degree. With part 1, check C2 is now complete for n = 3 to 10 |
| D1, validation | the computation mod p against Chevie's exact result | **held**: every entry of P for B3 to B9 (142,346 entries) |
| D2 | the identity for every n, from the literature | **found**: it is Lemma 3.4 of Liu–Shoji (2015). Its proof rests on Achar–Henderson's Proposition 5.8 and Macdonald. In substance it is the route registered in D2. Numerical checks of every normalisation held: 930 Hall-polynomial values against subspace counts, and 36,019 row entries for n = 3 to 10 |
| D3 | shapes with a zero block, n ≤ 6: the corners' graded character equals the exotic row of the block rule's orbit | **held**: 56 of 56 ring sets, every character, every degree. 12 of them are not in the catalogue; the largest has 23,040 corners |
| D3, control | the z > 0 catalogue shapes, characters computed directly from the corners | **held**: 44 of 44 (29 saturated, the rest on every computed layer) |

## D1: n = 10

**Method (amendment A1).**
- Chevie's exact integer matrix M for W(B₁₀) (481 characters) was evaluated at 171 values of q in 𝔽_p, p = 2³¹ − 1.
- At each value the same block decomposition was computed (no value was skipped).
- Each entry was interpolated with exponents in [−20, 120] and checked at the 30 values not used for interpolation.

**Result.**
- All 231,361 entries agree at all 30 check values.
- Every entry lifts to a polynomial with nonnegative integer coefficients and no negative exponent. The largest coefficient is 750, so the lift is unique (p/2 ≈ 10⁹).
- About 4 minutes on two cores.

**Validation.** The same code reproduces every entry of Chevie's exact Int128 result for B3 to B9, 90,000 of 90,000 at B9.

**Consequence.** By T1, the type-B statement is proved for every Wythoffian polytope of B_n with n ≤ 10 whose base corner has no zero coordinate, by computation. D2 removes the bound on n.

## D2: the identity for every n

**The statement.** Liu–Shoji, "Double Kostka polynomials and Hall bimodule" (arXiv:1501.05996), Lemma 3.4, eq. (3.4.2). For a double
partition 𝝁 = (−, μ″) with empty first part:

    K_{𝝀,𝝁}(t) = t^{|λ′|} Σ_η c^η_{λ′λ″} K_{η,μ″}(t²).

- **Their convention.** K̃_{𝝀,𝝁}(t) = t^{a(𝝁)} K_{𝝀,𝝁}(t⁻¹), with a(𝝁) = 2n(μ′) + 2n(μ″) + |μ″|. This is Achar–Henderson's b, and the b-value of Chevie's fake degrees.
- **Converted.** With a(∅; τ) = 2n(τ) + n, the statement reads

      K̃_{(α;β),(∅;τ)}(t) = t^{|β|} Σ_η c^η_{αβ} K̃_{ητ}(t²),

  which is T1's coefficient of χ^{(α;β)} in H̃_τ[X + qY; q²]. So the identity C2 holds for every n.

**How it is proved, step by step.**

1. *Achar–Henderson, Proposition 5.8 (read in the PDF, p. 26–27).*
   - (1) The polynomial g^{τ;φ}_{ρ;σ}(t) counts, for (v, x) in the orbit (τ; φ), the subspaces W with v ∈ W, x|_W of Jordan type ρ and
     x|_{V/W} of type σ.
   - (2) IC^{τ;φ}_{ρ;σ}(t) = Σ_{θ≤ρ, ψ≤σ} t^{−n(ρ+σ)} g^{τ;φ}_{θ;ψ}(t) K̃_{ρθ}(t) K̃_{σψ}(t).
   - At v = 0, g^{∅;π}_{ρ;σ} is the ordinary Hall polynomial g^π_{ρσ} ("as in [M, II.4]").
2. *Their Theorem 5.2.* K̃_{(μ;ν),(ρ;σ)}(t) = t^{b(μ;ν)} IC^{ρ;σ}_{μ;ν}(t²), with b(μ;ν) − 2n(μ + ν) = |ν|. So

       K̃_{(α;β),(∅;τ)}(t) = t^{|β|} Σ_{κ,π} g^τ_{κπ}(t²) K̃_{ακ}(t²) K̃_{βπ}(t²).

3. *Macdonald III (3.6).* The structure constants of Hall–Littlewood products are P_κ P_π = Σ f^τ_{κπ}(t) P_τ, with
   g^τ_{κπ}(t) = t^{n(τ)−n(κ)−n(π)} f^τ_{κπ}(t⁻¹).
   - Q′_τ is dual to P_τ, so Q′_τ[X + Z] = Σ f^τ_{κπ} Q′_κ[X] Q′_π[Z].
   - With H̃_τ(t) = t^{n(τ)} Q′_τ(t⁻¹) this becomes the coproduct

         H̃_τ[X + Z; s] = Σ_{κ,π} g^τ_{κπ}(s) H̃_κ[X; s] H̃_π[Z; s].

   - Taking the coefficient of s_α(X) s_β(Z) turns step 2's sum into Σ_η c^η_{αβ} K̃_{ητ}(t²). This is Liu–Shoji's (3.4.3) and (3.4.4).

**The registered route, checked against the paper.** D2 proposed deriving step 1 at v = 0 from Achar–Henderson's Proposition 4.6.
That works, with no degree shift:
- Proposition 4.6 writes IC(Ō_{μ;ν})[dim O_{μ;ν}] as the push-forward of A_{μ;ν} along (v, x, W) ↦ (v, x). Here W is x-stable, v ∈ W,
  and A_{μ;ν} is IC(Ō_μ) on W times IC(Ō_ν) on V/W, shifted by its support's dimension, dim O_μ + dim O_ν + 2m(n − m) + m.
- Over (0, x) the fibre is the variety of x-stable m-dimensional subspaces.
- With dim O_{μ;ν} = n² − b(μ;ν) (their (3.3)) and dim O_λ = n² − n − 2n(λ), the two shifts cancel exactly. So the stalk is the
  cohomology of the fibre with coefficients IC_μ ⊠ IC_ν, unshifted.
- Counting points by Jordan types gives IC^{∅;τ}_{μ;ν}(q) = Σ g^τ_{κπ}(q) IC^κ_μ(q) IC^π_ν(q). With their Theorem 5.1 this is
  Proposition 5.8(2) at v = 0. Their proof of 5.8 is the point-count version of this argument ("we mimic the proof of [4.6]").

**Chevie's computation is Shoji's.** Achar–Henderson's Theorem 5.4 (Shoji's) defines K̃ as the unique P with PΛPᵗ = Ω, where:
- p is zero unless (ρ;σ) ≤ (μ;ν), with diagonal t^{b(μ;ν)};
- Λ is diagonal;
- ω_{(μ;ν),(μ′;ν′)} = t^{n²} R(χ^{μ;ν} ⊗ χ^{μ′;ν′} ⊗ ε), with R the fake degree.

Chevie's matrix in scripts/exotic_rows.jl is M = q^{−n²} D⁻¹ΩD⁻¹, with D = diag(q^b). Two facts make its block decomposition equal
D⁻¹P:
- Orbits with the same b have the same dimension n² − b, so they are incomparable.
- Closure order raises b.

Hence the rows are exactly K̃_{(α;β),(∅;ν)}(q).
- Part 1's report took this identification from memory.
- It now rests on the cited statements.
- The 36,019 matching entries confirm it numerically.

**Numerical checks of the normalisations (no prediction registered).**
- (a) Hall polynomials from Hall–Littlewood products equal direct counts of x-stable subspaces with given types of x|_W and x|_{V/W}.
  The counts were done by enumerating every subspace over 𝔽₂ and 𝔽₃ (n ≤ 5) and 𝔽₅ (n ≤ 4). All 930 values agree, and so does the
  symmetry g^τ_{κπ} = g^τ_{πκ}.
- (b) Step 2's formula, with these Hall polynomials, equals the exotic rows for every τ ⊢ n, n = 3 to 10: 36,019 entries.

**The corrigendum.** The error (arXiv:1008.1117) is in the proof of Theorem 4.7, the affine paving.
- Per the corrigendum, pavings were used only for Corollary 4.8(1) and equation (5.7). Both are re-proved there (fibre point counts,
  by a purity argument).
- The proofs of Theorem 5.2 and Proposition 5.8 use (5.7) and Corollary 4.8(3), and 5.8 also a lemma of Henderson's earlier paper
  ([H1, Lemma 5.5]). So they stand with the corrigendum.
- I checked which steps each proof uses. I did not re-check the proofs themselves.

**Theorem (every n, resting on the cited results).** For every Wythoffian polytope of B_n whose base corner has no zero coordinate, the
corners' graded ring has character

    Σ_{(α;β)} K̃_{(α;β),(∅;ν)}(q) χ^{(α;β)} = H̃_ν[X + qY; q²],

the row (∅; ν) of Shoji's Kostka functions for double partitions.
- **Proof:** T1 (part 1, proved here) with Liu–Shoji's Lemma 3.4, which rests on Achar–Henderson's Theorem 5.2 and Proposition 5.8 and
  on Macdonald.
- **Checked:** against those statements numerically for n ≤ 10.

## D3: shapes with a zero block

**Method.** For all 56 ring sets of B3 to B6 with the short node unringed:
- the point sets Y_[k] of squared corners whose first k coordinates are nonzero;
- the orbit harmonics of each Y_[k] computed exactly, modulo two primes (2²⁶ − 5 and 2²⁶ − 27), which agreed everywhere;
- decomposition under S_k × S_{n−k}, then induction by Proposition T2.

The exact arithmetic matters at n = 6: the top layers reach degree 15, where floating-point rank decisions would be fragile.

**Result.** Every character in every degree equals the exotic row of ξ = ((z) ∪ {min(ν_i, z)}; {ν_i − z > 0}). This holds for all 56
ring sets (38 distinct orbits ξ), including the 12 not in the catalogue.

**Control.** The 44 z > 0 catalogue shapes with n ≤ 6 were recomputed directly from their corners (floating point, as in X4′). All 44
agree with T2's characters on every computed layer.

**Status.** For these 56 shapes the type-B statement is computed exactly. For all n, the zero-block case is still open (see the next
section for what it reduces to).

## Read, not predicted: one formula for every shape

Combining step 2 above with Achar–Henderson's Proposition 5.8 at a general orbit ξ, D3's result says:

    Frob R_X = Σ_{θ,ψ} g^ξ_{θ;ψ}(q²) H̃_θ[X; q²] H̃_ψ[qY; q²],

where g^ξ_{θ;ψ}(t) counts the x-stable subspaces W ∋ v with x|_W of type θ and x|_{V/W} of type ψ, for (v, x) in the orbit ξ.
- For z = 0 these are ordinary Hall polynomials, and the formula is H̃_ν[X + qY; q²] by the coproduct.
- Piece by piece: the ring of the squared point set Y_[k] has Frobenius characteristic Σ_{θ⊢n−k, ψ⊢k} g^ξ_{θ;ψ}(q) H̃_θ ⊗ H̃_ψ.

**Checked (scripts/exotic_proof_2.py d3read).**
- The polynomials G_{θψ} solved from the data are integral for all 56 ring sets.
- They equal Achar–Henderson's counts, made by enumerating subspaces:
  - over 𝔽₂, 𝔽₃ and 𝔽₅ for n ≤ 4;
  - over 𝔽₂ and 𝔽₃ for n = 5;
  - over 𝔽₂ for n = 6.
- G(1) equals the number of S_{n−k} × S_k orbits of each type in Y_[k]. This follows automatically from the permutation character, so it
  only checks consistency.

**Positivity.**
- **47 of 56: every G has nonnegative coefficients.** Then each piece has the character of a direct sum of the orbits' own rings
  (products of Garsia–Procesi rings), each shifted in degree. This is the pattern of Griffin's theorem on two orbits
  (arXiv:2204.04566: Frob = H̃_λ + q H̃_μ when the coordinate sums differ), here seen in data, not proved.
- **9 of 56 (in B5 and B6): some G has a negative coefficient.**
  - Example: B5:01001, ξ = 111.2, k = 2. Here G_{21|2} = q − 1, for a type with no orbit at all. The counting variety has q − 1 points,
    so Euler characteristic 0.
  - In those shapes no such direct-sum description exists, even though the ring is a genuine module.

**What remains open for zero blocks.** Proving the zero-block case for every n is now a statement in type A alone: the orbit harmonics of
the union of products of orbits Y_[k] has the Frobenius characteristic above. Griffin's two-orbit theorem is its smallest case.

## Literature found

**Read in the sources (verbatim statements):**
- Achar–Henderson: Proposition 4.6, Theorems 5.2 and 5.4, Corollary 5.3, Proposition 5.8, (3.3), Conjectures 6.4 and 6.5.
- The corrigendum's scope.
- Liu–Shoji: Lemma 3.4 with its proof, and Propositions 1.9, 1.11 and 2.5.

**From abstracts or introductions only, not checked further:**
- **Shoji–Sorlin, arXiv:1212.5861.** Proves Achar–Henderson's conjecture that the intersection cohomology of Kato's exotic orbit
  closures gives Shoji's Kostka polynomials. The abstract adds that Kato proved it by another method. This is the bridge from the
  algebra here to Kato's exotic Springer fibres, which part 1 had taken from memory.
- **Kato, arXiv:2404.06268 (2024).** Settles Shoji's conjecture [Sh3, §3.13] for G(ℓ, 1, m). This is Achar–Henderson's Conjecture 6.5:
  graded modules R^{ρ;σ}, built from Specht modules in polynomial degree b(ρ;σ), whose graded characters are the K̃.
  - It says the case ℓ = 2 (type B) was proved earlier, in its reference [24], which I did not identify.
  - Its Corollary D describes the modules as the smallest quotients of the polynomial ring containing the socle.
- **D. Kim, arXiv:1909.01901.** Restriction formulas for total exotic Springer representations; the main exotic theorem was not read.

**What this means for the corners.**
- The corners' rings have exactly the graded characters these modules have: proved for z = 0, computed for every shape with n ≤ 6.
- Whether the corners' ring is the same quotient of the polynomial ring as Shoji's (or Kato's) module was not checked. If it is, the
  polytopes give an explicit, elementary construction of the type-B analogue of the Garsia–Procesi modules.

## Fact and assumption

**Computed here:**
- D1;
- D3 and its control;
- the numerical checks in D2;
- the reading.

**Proved here:**
- T1 and T2 (part 1);
- the degree bookkeeping that turns Proposition 4.6 into Proposition 5.8 at v = 0.

**Cited, statements read but proofs not re-checked:**
- Achar–Henderson's Theorems 5.2 and 5.4 and Proposition 5.8, with the corrigendum;
- Liu–Shoji's Lemma 3.4;
- Macdonald's (3.6).

**From abstracts:**
- the exotic-cone results of Shoji–Sorlin and Kato;
- the status of Shoji's conjecture.

## Reproduce

    JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_rows_modp.jl data/symmetry/exotic_rows_modp.json 10 9   # ~6 min
    OMP_NUM_THREADS=2 uv run python scripts/exotic_proof_2.py d1        # seconds
    OMP_NUM_THREADS=2 uv run python scripts/exotic_proof_2.py d2        # seconds
    OMP_NUM_THREADS=2 uv run python scripts/exotic_proof_2.py d3        # about 1 minute
    OMP_NUM_THREADS=2 uv run python scripts/exotic_proof_2.py d3read    # seconds
