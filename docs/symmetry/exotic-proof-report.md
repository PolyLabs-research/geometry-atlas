# Type B and Kato's exotic Springer theory: the proof attempt. Report

2026-12-14. Michael: "Agree go". Predictions: docs/symmetry/exotic-proof-predictions.md (commit 1c79a1a), before any code for this
step ran.

**Records**
- **Scripts:**
  - scripts/exotic_rows.jl: Chevie. The exotic Lusztig–Shoji rows (∅; ν) for n = 3 to 9, in Int128 arithmetic;
  - scripts/exotic_proof.py: checks C1 to C3.
- **Data:**
  - data/symmetry/exotic_rows.json and exotic_rows_run.log (the run log ends with the B10 error, below);
  - exotic_proof.json and exotic_proof_run.log.

## Result

| | Check | Result |
|---|---|---|
| C1 | T1's formula against the polytopes (no zero block, n ≤ 6) | **held**: 43 of 43 shapes, every character in every computed layer |
| C2 | the exotic rows (∅; ν) equal T1's formula, every ν, n = 3 to 10 | **incomplete**: all 93 rows agree exactly for n = 3 to 9, but n = 10 was not computed |
| C3 | T2's layer dimensions (zero block present, n ≤ 5) | **held**: 22 of 22 shapes |

**Why n = 10 is missing.**
- The Lusztig–Shoji decomposition for W(B₁₀) (481 characters) overflowed 128-bit integers. Chevie's exact-division check stopped
  it.
- Arbitrary-precision integers ran out of memory already at B9 (killed by the system), so B9 was done in Int128, which suffices.
- A modular computation would need a prime-field type that Chevie's linear algebra accepts; the one at hand does not.
- So the registered scope is not met. What is checked is n ≤ 9.

## What is proved

**Setting.**
- W = W(B_n) = {±1}ⁿ ⋊ S_n acts on ℂⁿ by signed permutations.
- For a finite set X ⊂ ℂⁿ, I(X) is its ideal and gr I(X) the span of the top-degree parts of its elements. R_X = ℂ[x]/gr I(X) is
  the orbit-harmonics ring, of dimension |X|.
- Write y_i = x_i², x^S = Π_{i∈S} x_i for S ⊆ [n], Y = {x² : x ∈ X}, and Y_S = {y ∈ Y : y_i ≠ 0 for every i ∈ S}.

**Lemma 1.** ℂ[x] = ⊕_S x^S ℂ[y] is a free ℂ[y]-module, and deg(x^S a(x²)) = |S| + 2·deg a.

**Lemma 2.** If X is closed under sign changes (as every W-orbit is), then I(X) = ⊕_S x^S·I(Y_S)(x²).
- Write f = Σ_S x^S a_S(x²). Fix y ∈ Y and let N = {i : y_i ≠ 0}. The points of X over y are the 2^{|N|} sign changes of one of
  them, and there x^S = 0 unless S ⊆ N.
- The functions ε ↦ ε^S, S ⊆ N, are distinct characters of {±1}^N, hence independent. So f vanishes over y if and only if
  a_S(y) = 0 for every S ⊆ N.
- That is, a_S vanishes on Y_S for every S. ∎

**Lemma 3.** gr I(X) = ⊕_S x^S·(gr I(Y_S))(x²), so R_X ≅ ⊕_S x^S·R_{Y_S}(x²) as graded vector spaces.
- If f ∈ I(X) has degree d, its top part is Σ x^S·top(a_S)(x²) over the S with |S| + 2·deg a_S = d. The pieces for different S
  cannot cancel (Lemma 1), and each top(a_S) lies in gr I(Y_S).
- Conversely, x^S·a(x²) ∈ I(X) for every a ∈ I(Y_S) (Lemma 2), and its top part is x^S·top(a)(x²). ∎

**Proposition T2 (any base corner).** As graded W-modules,

    R_X ≅ ⊕_k Ind_{W_k × W_{n−k}}^{W} ( q^k ε′_k ⊠ R_{Y_{[k]}}(q²) ),

where ε′_k is the sign of {±1}^k and Y_{[k]} = Y_{{1,…,k}}.
- Sign changes act on x^S by ±1 and trivially on functions of x².
- A permutation π carries x^S R_{Y_S} to x^{π(S)} R_{Y_{π(S)}}. The stabilizer of S keeps gr I(Y_S). ∎

**Theorem T1 (no zero block).** If the base corner has no zero coordinate (the short node ringed), then Y_S = Y for every S, and Y
is the S_n-orbit of the squared values, with blocks ν. So R_X ≅ (squarefree monomials) ⊗ R^A_ν(x²). By Garsia–Procesi
(Frob R^A_ν = H̃_ν(X; q)) and the plethysm below,

    Frob R_X = H̃_ν[X + qY; q²] = Σ_λ K̃_{λν}(q²) s_λ[X + qY].

The plethysm: inflating χ^λ from S_n to W gives χ^(λ;∅). Tensoring it with the degree-k squarefree module
Ind(1 ⊠ ε′_k) gives Ind(Res χ^λ ⊠ ε′) = Σ_{α,β} c^λ_{αβ} χ^(α;β), with |β| = k. In symmetric functions that is the part of
s_λ[X + Y] of degree k in Y. ∎

**Corollary (proved for n ≤ 9).**
- For every Wythoffian polytope of B_n with n ≤ 9 whose base corner has no zero coordinate, the corners' graded ring is the
  exotic Green function row (∅; ν): Σ q^{b_j} P_{(∅;ν),j} χ_j from Chevie's Lusztig–Shoji solver with the exotic data.
- The proof is T1 plus the exact identity C2. It holds whatever the number of corners, so far beyond the catalogue: for example
  the 9-cube, and B9 shapes with millions of corners.

## What is not proved

**1. The identity C2 for every n.** It holds for n ≤ 9, and two families of its coefficients are proved in the literature
(Achar–Henderson, Corollary 5.3(2), for the enhanced nilpotent cone):
- at (∅; λ): q^{|λ|} K̃_{λν}(q²);
- at (λ; ∅): K̃_{λν}(q²).

A proof in general would most likely be geometric. The exotic fibre over (0, x), with x self-adjoint nilpotent of type ν, would
need to be shown to be built from type A's Springer fibre with its degrees doubled, and n projective lines.

**2. Shapes with a zero block.** T2 reduces them to the point sets Y_{[k]}, and two parts of the answer are already right:
- **k = 0:** R_{Y_{[0]}} is type A's Garsia–Procesi ring for blocks ν ∪ (z). Its character K̃_{λ, ν∪(z)}(q²) is
  Achar–Henderson's coefficient at (λ; ∅) for the stratum ξ given by the block rule, because ξ's two partitions sum termwise to
  ν ∪ (z).
- **k = n:** R_{Y_{[n]}} is empty when z > 0, and so is the exotic row at every (∅; λ).

The middle terms need the orbit harmonics of Y_{[k]}, a union of products of type-A orbits, and are open. The type-B statement for
these shapes still rests on the earlier data: full characters for n ≤ 6, Hilbert series for n ≤ 8.

**3. The geometry.** That Chevie's exotic solution is the cohomology of Kato's exotic Springer fibres is taken from the literature,
from memory:
- Kato 2006;
- Shoji's Kostka functions;
- Achar–Henderson Theorem 5.2 for the enhanced cone, and their Conjecture 6.4 relating it to Kato's.

Everything proved above is about the algebraic solution.

## Reproduce

    JULIA_DEPOT_PATH=~/.local/opt/julia/depot julia scripts/exotic_rows.jl data/symmetry/exotic_rows.json 9     # about 45 s
    OMP_NUM_THREADS=2 uv run python scripts/exotic_proof.py                                                   # about 1 minute

## Update: part 2 (docs/symmetry/exotic-proof-2-report.md)

- **C2 is complete.** n = 10 was computed modulo p = 2³¹ − 1, and all 42 rows agree with T1's formula. The modular route reproduces
  every entry of the exact result for n ≤ 9.
- **The identity holds for every n.** It is Lemma 3.4 of Liu–Shoji (arXiv:1501.05996), resting on Achar–Henderson's Proposition 5.8
  and Theorem 5.2 (with their corrigendum) and on Macdonald.
- **Point 3 above no longer rests on memory.** Chevie's solution is Shoji's by Achar–Henderson's Theorem 5.4. The link to Kato's
  exotic fibres was proved by Shoji–Sorlin and by Kato (per the abstract of arXiv:1212.5861).
- **Zero blocks.** All 56 ring sets with n ≤ 6 match the block rule's exotic row exactly.
