# Type B and Kato's exotic Springer theory: a proof attempt. Predictions

2026-12-14. Michael: "Agree go", to my suggestion of a proof attempt for the type-B statement (docs/symmetry/exotic-report.md).
Written before any code for this step was run.

## The route

A geometric Carrell-type argument would need the exotic Grothendieck–Springer family and the surjectivity of H*(exotic flags) →
H*(exotic fibre). Neither can be checked here. This step therefore takes an algebraic route, which settles one family completely
and reduces the rest.

**Setting.** W = W(B_n) acts on ℂⁿ by signed permutations. The base corner x₀ has nonzero coordinate values with block sizes ν
(a partition, the order of the blocks forgotten) and a zero block of size z. X = W·x₀, and R_X is its orbit-harmonics ring: ℂ[x]
modulo the top-degree parts of the ideal of X. The Frobenius map sends χ^{(α;β)} to s_α(X)s_β(Y), where Y is the alphabet carrying
the sign of the reflections in the coordinate hyperplanes (Chevie's "α.β", stage 4's convention).

**Theorem T1 (to be proved in the report; z = 0).** If x₀ has no zero coordinate, then R_X ≅ ⊕_{S⊆[n]} x^S · R^A_ν(x₁², …, x_n²)
as graded W-modules. Here R^A_ν is the type-A Garsia–Procesi ring of the S_n-orbit of the squared values, and x^S is a squarefree
monomial. Consequently

    Frob(R_X)(q) = H̃_ν[X + qY; q²] = Σ_λ K̃_{λν}(q²) s_λ[X + qY],

where H̃_ν is the modified Hall–Littlewood function (cocharge Kostka–Foulkes polynomials K̃_{λν}).
- Proof sketch:
  - ℂ[x] is a free ℂ[y]-module (y_i = x_i²) with basis the squarefree monomials, and the ideal of X is I(Y)·ℂ[x], because every
    point of Y has 2ⁿ preimages.
  - Top-degree parts respect the decomposition by S.
  - Garsia–Procesi gives R^A_ν.
  - Inflation from S_n to W tensored with the squarefree module of degree k is the plethysm s_λ ↦ s_λ[X + qY], degree k in Y.

**Proposition T2 (general z).** R_X ≅ ⊕_k Ind_{W_k×W_{n−k}}^{W} (q^k ε_k ⊠ R_{Y_{[k]}}(q²)). Here Y_{[k]} is the set of squared
points whose first k coordinates are nonzero, and ε_k is the sign of the k coordinate reflections. Same proof: the ideal of X is
⊕_S x^S·I(Y_S)(x²).

**The identity C2.** The z = 0 shapes have orbit ξ = (∅; ν) by X5. So, given T1, the type-B statement for these shapes is the
identity

    Σ_{(α;β)} q^{b(α;β)} P_{(∅;ν),(α;β)}(q) s_α(X)s_β(Y) = H̃_ν[X + qY; q²],

between the exotic Lusztig–Shoji row and a type-A object. Its two extreme families of coefficients agree with Achar–Henderson's
Corollary 5.3(2):
- coefficient q^{|λ|} K̃_{λν}(q²) at (∅; λ);
- coefficient K̃_{λν}(q²) at (λ; ∅).

## Checks

**C1 (T1 against the polytopes).** For every z = 0 type-B catalogue shape with n ≤ 6:
- the decomposition of each layer, computed from the corners as in exotic_characters.py, equals T1's formula;
- this compares the polytopes with T1 alone, without the exotic computation;
- exactly, every character in every computed layer.

**C2 (the identity, exactly, beyond the catalogue).** For every partition ν of n, n = 3 to 10:
- the exotic Lusztig–Shoji row (∅; ν), computed as in scripts/exotic_springer.jl, equals T1's formula, for every character and
  every degree;
- K̃ by the charge rule (scripts/ladder3_data.py), Littlewood–Richardson coefficients by the LR rule.

If C2 holds, then by T1 the type-B statement is proved for every z = 0 Wythoffian polytope of B_n with n ≤ 10. That is a proof,
not a numerical check, and it holds whatever the number of corners.

**C3 (T2's dimensions).** For every type-B catalogue shape with z > 0 and n ≤ 5, the dimensions per layer predicted by T2 match
stage 1's measured layer dimensions:

    dim(R_X)_d = Σ_k C(n, k)·dim(R_{Y_{[k]}})_{(d−k)/2},

with the right side computed from the layers of the point sets Y_{[k]}.

## Read, not predicted

- Whether the z > 0 shapes admit a closed formula of the same kind (for example a deformation from the shape whose zero block is
  given a small nonzero value).
- Literature on a general proof of the identity C2 (Shoji, Achar–Henderson, Kato).

## Amendments
Allowed only before the first full run, and recorded here with their reason.
