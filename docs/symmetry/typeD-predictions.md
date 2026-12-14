# Type D: orbit harmonics of W(D_n)-orbits, stage 1. Predictions

2026-12-14. Michael: "All three in the order of your choice"; this is the third (type D). Written before any code for this step was
run. Stage 4 found that ordinary Springer fibres of SO(2n) fail for type D shapes, and no exotic theory is known to us for type D.

## Setting

**The group and its orbits.**
- W(D_n) is the group of signed permutations with an even number of sign changes. In the catalogue's ring strings for D_n, character
  i is Bourbaki node i + 1, and nodes n − 1 and n form the fork.
- The base corner x₀ = Σ ringed ω_i has a zero coordinate exactly when both fork nodes are ringed or neither is.
- Otherwise exactly one fork node is ringed (by the diagram symmetry, node n − 1), and every coordinate of x₀ is nonzero.

**What will be proved in the report.**
- **TD0 (zero coordinate).** W(D_n)·x₀ = W(B_n)·x₀ as sets, so R_X is the type-B ring restricted to W(D_n). Its graded character is
  the restriction of Shoji's row ξ(ν, z) (part 3, Theorem A). These polytopes are type-B polytopes; the catalogue already lists
  them that way.
- **TD1 (no zero coordinate; X_D is half of X_B).**
  - On X_D the product x₁⋯x_n is a nonzero constant c, so x^{S^c} = c·x^S/y_S there.
  - I(X_D) splits over the complementary pairs {S, S^c}.
  - Each pair contributes gr_F ℂ[Y], with the filtration F_d = y_S·V_{(d−|S|)/2} + V_{(d−n+|S|)/2}. Here V_e is the span of the
    polynomials of degree ≤ e restricted to Y, the squared points.
  - The even sign changes act on both x^S and x^{S^c} by the same character.

## Checks

| | Check | Prediction |
|---|---|---|
| PD1 | TD1's Hilbert series against the catalogue's measured layer dimensions, for all 31 catalogue type-D shapes (n = 5 to 8; prefix where a shape was not saturated) | equal |
| PD2 | R_{X_D} = R_{X_B}/(x₁⋯x_n), for every D_n ring set with one fork node ringed and 4 ≤ n ≤ 6 (28 ring sets) | holds for all 28 |

**What PD2 means.**
- **The inclusion is automatic.** x₁⋯x_n − c ∈ I(X_D) and I(X_B) ⊆ I(X_D) give gr I(X_B) + (x₁⋯x_n) ⊆ gr I(X_D), so
  R_{X_B}/(x₁⋯x_n) maps onto R_{X_D}. PD2 is the statement that the dimensions agree in every degree.
- **The test.** By T1, R_{X_B}/(x₁⋯x_n) = ⊕_S x^S (R_Y / y_{S^c} R_Y). So PD2 compares, pair by pair and degree by degree, the
  dimensions of gr_F ℂ[Y] with those of x^S(R_Y / y_{S^c}R_Y) ⊕ x^{S^c}(R_Y / y_S R_Y).
- **The basis.** The prediction rests on n = 2, done by hand.
- **The consequence.** If PD2 holds, gr I(X_D) is W(B_n)-stable, although X_D is not.

**How it is computed.** Exactly, mod two primes, on the squared point sets Y: at most 720 points for n ≤ 6.

## Read, not predicted

- The graded characters of R_{X_D} for the 28 ring sets, written as W(B_n)-characters of R_{X_B}/(x₁⋯x_n) if PD2 holds.
- Whether a closed formula appears, for example in terms of H̃_ν[X + qY; q²].

## Amendments
Allowed only before the first full run, and recorded here with their reason.
