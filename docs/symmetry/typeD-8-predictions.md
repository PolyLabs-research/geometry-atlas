# Type D, stage 8: the graded pieces of the lattice. Predictions

2026-12-15. Michael: "thank you, back to the research". Stage 7 (docs/symmetry/typeD-7-report.md) proved one direction of the
lattice law. The rest (incomparable pairs never contain each other, intersections are no bigger than the join's, inclusion–exclusion)
would follow from one basis adapted to every H^ξ. Data first: this stage computes what each level of the lattice holds. Written
before any code for this step was run.

## The objects

**The pieces.** For ν ⊢ n and ξ = (λ′; μ′) ∈ Ξ(ν), the graded piece is

G_ξ = H^ξ / Σ_{η covers ξ} H^η.

It is a graded W(B_n)-module.
- Its dimensions are stage 6's R1.
- Its character is computed directly, by traces on the closures, with no use of Kato's theorem and no use of distributivity:
  ch G_ξ = ch H^ξ − ch(Σ_{covers} H^η).

**The swap and the twist.**
- The swap ξ = (λ′; μ′) ↦ ξ* = (μ′; λ′) is an involution of Ξ(ν) that reverses the order.
- ε is the 1-dimensional character of W(B_n) that is trivial on permutations and −1 on each sign change.
- Tensoring with ε sends χ^{(α;β)} to χ^{(β;α)}.

## Where the prediction comes from (worked before any code)

For ν = (2,1) the lattice is a chain: (∅;21) < (1;11) < (11;1) < (21;∅).
- The bottom is the full type-B ring, H̃_{21}[X + qY; q²] = s_3[X + qY] + q² s_21[X + qY].
- The top is the octahedron's ring: χ^{(3;∅)} in degree 0, χ^{(2;1)} in 1 and χ^{(21;∅)} in 2.
- The next level is the cuboctahedron's ring minus the octahedron's, which forces G_{(11;1)} = χ^{(1;2)} in degree 2 plus
  χ^{(11;1)} in degree 3.
- What is left of the bottom splits into G_{(1;11)} = χ^{(2;1)} in degree 3 plus χ^{(1;11)} in degree 4, and G_{(∅;21)} = χ^{(∅;3)},
  χ^{(1;2)}, χ^{(∅;21)} in degrees 3, 4, 5.
- Each of these is the ε-twist of its swap, shifted so the top degrees line up.

For ν = (n) the same holds trivially: G_{(a;n−a)} = χ^{(a;n−a)} in degree n − a.

## Checks

| | Check | Prediction |
|---|---|---|
| P1 | ch H^ξ equals the exotic row of ξ (Kato's theorem, computed here without it), every ξ in the domain | holds for all 338 |
| P2 | the swap twist: ch G_{ξ*}(q) = q^{\|λ′\|−\|μ′\|} · (ε ⊗ ch G_ξ)(q), in every irreducible and degree, every ξ in the domain | holds for all 338 |
| P3 | consequence of P2 and the type-B theorem: dim G_{(∅;ν)} = dim G_{(ν;∅)} = 2^{n−ν₁} n! / Π ν_i! | holds for all 47 ν |

**Domain.** Every ν ⊢ n with 2 ≤ n ≤ 8 and |Y| ≤ 420: 47 ν and 338 orbits. The exotic rows for n ≤ 8 are in
data/symmetry/exotic_springer.json.

**Why P2 matters.**
- **The dimensions.** It explains stage 6's swap symmetry of the dimensions.
- **Half orbits.** For odd n, ξ ↦ ξ* exchanges the orbits with |μ′| ≤ (n−1)/2 and those with |μ′| ≥ (n+1)/2. So with distributivity,
  a half orbit's harmonics, Σ_{ξ∈M(ν)} H^ξ, have exactly half the dimension of the bottom.
- **Both halves of a type-B orbit.** Its two half orbits then have the same ring.

## Read, not predicted

- **R1.** For each G_ξ, the list of (irreducible, degree), and whether it is multiplicity-free.
- **R2.** A rule assigning the terms of the closed form H̃_ν[X + qY; q²] = Σ_λ K̃_{λν}(q²) Σ_{α,β} c^λ_{αβ} q^{|β|} χ^{(α;β)} to the
  levels ξ, if one can be read off.
- **R3.** The pieces' Hilbert series.

## Amendments

Allowed only before the first full run, and recorded here with their reason.

**A1 (before the first full run).** P1 is checked for n ≥ 3 only, on 333 orbits. The stored exotic rows
(data/symmetry/exotic_springer.json) start at B3. The five orbits of n = 2 still count for P2 and P3. Found when wiring the check
to the stored rows, before any result was computed.
