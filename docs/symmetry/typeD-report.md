# Type D: orbit harmonics of W(D_n)-orbits, stage 1. Report

2026-12-14. Michael: "All three in the order of your choice". Predictions: docs/symmetry/typeD-predictions.md (commit 1d3e1e5).

**Records**
- **Script:** scripts/typeD_data.py, with subcommands pd1 and pd2.
- **Data:** data/symmetry/typeD.json (sections PD1, PD2), typeD_pd1_run.log and typeD_pd2_run.log.

## Result: 1 of 2 held; the failure is kept

| | Check | Result |
|---|---|---|
| PD1 | TD1's Hilbert series against the catalogue's measured layer dimensions, 31 type-D shapes, n = 5 to 8 | **held**: 31 of 31 (exact where saturated, on the measured prefix otherwise). The 12 unsaturated shapes now have complete Hilbert series |
| PD2 | R_{X_D} = R_{X_B}/(x₁⋯x_n), 28 ring sets, 4 ≤ n ≤ 6 | **failed**: 0 of 28. The quotient is too large in every ring set |

## What is proved

**TD0 (a zero coordinate).** If x₀ has a zero coordinate, then W(D_n)·x₀ = W(B_n)·x₀. Its ring is the type-B ring restricted to
W(D_n), whose graded character is the restriction of Shoji's row ξ(ν, z) (part 3). These polytopes are type-B polytopes.

**TD1 (no zero coordinate).**
- *The half orbit.* X_D is the half of X_B with a fixed product of signs. On it x₁⋯x_n is a nonzero constant c, so
  x^{S^c} = c·x^S/y_S.
- *Independence.* Over a point y of the squared orbit Y, the characters ε ↦ ε^S of the sign group, restricted to the coset
  {Πε = const}, agree up to a scalar exactly for complementary S. So I(X_D) splits over the 2^{n−1} pairs {S, S^c}.
- *Each pair.*
  - Each pair contributes gr_F ℂ[Y], of dimension |Y|.
  - The filtration is F_d = y_S·V_{⌊(d−|S|)/2⌋} + V_{⌊(d−n+|S|)/2⌋}. Here x^S a(y) + x^{S^c} b(y) corresponds to the function
    y_S a + c b on Y.
- *Group action.* The even sign changes act on x^S and x^{S^c} by the same character.

PD1 checks this against the catalogue's independent measurements.

## What was found

**PD2 fails.**
- The inclusion gr I(X_B) + (x₁⋯x_n) ⊆ gr I(X_D) is automatic, and for n = 2 it is an equality.
- From n = 4 on it is strict for every pair with 1 ≤ |S| < n/2.
  - Example: D6:100010, |S| = 1. The pair has dimension |Y| = 6, but x^S(R_Y/y_{S^c}R_Y) ⊕ x^{S^c}(R_Y/y_S R_Y) has dimension 11.
- So the D-ring is not the type-B ring modulo the D_n-invariant x₁⋯x_n.

**Read: the pair pieces** (data/symmetry/typeD.json, PD2 rows).
- **|S| = 0:** always R_Y(q²).
- **0 < |S| < n/2:** often exactly x^S·R_Y(q²), the lower of the two complementary sign patterns. The demicubes are the lower half of
  the cube exactly: Σ_{k<n/2} q^k χ^{((n−k);(k))}, plus the middle term when n is even.
- **Where the rule fails:** a function gets a lower degree through x^{S^c}.
  - Example: D5:10010 at |S| = 2. The constant function enters at degree n − |S| = 3 instead of 4: the piece is
    q² + q³ + 3q⁴ instead of q² + 4q⁴.
- **Middle pairs, |S| = n/2:** they combine both routes from the start.
- **So:** the D-ring is the orbit harmonics of a two-generator filtration on each pair. No closed formula is read yet.

## Next

**Stage 2:**
- the graded W(D_n)-characters of the pair pieces, as S_k × S_{n−k}-modules, with the swap symmetry for the middle pairs;
- a comparison with stage 4's SO(2n) Springer fibres, and with restrictions of type-B Shoji rows of other double partitions.

**The question to settle first:** is the D-ring of a half orbit the restriction of a single type-B module? Equivalently, is gr I(X_D)
W(B_n)-stable? PD2 would have given that, but its failure does not rule it out.
