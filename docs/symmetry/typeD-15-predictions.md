# Type D, stage 15: the family ν = (a, 1, 1), and a route rule for its repeated labels. Predictions

2026-12-15. Michael: "Go back to (a,1,1)", after the abc side quest. Stage 14 found that (a, 1, 1) is the natural first family beyond
two rows:
- its pieces are multiplicity-free;
- every repeated label of its bottom has exactly two copies, one singleton column apart.

This stage finds which copy goes where, and tests a rule for it out of sample, without Kato's theorem.

## Setting

**Coordinates on the lattice.**
- ν = (a, 1, 1), n = a + 2. The columns of ν are one triple C and a − 1 singletons.
- An orbit ξ = (λ′; μ′) ∈ Ξ(ν) is λ′ = (t + s, t, t), with t ∈ {0, 1} and 0 ≤ s ≤ a − 1:
  - t = 1 when the triple is a column of λ′ (D-type, factor Δ_D(C) = V(y_C));
  - s is the number of singleton columns of λ′ (factor 1). The other a − 1 − s singletons are columns of μ′ (factor x_m).
- The order is (t, s) ≤ (t′, s′) iff t ≤ t′ and t + s ≤ t′ + s′. As a lattice this is the strip of ν = (a, 1).

**Why H^ξ is spanned by products.** H^ξ is the W-span of products h_C · Π_m h_m.
- h_C is a harmonic of the triple: in B₃'s harmonics when t = 0, in D₃'s when t = 1.
- h_m is x_m or 1 for a μ′-singleton, and 1 for a λ′-singleton.
- This is the column-derivative description of stage 12.

**Routes.** The triple's harmonics, sorted by y-degree e and by their type (γ_O; γ_S) under S_{C∖S} × S_{C∩S}, are the bottom and the
top of ν = (1,1,1):

| e | B₃ (t = 0) | D₃ (t = 1) |
|---|---|---|
| 0 | (∅;3), (1;2), (2;1), (3;∅) | (1;2), (2;1), (3;∅) |
| 1 | (∅;21), (1;11), (1;2), (11;1), (2;1), (21;∅) | (1;11), (11;1), (2;1), (21;∅) |
| 2 | the same six as e = 1 | (11;1), (21;∅) |
| 3 | (∅;111), (1;11), (11;1), (111;∅) | (111;∅) |

A **route** for a label χ = χ^{(α;β)} at y-degree e into H^{(t,s)} is a type (γ_O; γ_S) in the t column at degree e such that:
- α/γ_O and β/γ_S are horizontal strips;
- the free coordinates inside the sign set, |β| − |γ_S| of them, number at most a − 1 − s, because only μ′-singletons can supply
  them.

By Pieri's rule, each route contributes at most one copy of χ. So [H^{(t,s)} : χ] ≤ min(m, R), where m is χ's multiplicity in the
bottom and R is the number of routes.

## The rule (found on a ≤ 4, registered here)

**Route rule.** For every label χ of the bottom, at y-degree e with multiplicity m, and every (t, s):

[H^{(t,s)} : χ] = min(m, R(χ; t, s)).

**Timing, stated plainly.** The rule was found by hand on a = 4.
- A short script then checked it on all 960 (label, orbit) pairs for a = 2, 3 and 4, with no mismatch. The script used the exotic
  rows, which stage 8 confirmed equal the closures at that size.
- No data with a ≥ 5 was examined for the rule.
- Stage 14 had already reported, from Möbius sums (Kato), that repeated labels come in adjacent pairs for a ≤ 8. So F3 is blind
  only for a = 9 and 10.

## Checks

All characters come from traces on the closures, mod 2^26 − 5, without Kato's theorem. The domain is a = 2 to 10, so n = 4 to 12.

| | Check | Prediction |
|---|---|---|
| F1 | the route rule, out of sample: every label of the bottom and every orbit, a = 5 to 10 | holds for every pair |
| F1′ | the same, in sample, a = 2 to 4, now computed from the closures | holds for all 960 pairs |
| F2 | the lattice law: the true graded pieces, H^ξ modulo the sum of its covers, sum to the bottom | holds for every a = 2 to 10 |
| F3 | every repeated label of the bottom has exactly two copies, at adjacent levels: the same t, and s one apart | holds for every a = 2 to 10 |
| F4 | ch H^ξ equals the exotic row of ξ (Kato's theorem, checked directly on this family) | holds for every ξ, a = 2 to 8 (n ≤ 10, where rows exist) |

## What would follow

- **The upper bound.** "Only if" is the route bound, which follows from Pieri's rule. The data would say it is always attained, up
  to m.
- **The proof** would then need two things:
  - the bound, made rigorous;
  - explicit elements realising min(m, R) independent copies.

  That is stage 12's shape, with a multiplicity count in place of a membership test.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
