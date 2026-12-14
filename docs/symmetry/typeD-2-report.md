# Type D, stage 2: the characters of the half orbits. Report

2026-12-14. Michael: "D stage 2". Predictions: docs/symmetry/typeD-2-predictions.md (commit 9509526).

**Records**
- **Script:** scripts/typeD_stage2.py, with subcommands odd and even.
- **Data:** data/symmetry/typeD2.json (sections odd, even), typeD2_odd_run.log and typeD2_even_run.log.
- **Method:** exact, modulo 2²⁶ − 5, on the squared points Y through stage 1's pair decomposition.

## Result: both checks held

| | Check | Result |
|---|---|---|
| E1 | odd demicubes are the lower half of the cube and equal Chevie's exotic row ((⌈n/2⌉); (⌊n/2⌋)) | **held** for n = 3, 5, 7 (rows 2.1, 3.2, 4.3) |
| E2 | D4:0010 (the 16-cell) has mixed tops, so its ideal is not W(B₄)-stable | **held** |

**Cross-check.** For n = 5 the two independent routes agree for all 8 ring sets, every character and degree:
- the W(B_n)-character read from the parity split;
- the W(D_n)-traces through the pair formulas, including the swap operator, induced to W(B_n).

## What is proved

**S1 (n odd).** The two parts of a pair have degrees of different parity, so the ideal of a half orbit is W(B_n)-stable. The ring is
then a graded W(B_n)-module, ⊕_S x^S Q_S.

**S2 (odd demicubes).** R_{X_D} is Shoji's module for ((⌈n/2⌉); (⌊n/2⌋)), the span of the squarefree monomials of degree < n/2.

**A consequence for n odd (given Kato).** Suppose R_{X_D} has the character of an exotic row ξ′.
- Its top degree is then b(ξ′), where it is χ^{ξ′} once.
- By part 3's multiplicity-one lemma that top is V^{ξ′}, so R_{X_D} maps onto R^{ξ′}.
- Kato's theorem gives equal dimensions.

So R_{X_D} = R^{ξ′}: every matched odd half orbit below is a Shoji module.

## Read: odd n (27 ring sets: all with n = 3, 5, and the 17 with n = 7 and at most 210 squared points)

**18 of 27 match an exotic row exactly**, and whether a ring set matches depends only on ν:

| ν | matched row ξ′ = (λ′; μ′) |
|---|---|
| (3), (5), (7) | (2;1), (3;2), (4;3) |
| (2,1) | (11;1) |
| (3,2) | (21;11) |
| (4,3) | (22;21) |
| (3,1,1) | (111;2) |
| (2,2,1) | (111;11) |
| (3,2,2) | (211;111) |
| (3,3,1) | (22;111) |
| (2,1,1,1) | (1111;1) |
| (4,1,1,1) | (1111;3) |

**In every match λ′ + μ′ = ν, part by part:** x has Jordan type ν, as for the type-B orbits.

**No match:** ν = (4,1), (5,2), (6,1), (4,2,1), (5,1,1) (9 ring sets).
- In D5:10010 (ν = (4,1)) the top degree holds two irreducibles, (3;11) and (21;2). So no Shoji module can match it.

## Read: even n (all 20 ring sets with n = 4, 6)

**Mixing.**
- 13 of 20 ring sets mix (both components meet in some graded piece), including every very even ν.
- The 7 that do not mix have a W(B_n)-stable ideal.

**Up to the swap (α; β) ↔ (β; α), 14 of 20 match an induced exotic row**, K̃_{(α;β),ξ′} + K̃_{(β;α),ξ′}. The 6 that do not are
exactly the ring sets whose ν is very even (all parts even): (4), (2,2), (6), (4,2) twice, (2,2,2). Very even partitions are where type
D's orbits and Springer representations split in two; the induced characters cannot see that split.

| ν | matched row(s) | mixing |
|---|---|---|
| (3,1) | (11;2) or (2;11) | yes |
| (2,1,1) | (111;1) | no |
| (3,3) | (22;11) | no |
| (3,2,1) | (111;21) or (21;111) | yes |
| (2,2,1,1) | (1111;11) | no |
| (5,1) | (3;21) | yes |
| (4,1,1) | (111;3) | yes |
| (3,1,1,1) | (1111;2) | no |
| (2,1,1,1,1) | (11111;1) | no |

Again λ′ + μ′ = ν in every match.

**Partial patterns, not a rule yet.** Two families cover most matches:
- (1^ℓ; ν − 1^ℓ), subtracting 1 from every part. Examples: (3,1,1), (4,1,1,1), (2,2,1), (2,1,1,1), (4,1,1), (3,1,1,1).
- (ν − 1^ℓ; 1^ℓ). Examples: (3), (3,2), (3,2,2), (3,3,1), (3,3).

These do not fit: (5), (7), (4,3) and (5,1). There the parts are split nearly in half.

## What it means

**For odd n,** type D is now in the same frame as type B for most shapes: the ring of a half orbit is a W(B_n)-module, and in 18 of 27
cases it is a Shoji module for an orbit of x of Jordan type ν.

**For even n,** the very even partitions behave as type D's theory leads one to expect, and the rest match type-B rows up to the swap.

**Stage 3 would:**
1. find the rule ν ↦ ξ′ and test it on new shapes, for example n = 7 with more squared points, and n = 8, 9;
2. explain the failures, where the top degree is reducible;
3. for very even ν, compute the split characters with W(D_n)'s own character table, and compare with SO(2n)'s split Springer
   representations.
