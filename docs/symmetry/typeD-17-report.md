# Type D, stage 17: the frontier, several long columns. Report

2026-12-15. Michael: "lets tackle that frontier". Predictions: docs/symmetry/typeD-17-predictions.md (commit c32e7a3).

**Records:**
- scripts/typeD_stage17.py, with data/symmetry/typeD17.json and typeD17_run.log (5.6 s);
- reads, run after the checks: scripts/typeD_stage17_reads.py and data/symmetry/typeD17_reads.json.

## Result: the conjecture failed; the upper bound and the sanity checks held

| | Check | Prediction | Result |
|---|---|---|---|
| G0 | the general count reproduces the proved cases (two rows and (a,1,1), n ≤ 10) | every case | **held**: 26,386 of 26,386, 40 ν |
| G1 | [H^ξ : χ] = min(m, R) for every other ν with n ≤ 10 | every case | **failed**: 866,606 of 1,045,954 (82.9%); only 7 of 95 ν agree fully |
| G2 | the upper bound [H^ξ : χ] ≤ R, every ν with n ≤ 10 | every case | **held**: 1,072,340 of 1,072,340, 135 ν |

G1 by kind of ν:
- **hooks with one long column:** 85.1%. 7 of 28 ν agree fully, and they are exactly the trivial ones (1ⁿ), which have no free coordinates.
- **distinct long columns:** 79.1%, with 0 of 37 ν agreeing fully.
- **repeated long columns:** 87.9%, with 0 of 30 ν agreeing fully.

## Reads (not registered)

- **R1: the smallest failures, all at n = 5, nine in all.**
  - Six are at the top orbit of ν = (2,1,1,1): D₄ harmonics on four coordinates, and one free coordinate.
  - Three are at the orbit ((1,1,1);(1,1)) of ν = (2,2,1): D₃ on a triple and B₂ on a pair.
  - Each is one copy short.
  - **Confirmed from the closures, without Kato's theorem**, at the top orbit of (2,1,1,1):
    - χ^{((1,1,1);(1,1))} in degree 10 has 0 copies, with m = 1 and R = 1;
    - χ^{((2,1,1);(1))} in degree 9 has 1 copy, with m = 2 and R = 2.
- **R2: the shortfalls.** They grow quickly with n, from 1 copy at n = 5 to 165 at n = 10. Failures occur at every kind of orbit. By the
  number of D-type columns of length ≥ 2:
  - 0 such columns: 22,094 failures;
  - 1: 110,754;
  - 2: 42,381;
  - 3: 4,044;
  - 4: 75.
- **R3: multiplicity.** 95% of the failures, 169,604 of 179,348, are labels with m ≥ 2.

## What it means

**The route count is a true upper bound for every Jordan type.** H^ξ is a quotient of the module induced from the symmetrised product of
the column harmonics. So [H^ξ : χ] ≤ R holds generally, as an argument and on all 1,072,340 cases with n ≤ 10. That gives an "only if"
for every ν.

**"Copies = min(m, R)" is special to two rows and (a, 1, 1).**
- **What breaks it.** Once there is a column of length 4, or two columns of length ≥ 2 with free coordinates around them, translates of
  the local harmonics satisfy extra linear relations. Routes that the bottom has room for are then not realised.
- **Why stage 16 escaped this.** There, every relation among translates removed only labels beyond the bottom's multiplicity. That is
  no longer true here.

**The frontier, made precise.** The exact count needs the span that the translates actually realise, not just the routes. The two
smallest failures are the place to find out why:
- the top orbit of (2,1,1,1);
- the orbit ((1,1,1);(1,1)) of (2,2,1).

**Next.** Compute their realised spans in stage 16's fixed-degree model, which is small at n = 5. Then identify the relations that kill
the missing routes, and look for the condition that predicts them. A degree or Garnir-type condition on the local polynomials is the
first candidate.
