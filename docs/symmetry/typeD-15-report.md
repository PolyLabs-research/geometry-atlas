# Type D, stage 15: the family ν = (a, 1, 1), and a route rule for its repeated labels. Report

2026-12-15. Michael: "Go back to (a,1,1)". Predictions: docs/symmetry/typeD-15-predictions.md (commit c41498b). The rule was found
on a ≤ 4 and registered before any computation for a ≥ 5.

**Records:** scripts/typeD_stage15.py, data/symmetry/typeD15.json and typeD15_run.log. The run took 3.2 s on one core. The pieces of
this family are tiny, at most 65-dimensional even at n = 12.

## Result: all held

| | Check | Prediction | Result |
|---|---|---|---|
| F1 | the route rule, out of sample, a = 5 to 10 (n = 7 to 12), every label and every orbit, from the closures without Kato's theorem | every pair | **held**: 11,100 of 11,100 |
| F1′ | the same, in sample, a = 2 to 4, now from the closures | all 960 | **held**: 960 of 960 |
| F2 | the true graded pieces (H^ξ modulo the sum of its covers) sum to the bottom: the lattice law | a = 2 to 10 | **held**: 9 of 9 |
| F3 | every repeated label has exactly two copies, at adjacent levels | a = 2 to 10 | **held**: 9 of 9 |
| F4 | ch H^ξ equals the exotic row of ξ | a = 2 to 8 | **held**: 70 of 70 orbits |

The two tables of the triple's harmonics were computed in the same run from the closures of ν = (1,1,1). They are the ones the
prediction file lists, and each type occurs once.

## The rule

**Setting.** For ν = (a, 1, 1), write an orbit as λ′ = (t + s, t, t):
- t = 1 when the triple column is D-type;
- s is the number of D-type singleton columns.

**Routes.** A label χ = χ^{(α;β)} of the bottom at y-degree e has a route into H^{(t,s)} for each type (γ_O; γ_S) of the triple's
harmonics at degree e such that:
- the type comes from B₃'s harmonics when t = 0 and from D₃'s when t = 1;
- α/γ_O and β/γ_S are horizontal strips;
- |β| − |γ_S| ≤ a − 1 − s. The free coordinates inside the sign set must be μ′-singletons carrying an x.

Let R be the number of routes and m the multiplicity of χ in its degree in the bottom. Then

**[H^{(t,s)} : χ] = min(m, R).**

This held on all 12,060 (label, orbit) pairs for n ≤ 12.

## What it means

**The upper bound is attained.** Pieri's rule gives "at most one copy per route", so [H^ξ : χ] ≤ min(m, R) for a reason we can write
down:
- H^ξ is spanned by translates of products of a triple harmonic with singleton factors;
- each type of the triple factor induces, with the free coordinates, a module that contains χ at most once.

The data says the bound is always reached.

**Which copy goes where.** The levels of a label's copies are where the route count crosses 1 and 2.
- A single label sits at the largest orbit with a route.
- For a repeated label (m = 2, always at y-degree 2):
  - one copy sits at the largest orbit with a route;
  - the other sits at the largest orbit with two routes.

  The best two routes always use free counts one apart, which is why the pairs sit one singleton column apart (F3).

**The lattice law for (a, 1, 1)** now holds from the closures for n ≤ 12, without Kato's theorem (F2). Along with it come the
explicit structure behind it and an explicit candidate for its proof.

## Next: a proof for every a

**"Only if"** is essentially written: the column-derivative description (stage 12, Step 0), Pieri's rule, and the two finite tables.

**"If"** needs explicit elements realising min(m, R) independent copies.
- For a single label, one route suffices, built as in stage 12 from Specht-type polynomials.
- For the repeated labels at y-degree 2, two routes must give independent copies wherever R ≥ 2.

That would be the first proof of the lattice law beyond two rows.

**Beyond this family.** The same route count makes sense for every ν: a type for each column, combined by Littlewood–Richardson.
Whether "min(m, R)" survives several nontrivial columns is a question for the data.
