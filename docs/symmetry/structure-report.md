# The face structure of generic rotation-orbit polytopes: report

2026-12-14. Michael: "Go on both". This is item 3.
- Predictions and proof: docs/symmetry/structure-predictions.md, commit f49035c, before the checking code. Amendment 1 is commit
  d920b94, written before the rerun.
- Data: data/symmetry/structure_checks.json (rerun) and structure_checks_firstrun.json (first run, which crashed on B5).
- Script: scripts/structure_checks.py, about 90 seconds.

## Result

| | Check | Result |
|---|---|---|
| P1 | exact: <p - w p, v> >= 2 over all of W, equality exactly at the d simple reflections (B3, A4, B4, D4, F4, B5; 3 rational points each) | held (W up to 3,840 elements) |
| P2 | scan, 30 points per group (10 inside, 10 with one a_k at 1e-3, 10 with two): edges and facets at p | FAILED twice (floating-point limits near the walls; see below) |
| P3 | Proposition 6.3's formula at near-wall points (a_k down to 1e-3), 7 groups | held: worst relative error 3.1e-12 |

### P2 in detail

- **First run.** The edge test (hull of the cross-section) disagreed at 2 + 2 two-small points of B3 and B4. Each time it found
  one extra extreme ray. It then crashed on B5 with a Qhull precision error on the full hull. The cross-section scales a short
  edge of length eps by 1/eps^2, so near the walls its points span six orders of magnitude. In a look, an LP edge test on unit
  directions agreed with the theorem at all 80 such points.
- **Amendment 1** (LP edges; facets from the hull of {0} and the extreme unit directions).
  - Edges: held at all 300 points of all 10 groups.
  - Facets: failed at 9 of 300 near-wall points (B3 1, H3 2, A4 1, F4 2, B5 2, D5 1). Qhull again: with nearly coplanar
    directions it merges or splits cone facets, or stops with a wide-merge error.
  - In a further look (unregistered), each of the 2d predicted facet normals was tested directly, with all extreme rays on one
    side and the rays on the hyperplane of rank d - 1. They were facets of the cone at 30 of 30 near-wall points for B3, H3, A4,
    F4, B5 and D5. Qhull's count disagreed at 1 of those 180 points.
- I did not register a third amendment. The direct test checks that the predicted facets are facets but not that none is
  missing, so it could not fail the way the registered test could. P2 stays FAILED as registered. The failures are where
  floating point stops resolving the geometry, not where the theorem fails.

## The theorem (proved; see the predictions file for the proof)

Let W be finite and irreducible of rank d, p a point of the open chamber, Q = conv(W+ p), a_k = <p, n_k>, and
v = sum omega_k/a_k.

**(i)** <p - w p, v> >= 2 for every w != 1 in W, with equality exactly at the simple reflections.

**(ii)** The tangent cone of Q at p is {x : <x, omega_k> <= 0, <x, s_m v> <= 0}. Its extreme rays are exactly r_ij^(+-1) p - p.
The facets through p are:
- the d simplices conv(s_m s_n p : n);
- the cells conv(W+_{[d]-k} p) that are (d - 1)-dimensional: all of them for d >= 4, and for d = 3 those whose complementary
  pair has m >= 3.

So:
- hypothesis (E) holds at every point of the open chamber;
- the combinatorial type of conv(W+ p) does not depend on p, which is hypothesis (H);
- the polar-face assumption of Proposition 6.3 holds at every point.

Consequences for the note:
- Corollary 5.3 (snub polyhedra) no longer needs hypotheses.
- Proposition 6.3 and Corollary 6.4 hold for every point of the open chamber, in every rank.
- The open question "prove (E) and (H)" is closed.

The proof has two steps. The key inequality follows from writing p - w p along a reduced word: the first term gives exactly 2
and the others are positive. The tangent cone's cross-section {u >= 0 : sum u/a = 2, C u <= a} can only have vertices with two
nonzero coordinates, because each tight constraint forces u_m >= a_m.

## Fact and assumption

- **Proved:** (i) and (ii) for all finite irreducible W and all p in the open chamber.
- **Exact:** P1.
- **Floating point:** the edges at 300 scan points, P3, and the looks.
- **Not checked:** whether this structure theorem is already in the literature. That is part of item 4's search.

## Reproduce

    OMP_NUM_THREADS=1 uv run python scripts/structure_checks.py   # about 90 seconds
