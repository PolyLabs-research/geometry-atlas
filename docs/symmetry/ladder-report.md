# The ladder, stage 1: report

2026-12-14. Michael: "lets start climbing that ladder".

- Predictions: docs/symmetry/ladder-predictions.md, commit 496dc52, registered before any code ran on the catalogue.
  - The per-shape values of L2 come from scripts/ladder_predict.py and data/symmetry/ladder_predicted.json. They were computed from
    group data alone.
- Script: scripts/ladder_data.py, 18 minutes of compute (1,053 s) on two cores (cores 0-1).
  - The CPU governor held the run paused at first, because the Primes research benchmark was using other cores. It was replaced by
    a guard that only watches heat: pause at 95 C, resume at 88 C. The sensor spikes, so the guard paused the run 49 times,
    each for a few seconds.
- Data:
  - data/symmetry/ladder_shapes.parquet, one row per shape (373);
  - ladder_eigenspaces.parquet, one row per eigenspace, with its energy in every layer;
  - ladder_checks.json, the verdicts;
  - ladder_run.log.

## Result: 3 of 4 held

| | Check | Result |
|---|---|---|
| L1 | rung 1 has multiplicity d (control: Theorem A) | held in 373 of 373 |
| L2 | rung 1 follows the exponents of the group: (a) its degree, (b) exactly which layers hold its energy | **held in 372 of 372**, both parts |
| L3 | rung 2 has no energy in layers 0 and 1, and some in layer 2 | **failed in 23 of 367**: all type A, all a second copy of the coordinates (below) |
| L4 | shapes with t ≥ 2s − 2 have the Delsarte–Goethals–Seidel spectrum and layered eigenspaces (control) | held in 22 of 22 |

The input checks held for all 373 shapes: every edge count matches the f-vector, and every graph is regular. The layer
computations are clean: the smallest gap between kept and dropped singular values is 4·10¹⁰.

## The exponent law (L2)

Write the slowest vibration (rung 1, the λ₂ eigenspace) as polynomials in the corner coordinates. Its degree is an exponent of the
group. Which exponent is fixed by the ringed nodes:
- Count the orbits r′ of the ringed nodes under the diagram symmetries that preserve them.
- Keep the exponents whose invariants those symmetries fix:
  - all of them if there is no such symmetry;
  - the odd ones for A_n and E6;
  - all but the Pfaffian's for D_n.
- The degree is the r′-th exponent kept.

Moreover, the vibration's energy lies exactly in the layers numbered by the first r′ kept exponents, and in no other layer.

Examples:
- The truncated icosahedron (H3, exponents 1, 5, 9) has its slowest vibration in layers 1 and 5.
- The six two-ring H4 shapes (exponents 1, 11, 19, 29) have theirs in layers 1 and 11.
- The truncated octahedron is A3 with all rings (one symmetric orbit pair), or B3 with two rings. Both constructions give 3, and
  3 is what we see.

How much was tested:
- The prediction was made for 372 shapes from group data alone, with degrees from 1 to 11. Every degree and every support matched.
- The symmetry (parity) part was decisive in 15 shapes (13 of type A, 2 of E6), where taking the plain r′-th exponent would have
  predicted wrongly.
  - For example, A5 with all rings: the plain rule gives 3, the parity rule 5, observed 5.
- The 92 shapes at degree 1 are exactly the one-orbit (θ₂-spectral) shapes. For them the vibration is the shape's own coordinates.
  For every other shape it is a blend reaching up to an exponent.

Why it holds. This is a proof outline; one step is still an assumption:
1. By Theorem A, rung 1 consists of the coordinate functions of P* = conv(W p*). These are the values of the W-equivariant map Ψ
   with Ψ(x₀) = p*.
2. Averaging over W shows the following. If these functions are restrictions of polynomials of degree at most k, then so is Ψ,
   by an equivariant polynomial map of degree at most k.
3. By Solomon's theorem (1963), the equivariant polynomial maps form a free module over the invariants. Its basis is the gradients
   ∇f_i of the basic invariants, of degrees m_i (the exponents). On one orbit the invariants are constants.
4. So the degree of rung 1 is the least k with p* in the span of {∇f_i(x₀) : m_i ≤ k}.
5. Schur orthogonality turns this into the energy profile. The energy in layer k is the squared part of p*/|p*| that is new at
   degree k, in the Gram–Schmidt order of the gradients.
6. A diagram symmetry σ that preserves the rings fixes x₀ and p*. If f∘σ = −f, it reverses ∇f(x₀), which is then orthogonal to
   p*. That is the parity rule.
7. **Still assumed:** general position. The first r′ kept gradients at x₀ are independent, and p* has a part along the last of
   them.
   - For types A, B and D this should follow from a Vandermonde argument (corners with distinct coordinate values), but it has not
     been written out.
   - For the exceptional types it is a finite check.
   - The data say it holds in all 372 shapes.

## Rung 2: what failed and why (L3)

All 23 failures are of type A (A4 to A8). In every one, rung 2 has some energy in layer 1, and the rest mostly in layer 2 (71 to 98
percent). In 18 of the 23, rung 2 has multiplicity exactly d: it is the second copy of the coordinate representation, the second
eigenvalue of the matrix T_c of Lemma 3.2. In the other 5, that copy shares its frequency with another representation. For
example, for A5 with rings 1 and 3 the multiplicity is 14 = 5 + 9, matched by dimension.

The reason is particular to type A:
- Its second exponent is 2, so its quadrics (degree-2 harmonics) contain a copy of the coordinate representation. For the
  symmetric group, Sym²(V) = 1 + V + V_(n−1,2).
- In these 23 shapes that copy comes first among the quadric patterns.
- In every other type the second copy of the coordinates sits at degree 3 or higher, and it never came at rung 2.

So rung 2 is still "the quadrics" in kind, but L3 was worded by layer instead of by representation. In type A the coordinates
themselves occur among the quadrics. This is a failure of the registered wording. The better wording (rung 2 carries a
representation of the degree-2 harmonics) needs the representations identified, which this stage did not do.

## Up the ladder (read, not predicted)

By L2, the 281 shapes that are not one-orbit stop at rung 0: their slowest vibration is already a blend. Among the 92 one-orbit
shapes:

| how the ladder ends | shapes |
|---|---|
| complete: every rung pure, degrees never decreasing | 46 |
| at a blend (an impure rung) | 37 |
| at an inversion (a pure rung of lower degree after a higher one) | 6 |
| undecided (a rung beyond the computed layers) | 3 |

- **Rung 2 among the one-orbit shapes:** pure and of degree 2 in 68 of 86. The others are blends reaching degree 3, 4, 6 or 10.
- **Inversions:** the dodecahedron (rung 5 has degree 3, after a degree-4 rung) and five shapes of types A and B in 4D to 8D.
- **Complete ladders:**
  - the simplices, cross-polytopes and cubes in every dimension;
  - the icosahedron, 24-cell and 600-cell;
  - the rectified simplices (A_n with one inner ring; their graphs are Johnson graphs);
  - the halved cubes (D_n ringed at a short leg);
  - the rectified cross-polytopes (B_n ringed at the next-to-last node; degrees 0, 1, 2, 2, 3, 4) and B6 ringed at node 4;
  - the Gosset family: 2_21 (27 corners) and 1_22 (72) for E6, 3_21 (56), 2_31 (126) and 1_32 (576, nine rungs) for E7, and
    4_21 (240) for E8.
  - Many of these are the classical Q-polynomial schemes (Johnson, hypercube, halved cube) and the Gosset polytopes. The 24-cell and
    600-cell are group polytopes.
- **Tallest strictly in order** (rung k pure of degree exactly k):
  - the n-cubes (degrees 0 to n);
  - the 600-cell (degrees 0 to 6, then 6 and 7: complete, two rungs at degree 6);
  - the rectified 6-, 7- and 8-cubes:
    - the 6- and 7-cubes have every rung pure and in order except the last, which is a blend;
    - the 8-cube's last rung is beyond the computed layers.

## Other things read

- **The omnitruncated 24-cell** (F4, all rings, not predicted): rung 1 has degree 7, with its energy in layers 1 and 7 (99.7 and 0.3
  percent).
  - By the parity rule, the flip of the F4 diagram must reverse the degree-6 invariant (exponent 5) and fix the degree-8 one
    (exponent 7).
  - Inferred, not tested: the degree-12 invariant must be reversed too. Otherwise the invariants of the extended group (order 2,304)
    would be a polynomial ring, and that group would have to be generated by reflections. It is not.
- **Constructions disagree once, as expected:** 4d-0017, the rectified 24-cell, is predicted at 1 from F4 and at 3 from B4. Observed 1.
  Its extra F4 symmetry pins p* down further, so the formula must use the full symmetry group.
- **L4 applies to 22 shapes** (the regular simplices and cross-polytopes, the icosahedron, 2_21, 3_21, 4_21 and a few others).
  - Bannai and Bannai's antipodal version (t ≥ 2s − 3) would also cover, for example, the cube and the 24-cell. It was not part of
    L4.

## Literature (checked 2026-12-14)

- **The 600-cell's spectrum is known.**
  - Saldanha and Tomei, "Spectra of regular polytopes" (DCG 1992), and Buekenhout and Parker (1998).
  - Saldanha and Tomei, arXiv:math/9712252, build its representations from the monomial spaces.
- **Representations and degrees:**
  - Ladisch, arXiv:1604.07066, Thm 7.1, matches its eigenspaces with the irreducible representations of SL(2,5).
  - Kostant (2006, arXiv:math/0411142) gives the degrees at which each representation of the binary icosahedral group first occurs:
    1 to 5, then 6, 6, 7. These are our degrees.
- **Not found:**
  - anything tying the frequency order to the polynomial degree or to the McKay graph;
  - anything applying Solomon's covariants to the eigenvectors of polytope graphs.
- **Delsarte, Goethals and Seidel** (Geom. Dedicata 1977), Theorem 7.4, is L4's source. Bannai and Bannai (Europ. J. Combin. 2009),
  Theorems 2.4 and 2.5, add the antipodal case.
- **The mass-weighted observation from the directions discussion is essentially in print.** Winter (IMRN 2024, arXiv:2302.14194)
  has two pieces:
  - Prop. 3.5: the row sums of Izmestiev's matrix are (d−1)·vol(F_i)/|p_i|, by Euler's identity;
  - Appendix F: the Laplacian form.

## Fact and assumption

- **Exact arithmetic:** the group data behind L2's predictions.
- **Floating point:** everything else, with energies below 10⁻⁸ counted as zero. In the rung-1 profiles:
  - the smallest energy that counts is 7.5·10⁻⁸ (A8 with rings 1, 3 and 4, in layer 2);
  - the largest that does not count is 2·10⁻²⁷.
  - So any threshold between 10⁻²⁰ and 7·10⁻⁸ gives the same verdicts.
  - Some predicted layers carry very little energy, down to 10⁻⁷ to 10⁻⁵ in six shapes: p* sits close to, but not in, the span
    of the lower gradients.
- **Assumed:** the general-position step in the proof of L2. It is checked in the data, not proved.
- **Not done:** identifying representations (characters). That is needed to restate L3 properly, and for the next stage.

## Next (proposed)

Stage 2: why ladders break.
- Identify each eigenspace's representation, using characters at random group elements.
- Test that a rung is pure exactly when its representation occurs only once on the corners.
- Test that every representation's copies sit at the layers named by its fake degrees. Fake degrees are the generalisation of
  exponents to every representation, so this is L2 extended to all rungs.
- Prove the 600-cell's ladder (and the 24-cell's and 16-cell's) from the McKay graph.

## Reproduce

    uv run python scripts/ladder_predict.py                     # the registered predictions, seconds
    OMP_NUM_THREADS=2 uv run python scripts/ladder_data.py      # about 30 minutes on two cores
