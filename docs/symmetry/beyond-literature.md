# What was already known: literature check for beyond-report

2026-12-13. Michael: "c first" (look for the argument of docs/symmetry/beyond-report.md in the literature, starting with
Winter's thesis). Full texts read today, and passages quoted below checked against the text.

Read:
- Martin Winter, PhD thesis, "Spectral Realizations of Symmetric Graphs, Spectral Polytopes and Edge-Transitivity" (TU Chemnitz,
  2021, 184 pp.).
- Martin Winter, talk "Using Izmestiev's Theorem" (2022).
- Ivrissimtzis and Peyerimhoff, arXiv:1106.2509v2 (Groups Geom. Dyn. 2013).
- Ivrissimtzis, Lange, Liu and Peyerimhoff, "Polyhedral volume ratios, Izmestiev's Colin de Verdiere matrices and spectral
  gaps", arXiv:2410.02494 (2024).
- Izmestiev, arXiv:0704.0349.
- Tlusty, arXiv:1007.4132.

Skimmed and not relevant here: Winter, arXiv:2009.01568. Abstracts only: Winter, "Capturing polytopal symmetries by coloring
the edge-graph" (Discrete Comput. Geom. 2024, arXiv:2108.13483) and arXiv:2302.14194.

## Our property in the literature's words

Winter calls a polytope theta2-spectral when the span of its coordinate functions equals the eigenspace of the second-largest
adjacency eigenvalue of its own edge graph (thesis, Definitions 2.2 and 3.5). For shapes whose corners are all alike, the network
is regular. Then adjacency and Laplace eigenvectors are the same, and "lambda_2 holds exactly one copy of the coordinate pattern"
says this: the slowest drawing R* is theta2-spectral, and the shape is combinatorially equivalent to it. (For the Catalan solids
the two matrices differ. Winter's statements about them concern the adjacency matrix, ours the Laplace matrix.)

## Already known before us

- Edge-transitive shapes (our one-orbit rule) are theta2-spectral: Winter, thesis Theorem 3.14 and Corollary 3.15 (also
  arXiv:2009.02179), via Izmestiev. Theorem 3.14: "Let P be a polytope with 0 in int P and M its Izmestiev matrix. If (i) M_ii is
  the same for all i, and (ii) M_ij is the same for all ij in E, then P is theta2-spectral."
- Regular polytopes: Licata and Powers (1986), completed in Winter's thesis (Example 2.29).
- All-rings shapes (Coxeter permutahedra), at any positive edge weights:
  - The redrawing map comes from Perron-Frobenius (Ivrissimtzis-Peyerimhoff 2013, Corollary 1.7 and its proof). This is our step
    1 for this case.
  - The second eigenvalue is the geometric one (their Proposition 1.9, through an inequality on angles between subspaces, not our
    uniqueness count).
  - Its multiplicity is exactly the rank (Ivrissimtzis-Lange-Liu-Peyerimhoff 2024, Section 4.2): "the constant corank property of
    Izmestiev's matrix implies that the multiplicity of lambda_1(P_X) is constant ... This settles an open question posed in
    Remark 1.11(a) of [9]." So our steps 2-3, in the all-rings case, are in that paper.
- 3D uniform polyhedra: an informal enumeration (a 2020 website write-up, never published) that Winter cites as evidence.
- Two parts: lambda_2 eigenspaces give "tight" maps, where every hyperplane cuts into at most two pieces (Tlusty 2010). This is
  the property our check B10 measured.

## Open in the literature, as far as I found

- Winter's Question 3.20 (thesis): "If P is an 'irreducible' uniform polytope (or a Wythoffian polytope ...), then is it
  combinatorially equivalent to a theta2-spectral polytope?" Before it, in Example 3.11: "Most uniform polytopes seem to be
  'essentially theta2-spectral' ... The informal enumeration in [8] suggests this to be true in dimension three as well. Some own
  numerical experiments led to no counterexamples in higher dimensions."
- Winter's Question 3.19, repeated as closing Question 9: "Are spectral polytopes characterized by Theorem 3.14?"
- Winter's closing Question 16: "What is the deeper connection of the reflection groups with convexity?"

Web searches found no later answer to Questions 3.19 or 3.20. The searches were not exhaustive.

## What our work adds (my derivation plus numerical checks; not yet written up or checked by anyone else)

1. Question 3.20, yes for every Wythoffian polytope of a finite irreducible reflection group, with any ring pattern.
   - Step 1 (Perron-Frobenius on the Schur complement of the mirror Gram matrix) redraws the shape as a Wythoff polytope R* with
     the same rings.
   - Step 2 (uniqueness count) makes R*'s Izmestiev matrix equal lambda_2 I - L, up to scale. So its diagonal entries are all
     equal and its edge entries are all equal.
   - Winter's Theorem 3.14 then says R* is theta2-spectral.

   Only the all-rings case was covered before (2013 plus 2024). The 373 catalogue shapes check every step (beyond-report B1-B4).
   The four non-Wythoffian uniform shapes tested (snub cube, snub dodecahedron, snub 24-cell, grand antiprism) also have a convex,
   theta2-spectral slowest drawing. That is evidence for the "irreducible uniform" half of the question, not a proof.
2. Question 3.19, no. Four slowest drawings are theta2-spectral: those of the grand antiprism, and of generic orbit polytopes of
   the rotation groups A4+, B4+ and F4+. In each:
   - the lambda_2 eigenspace has dimension 4 and coincides with the span of the drawing's coordinates (principal cosines
     1.000000000000);
   - the drawing's hull edges are exactly the network;
   - the Izmestiev edge weights are unequal: max/min 1.569, 2.000, 2.108 and 2.000, with the diagonal constant.

   Izmestiev's matrix only rescales under a linear map, by exactly 1/|det T| (checked on the cube and on the grand antiprism's
   drawing for random T). This is also what lets Winter's 2024 colouring capture linear symmetries. So no linear image of these
   drawings meets Theorem 3.14's conditions either.
3. A small piece of Question 16. Step 1 uses one property of reflection groups: the mirror Gram matrix and its Schur complements
   have no positive entries off the diagonal. That is exactly what forces the slowest symmetric drawing to be convex.

## Correction to beyond-report

beyond-report.md said the argument "would settle" Ivrissimtzis and Peyerimhoff's Remark 1.11(a). That was already settled in 2024
(arXiv:2410.02494, Section 4.2), by the same Izmestiev route, for the all-rings shapes the remark is about. The report is corrected
to say so. The registered predictions file is left as it was.

## Caveats

- The argument is a sketch with numerical checks, not a written proof. Before any claim beyond "evidence and a sketch", it needs a
  careful write-up checked by someone who knows Izmestiev's theorem.
- Winter's later papers (2022-2024) were read only in abstract. They might touch Questions 3.19 or 3.20.
