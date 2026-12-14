# Reference audit of the note (2026-12-14)

Every reference in docs/symmetry/note/wythoff-theta2.tex was checked against a source today, so that none is invented or garbled.

| key | reference as cited | checked against | result |
|---|---|---|---|
| BP | Berman and Plemmons, Nonnegative Matrices in the Mathematical Sciences, SIAM Classics 9, 1994 | standard monograph (not re-fetched) | fine |
| CG | Conway and Guy, Four-dimensional Archimedean polytopes, Proc. Colloquium on Convexity, Copenhagen 1965, 38-39 | Wikipedia "Uniform 4-polytope" references (local copy, 2026-08) | matches |
| Coxeter35 | Coxeter, Wythoff's construction for uniform polytopes, Proc. London Math. Soc. (2) 38 (1935) 327-339 | Crossref | matches (s2-38, 327-339, 1935) |
| Humphreys | Humphreys, Reflection Groups and Coxeter Groups, CUP 1990 | standard monograph (not re-fetched) | fine |
| IP | Ivrissimtzis and Peyerimhoff, Groups Geom. Dyn. 7 (2013) 591-615; arXiv:1106.2509 | Crossref, arXiv | matches |
| ILLP | Ivrissimtzis, Lange, Liu and Peyerimhoff, arXiv:2410.02494 (2024) | arXiv (text read during the review) | matches |
| Izmestiev | Izmestiev, The Colin de Verdière number and graphs of polytopes, Israel J. Math. 178 (2010) 427-444; arXiv:0704.0349 | Crossref, arXiv | matches |
| LP | Licata and Powers, A surprising property of some regular polytopes, technical report, Clarkson University, 1986 | Winter's thesis, bibliography entry [47] | matches |
| Lovasz | Lovász, Steinitz representations of polyhedra and the Colin de Verdière number, JCTB 82 (2001) 223-236 | Crossref | matches |
| Moller | Möller, Vierdimensionale Archimedische Polytope, doctoral thesis, Universität Hamburg, 2004 | Wikipedia "Uniform 4-polytope" references | matches |
| Winter-eig | Winter, Eigenpolytopes, spectral polytopes and edge-transitivity, arXiv:2009.02179 (2020) | arXiv | matches |
| Winter-thesis | Winter, Spectral Realizations of Symmetric Graphs, Spectral Polytopes and Edge-Transitivity, PhD thesis, TU Chemnitz, 2021 | the thesis itself (read during the review) | matches |

Other checks on the source:
- There are no comment lines in the .tex. The old author-line placeholder was removed when the authors were set.
- The citations of Winter's thesis (Def. 2.2, Def. 3.5, Ex. 3.10, Thm. 3.13, Thm. 3.14, Cor. 3.15, Q. 3.19, Q. 3.20, Def. E.2)
  were checked against the thesis text by the independent review, and Thm. 3.13's sign convention again today.

Novelty search (light, 2026-12-14):
- Semantic Scholar lists three papers citing arXiv:2009.02179: ILLP (2024), Graphical designs and Gale duality (2022) and
  Hybrid spherical designs (2025). None treats Questions 3.19 or 3.20.
- ILLP's main theorem is a volume formula for simple polytopes. It covers the all-rings case, which the note credits, and not
  general ringed sets or rotation orbits.
- A search for the face structure of generic rotation-orbit polytopes (Proposition 5.2) found only the classical description of
  snub polytopes as alternated omnitruncated polytopes.

This was not an exhaustive search. Before submission, a specialist's read is the better check.
