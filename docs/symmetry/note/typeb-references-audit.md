# Reference audit of the type-B note (2026-12-14)

Every reference in docs/symmetry/note/typeb-shoji.tex was checked against a source, so that none is invented or garbled.
Crossref rate-limited the first pass (HTTP 429). Where it did, another source is named.

| key | reference as cited | checked against | result |
|---|---|---|---|
| AH | Achar and Henderson, Orbit closures in the enhanced nilpotent cone, Adv. Math. 219 (2008) no. 1, 27-62; arXiv:0712.1079 | Crossref (10.1016/j.aim.2008.04.008), arXiv journal reference | matches |
| AH-corr | Achar and Henderson, Corrigendum to "Orbit closures in the enhanced nilpotent cone", Adv. Math. 228 (2011) no. 5, 2984-2988; arXiv:1008.1117 | arXiv journal reference | matches (Crossref DOI 10.1016/j.aim.2011.05.030 not retrieved: 429) |
| DP | De Concini and Procesi, Symmetric functions, conjugacy classes and the flag variety, Invent. Math. 64 (1981) no. 2, 203-219 | Crossref (10.1007/bf01389168) | matches; Achar-Henderson's bibliography gives pages 203-230, which is wrong |
| GP | Garsia and Procesi, On certain graded S_n-modules and the q-Kostka polynomials, Adv. Math. 94 (1992) 82-138 | Achar-Henderson's bibliography (PDF p. 32, read directly); Crossref reference list of AH (vol 94, first page 82, 1992) | matches |
| Gri | Griffin, Orbit harmonics for the union of two orbits, arXiv:2204.04566 (2022) | arXiv | matches; no journal reference on arXiv |
| HRV | Hausel and Rodriguez-Villegas, Mixed Hodge polynomials of character varieties, with an appendix by N. M. Katz, Invent. Math. 174 (2008) no. 3, 555-624 | Crossref (10.1007/s00222-008-0142-x), arXiv math/0612668 | matches |
| K-DL | Kato, An exotic Deligne-Langlands correspondence for symplectic groups, Duke Math. J. 148 (2009) no. 2, 305-371; arXiv:math/0601155 | arXiv journal reference, Crossref search (10.1215/00127094-2009-028) | matches |
| K-ext | Kato, An algebraic study of extension algebras, Amer. J. Math. 139 (2017) no. 3, 567-615; arXiv:1207.4640 | Crossref (10.1353/ajm.2017.0015), arXiv | matches |
| K-Gl1m | Kato, Kostka polynomials of G(l,1,m), arXiv:2404.06268 (2024) | arXiv | matches; no journal reference on arXiv |
| LS | Liu and Shoji, Double Kostka polynomials and Hall bimodule, arXiv:1501.05996 (2015) | arXiv | matches; no journal reference on arXiv |
| Mac | Macdonald, Symmetric Functions and Hall Polynomials, second edition, OUP 1995 | Achar-Henderson's bibliography (PDF p. 32) | matches |
| Michel | Michel, The development version of the CHEVIE package of GAP3, J. Algebra 435 (2015) 308-336 | Crossref (10.1016/j.jalgebra.2015.03.031), arXiv:1310.7905 | matches |
| Sh2 | Shoji, Green functions associated to complex reflection groups, J. Algebra 245 (2001) 650-694 | Achar-Henderson's bibliography (PDF p. 32) | matches |
| Sh | Shoji, Green functions attached to limit symbols, Adv. Stud. Pure Math. 40, Math. Soc. Japan, Tokyo, 2004, 443-467 | Achar-Henderson's bibliography (PDF p. 32); Crossref reference list of AH (vol 40, first page 443, 2004) | matches |
| SS | Shoji and Sorlin, Exotic symmetric space over a finite field, II, arXiv:1212.5861 (2012) | arXiv | matches; no journal reference on arXiv |

**Dropped:**
- Tanisaki (Tohoku Math. J. 1982): its data could not be checked in this pass, and the note does not need it.
- Humphreys, for the divisibility of anti-invariants: replaced by the one-line argument in the proof of Lemma 4.1.

**Statements cited, and where they were read:**
- **Achar-Henderson:**
  - Definition 2.7, Proposition 2.8, Corollary 2.9 (PDF pp. 5-6);
  - (3.3) (p. 8);
  - Theorems 5.2 and 5.4, Corollary 5.3, Proposition 5.8 (pp. 22-27);
  - Conjecture 6.5 and (6.10) (pp. 30-31);
  - read directly.
- **The corrigendum's scope, Liu-Shoji's Lemma 3.4, and Kato's Corollary 3.11 and its reference [24]:** read by the reading agent,
  quoted verbatim in its reports.
- **Shoji-Sorlin's result:** from the abstract only.
- **Kato's proofs:** not read.
