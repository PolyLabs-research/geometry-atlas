# References of the third note (lattice-shoji.tex): audit

The note's bibliography, `lattice-refs.bib`, has eleven entries.
- **Ten** are copied unchanged from `typeb-refs.bib`. Those were checked against their sources for the second note; see
  `typeb-references-audit.md`. They are AH, AH-corr, GP, K-ext, K-Gl1m, LS, Mac, Sh, Sh2 and SS.
- **The eleventh**, KC-B, is the second note itself, `docs/symmetry/note/typeb-shoji.pdf` in this repository.

## What each citation supports

- **KC-B, Thm. A.** The graded character of the bottom module H^{(∅;ν)} with no zero coordinate, used in Proposition 4.1. Its
  proof rests on AH and LS, not on Kato's theorem.
- **AH, §2.** The parametrisation of orbits of GL_n on C^n × N by double partitions, used to describe Ξ(ν) as the orbits whose
  nilpotent part has Jordan type ν. It is a description only; no proof depends on it.
- **Mac, III.6.** Charge, giving K_{λν}(q) = q^{b−e} for two-row λ and ν.
- **GP.** The realisation of Specht modules by products of column Vandermonde determinants, used in Lemma 3.4.
- **Sh, Sh2, K-ext, SS, LS.** Background in the introduction: Shoji's Kostka functions and their geometric meaning.

No new outside source was added.

## Added for Section 6 (15 December 2026)

Four entries were added; the bibliography now has fifteen.

| Key | Entry | Checked against | Result |
|---|---|---|---|
| HRV | Hausel and Rodriguez-Villegas, Mixed Hodge polynomials of character varieties, with an appendix by N. M. Katz, Invent. Math. 174 (2008) no. 3, 555–624 | already audited for the second note (typeb-references-audit.md: Crossref 10.1007/s00222-008-0142-x, arXiv math/0612668) | matches |
| Jing | N. Jing, Vertex operators and Hall–Littlewood symmetric functions, Adv. Math. 87 (1991) no. 2, 226–248 | Crossref record of DOI 10.1016/0001-8708(91)90072-F (title, author, volume 87, issue 2, pages 226–248, issued June 1991) | matches |
| EC2 | R. P. Stanley, Enumerative Combinatorics, Vol. 2, Cambridge Studies in Advanced Mathematics 62, Cambridge University Press, 1999 | Theorem 7.19.7 (p. 361), the expansion s_{λ/μ} = Σ_T F_{D(T)} over standard skew tableaux, cited with this number and page in Gessel's and in McNamara's papers; descents are the i with i + 1 in a lower row | matches |
| LSch | A. Lascoux and M.-P. Schützenberger, Le monoïde plaxique, in Noncommutative Structures in Algebra and Geometric Combinatorics (Naples, 1978), Quad. "Ricerca Sci." 109, CNR, Rome, 1981, 129–156 | the citation as given in Wikipedia's "Plactic monoid" and in Hivert, Novelli and Thibon, C. R. Math. 2002 (same volume, pages, publisher and year) | matches |

**What the new citations support.**
- **HRV, Appendix (Katz).** A variety whose point counts over 𝔽_q are a polynomial in q has that polynomial's value at 1 as its
  Euler characteristic. Used in the proof of Theorem 6.4 (one-part vectors, without degrees).
- **Jing.** Names the operator Ht_κ ↦ Ht_{(m,κ)} in Theorem 6.5. It is a description only; the proof does not use it.
- **EC2, Thm. 7.19.7.** Gessel's fundamental expansion of skew Schur functions, used in the proof of Theorem 6.8 (hooks) to sum
  the weights of skew standard tableaux.
- **Mac, III.5.** The Pieri formula for Hall–Littlewood functions, which gives q^u h_k Ht_{(1^u)} = Ht_{(k,1^u)} + (q^u − 1) Ht_{(k+1,1^{u−1})}; also
  checked numerically for k + u ≤ 11 (49 of 49).
- **LSch.** The origin of the reflections σ_i. The note defines them in full, and the rule uses only that definition.

**New uses of entries already in the bibliography.**
- AH, §2 and Cor. 2.9 in Lemma 6.1; AH, Thm. 5.2 and Prop. 5.8 in Theorems 6.4, 6.5 and 6.8; AH, Cor. 5.3 in Remark 6.3(i).
- LS, Thm. 3.12 for the bottom as bitableaux.
- Mac, III.6 for charge; Mac, III.5 (Pieri) in Theorem 6.8.
