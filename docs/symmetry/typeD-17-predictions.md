# Type D, stage 17: the frontier, several columns of length two or more. Predictions

2026-12-15. Michael: "lets tackle that frontier". The route rule of stages 15 and 16 counts how the harmonics of one long column fit a
label. This stage writes down the count for every ν and tests it on all ν with n ≤ 10.

## The general route count (worked out on paper before any code)

**Step 0 for every ν.** H^ξ is spanned by translates of products Π_C h_C over the columns C of ν.
- h_C lies in the harmonics of B_c when C is a column of μ′, and of D_c when C is a column of λ′, where c is the column's length.
- Harm(D_c) ⊆ Harm(B_c). Choose a W(B_c)-stable complement Q_c.

**Equal columns.** Columns of the same length are interchangeable coordinate sets. For one length c, with r = m_c columns of which
r_B are columns of μ′, the products span the symmetrised space ⊕_{i ≤ r_B} Q_c^{(i)} D_c^{(r−i)}. As a module of the wreath product,
its graded Frobenius characteristic (two alphabets X, Y and q) is

Φ_c = Σ_{i=0}^{r_B} h_i[F_{Q,c}] · h_{r−i}[F_{D,c}],

with F_{D,c} = ch Harm(D_c), F_{Q,c} = ch Harm(B_c) − F_{D,c}, and h_i[·] plethysm. The plethysm acts on each alphabet: p_k sends
p_j(X) to p_{jk}(X), p_j(Y) to p_{jk}(Y), and q to q^k.

**The count.** R(χ; ξ) is the coefficient of s_α(X) s_β(Y) q^d in U_ξ = Π_c Φ_c, for χ = χ^{(α;β)} in degree d.
- H^ξ is a quotient of the module induced from the columns' stabiliser, so [H^ξ : χ] ≤ R.
- **Two checks against the earlier stages.**
  - For single boxes, F_D = s_1(X) and F_Q = q s_1(Y), so Φ_1 = Σ_{i ≤ r_B} q^i h_i(Y) h_{r−i}(X): the merged pool of free
    coordinates.
  - For (a, 1, 1), R is stage 15's count.

## Checks

The data are the exotic rows (Kato's theorem gives ch H^ξ). They were checked against the closures for n ≤ 8 with |Y| ≤ 420 (stage 8)
and for (a, 1, 1) to n = 10 (stage 15). m is χ's multiplicity in the bottom.

| | Check | Prediction |
|---|---|---|
| G0 | the count reproduces the proved cases: [H^ξ : χ] = min(m, R) for every label and orbit of every two-row ν and every (a, 1, 1), n ≤ 10 | holds in every case |
| G1 | the conjecture at the frontier: [H^ξ : χ] = min(m, R) for every label and orbit of every other ν with n ≤ 10 | holds in every case |
| G2 | the upper bound [H^ξ : χ] ≤ R, every ν with n ≤ 10 | holds in every case |

**On G1.** It is a genuine test. Where several long columns meet, routes multiply through Littlewood–Richardson coefficients and
plethysm, and their images could overlap below min(m, R). If G1 fails, the pattern of failures is the finding.

**Reads (not predicted).**
- Where G1 fails: in which ν, which labels, the size of m and R, and whether the shortfall is systematic.
- G1 split by kind of ν:
  - hooks (a, 1^{c−1}), with one long column;
  - ν with long columns of distinct lengths;
  - ν with repeated long columns.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
