# Type D, stage 23: two long columns, the first block, and the top orbit of every shape. Predictions

2026-12-15. Michael: "two columns sounds tough, think you've got it in you to carry on".

**Where things stand.**
- Stage 22 proved the conjecture at every orbit of every hook. The rest of stage 17's remainder, 131,638 failures of min(m, R) with
  n ≤ 10, sits at shapes with two or more long columns. The 43 shapes with exactly two long columns, ν = (m, 2^b, 1^c), carry
  101,602 of these failures.
- For every ν, stage 20 reduced the graded top orbit (ν; ∅) to the type-A identity (E) (third note, Theorem 6.5 and Corollary 6.6).
  (E) was checked to n = 12 but not proved beyond hooks.
- For hooks the first block was proved with a shuffle lemma that uses a single standard subword. Two long columns give two
  subwords, so this stage takes a different route.

## What is proved on paper (before any code)

Notation:
- m = ν_1 and ν̂ = (ν_2, ν_3, …); C = 𝔽[x]e_1 and V′ = ⊕_{i≥2} 𝔽[x]e_i;
- H̃ = H̃[ · ; q] with q = t²; characteristics are in X (outside) and tY (sign);
- for a bitableau, cc(T) = n(ν) − charge(w(T′)w(T″)) and deg T = |β| + 2 cc(T);
- for a word u in letters ≥ 2, û is u with every letter lowered by one;
- 𝔅_k is Bernstein's operator, 𝔅_k s_μ = s_{(k,μ)}, straightened (Macdonald I.5, Ex. 29);
- stratum_k(ν) is the part of the first block with exactly k ones in T′ (rule), or with dim(W ∩ C) = k (module). So
  H^{ξ^{(1,d)}} = Σ_{k ≥ m−d} stratum_k on both sides (stage 20, Lemma B), and Σ_k stratum_k is the bottom, H̃_ν[X + tY], on both
  sides.

**Lemma 1 (two charge moves).** Let w be a word whose content is a partition.
- (a) (Lascoux–Schützenberger, cyclage.) If x ≠ 1, then charge(u x) = charge(x u) + 1.
- (b) (A prefix of 1s.) If u has no 1s and û has partition content with first part ≤ m, then charge(1^m u) = charge(û) + |u|.

*Proof of (b).* Each standard subword of 1^m u takes a 1 from the prefix, and then, scanning leftward cyclically, the same letters
as the corresponding standard subword of û. The first step wraps around, so each of these letters gains exactly one in index. The
spare 1s form subwords of charge 0. ∎

*Consequence (the top statistic).* Take any row R and any tableau L in letters ≥ 2, and any word v in letters ≥ 2. Then

  cc(w(L) 1^m R v) = cc((R v w(L))^) + |L|.

To see it, move w(L) from the front to the back (Lemma 1a, |L| times), then apply Lemma 1b. When (1^m R; L) is a tableau T′ and v =
w(T″), this is the cocharge of the top copy (T′; T″).

**Lemma 2 (Jing's operator on Schur functions).** Put 𝔍_m := Σ_{a≥0} q^{deg − a} 𝔅_{m+a} h_a^⊥, where deg is the degree of the
argument. Then:
- (a) 𝔍_m s_γ = Σ_{γ/γ̃ horizontal strip} q^{|γ̃|} s_{(m + |γ/γ̃|, γ̃)}, by Pieri;
- (b) 𝔍_m = Σ_{i≥0} q^{deg − i} h_{m+i} h_i[(1−q)X]^⊥, which is Jing's vertex operator in the normalisation of H̃. To see it,
  expand 𝔅_k = Σ_j (−1)^j h_{k+j} e_j^⊥ and h_i[(1−q)X] = Σ_{a+j=i} (−q)^j h_a e_j.

The proof below uses only (a). Jing's theorem in this normalisation then comes out as Corollary 7.

**Lemma 3 (strips that cover the first columns).** For every partition λ and every 0 ≤ M ≤ λ_1,

  Σ_{μ : λ/μ a horizontal strip with a cell in each of the columns 1, …, M} s_{(|λ/μ|, μ)} = s_λ.

*Proof.*
- **M = 0.** The sum is Σ_k 𝔅_k h_k^⊥ s_λ. Expanding 𝔅_k gives Σ_n h_n (Σ_{i+k=n} (−1)^i e_i h_k)^⊥ = 1.
- **The terms of s_ν.** By straightening, s_{(K,μ)} = ±s_ν exactly when μ = μ^{(j)}(ν) := (ν_1+1, …, ν_j+1, ν_{j+2}, ν_{j+3}, …)
  and K = ν_{j+1} − j, and then the sign is (−1)^j. So the coefficient of s_ν is Σ (−1)^j over the j with μ^{(j)}(ν) in the range
  of the sum.
- **At most two j.** Let J(ν) be the set of j for which λ/μ^{(j)}(ν) is a horizontal strip. By interlacing, j ∈ J(ν) exactly when
  λ_{i+1} − 1 ≤ ν_i ≤ λ_i − 1 for i ≤ j, and λ_i ≤ ν_i ≤ λ_{i−1} for i ≥ j + 2. The two conditions exclude each other row by row,
  so J(ν) ⊆ {a − 1, a}, where a is the length of the initial run of the first condition. The case M = 0 then forces J(ν) to be
  empty or a pair, except that J(λ) = {0}, with μ^{(0)}(λ) = (λ_2, λ_3, …), which covers every column.
- **A pair is in or out together.** μ^{(a−1)} and μ^{(a)} differ only in row a, in the columns ν_{a+1} + 1, …, ν_a + 1.
  - If ν_{a+1} + 1 > M, they cover the columns 1, …, M alike.
  - If ν_{a+1} + 1 ≤ M, then μ^{(a)} misses the column ν_{a+1} + 1. For μ^{(a−1)} to cover the columns 1, …, ν_{a+1}, those cells
    would have to come from the rows below a, whose strip cells lie in the columns 1, …, λ_{a+1} ≤ ν_{a+1}. That forces
    ν_{a+1} = λ_{a+1} and Σ_{i>a} ν_i = Σ_{i>a} λ_i, hence Σ_{i≤a} ν_i = Σ_{i≤a} λ_i, which contradicts ν_i ≤ λ_i − 1 for i ≤ a.
    So neither covers. ∎

**Lemma 4 (where the zeros go).** Add a letter 0 below 1. Let S be a tableau of shape γ in letters ≥ 1. For a horizontal strip
γ/μ, let (L, R) be its Pieri pair: L of shape μ, R a row, L·R = S. Let C be the set of columns of γ/μ, with d of them ≤ m.

Then L·0^m·R has shape λ, where:
- λ′_c = μ′_c + 1 for c ≤ m;
- for c > m, λ′_c = μ′_c + 1 when c lies in C or is one of the first d columns > m outside C, and λ′_c = μ′_c otherwise.

Consequently λ/γ is a horizontal m-strip. For fixed λ, the μ that give λ are exactly those for which λ/μ is a horizontal strip with
a cell in each of the columns 1, …, M, where M is the largest column of λ/γ.

*Proof.*
- **λ depends only on (γ, μ, m).** The crystal operators e_i, f_i (i ≥ 1) leave 0 alone and commute with insertion. They act on the
  pair (L, R) without changing its shapes, and B(γ) is connected.
- **Take S = Y_γ,** the tableau whose row i is filled with i. Then R = 1^k, and row i of L is i^{μ_i − D_i}(i+1)^{D_i}, where D_i
  is the number of cells of γ/μ below row i.
- **Inserting 0^m** pushes the first m columns of L down by one.
- **The 1s.** They never enter the first m columns. On the columns > m they act as on a tableau of the same kind, with D_i replaced
  by min(D_i, μ_i − m). Following where the appended cells land: the cells of γ/μ in columns ≤ m are absorbed by the zeros, and as
  many cells are added in the first gaps above m, in the order of the rows from the bottom up.
- **The last sentence** follows from the rule in both directions: the columns in (m, M] are exactly the strip's columns > m
  together with the relocated ones. ∎

**Proposition 5 (the zeros' identity).** Let P be a tableau with exactly m zeros. Then

  Σ_{(L, R) : L·0^m·R = P} s_{(m + |R|, sh L)} = s_{sh P},

summed over tableaux L and rows R in letters ≥ 1. Exactly one of these pairs makes (0^m R; L) a tableau: R is the rest of P's first
row and L is its lower rows.

*Proof.* Let S be the rectification of P without its zeros, and λ = sh P. The pairs are the Pieri pairs of S whose μ gives λ in
Lemma 4, that is, the μ with λ/μ a horizontal strip covering the columns 1, …, M. Since m + |R| = |λ/μ|, Lemma 3 gives the sum. ∎

**Theorem 6 (the top orbit, every ν).** Identity (E) holds for every ν. So the conjecture holds at the top orbit (ν; ∅) of every
shape, in every degree.

*Proof.*
- **The rule side** is a sum over the triples (R, T″, L) with (1^m R; L) a tableau. The weight is q^{cc} s_{(m+|R|, sh L)}[X]
  s_{sh T″}[tY], with cc = cc(w(L) 1^m R w(T″)).
- **Fix T″** and take every pair (R, L), whether or not it is a tableau. Group the pairs by the plactic class of w(L) 1^m R. The
  cocharge depends only on that class, and Proposition 5 (with the letter 0 read as 1) says each class adds up to its one genuine
  term. So the sum over genuine pairs equals the sum over all pairs, straightened.
- **Swap the last two factors.** Over all pairs, choose any bijection (T″, L) ↦ (L̃, S″) between pairs of tableaux of the same two
  shapes with T″·L = L̃·S″. Such a bijection exists because the Littlewood–Richardson coefficients are symmetric. The cocharge is
  unchanged, since R·T″·L = R·L̃·S″.
- **Group by S′ = R·L̃.** By Lemma 2(a) and the Pieri rule for a row on the left, the inner sum is 𝔍_m s_{sh S′}. So the rule side is
  Σ_{(S′,S″)} q^{cc(S′S″)} 𝔍_m s_{sh S′}[X] s_{sh S″}[tY] = 𝔍^X_m H̃_{ν̂}[X + tY], by the bottom identity for ν̂.
- **The module side,** by the note's Theorem 6.5, is Σ g^{ν̂}_{θψ} H̃_{(m,θ)}[X] H̃_ψ[tY]. This equals 𝔍^X_m H̃_{ν̂}[X + tY], by
  Corollary 7 and the Hall coproduct Σ g^{ν̂}_{θψ} H̃_θ[X] H̃_ψ[Y] = H̃_{ν̂}[X + Y] (Macdonald III). ∎

**Corollary 7 (Jing's theorem, recovered).** For m ≥ θ_1, 𝔍_m H̃_θ = H̃_{(m,θ)}.

*Proof.* Run the proof of Theorem 6 with T″ empty. The genuine pairs are then the tableaux of content (m, θ). ∎

**Lemma 8 (averaging over extensions).** Let C_k = x^{m−k}C and C̄ = C/C_k. Let U be killed by x^{m−k}. For ψ ∈ Hom(U, C̄), put
E_ψ = C ×_{C̄} U. Then

  Σ_ψ H̃_{E_ψ} = |Hom(U, C̄)| · h_k H̃_U.

*Proof.*
- **Equal fibres.** The connecting map ψ ↦ [E_ψ] ∈ Ext¹(U, C_k) is onto, with fibres of equal size, by a dimension count.
- **Riedtmann's formula** counts the classes whose middle term has type λ: G^λ_{U,(k)} |Hom(U, C_k)| a_U a_{(k)} / a_λ. Here
  |Hom(U, C_k)| = |Ext¹(U, C_k)|.
- **Green duality.** G^λ_{U,(k)} a_U a_{(k)} / a_λ is the coefficient of H̃_λ in h_k H̃_U. This uses Macdonald III:
  G = q^{n(λ)−n(μ)−n(ν)} f^λ_{μν}(q^{−1}), a_λ = q^{|λ|+2n(λ)} b_λ(q^{−1}), and Q′_μ Q′_ν = Σ (b_μ b_ν / b_λ) f^λ_{μν} Q′_λ. ∎

**Lemma 9 (the low strata).** For 1 ≤ k ≤ ν_1 − ν_2, on both sides

  stratum_k(ν) = h_k[X] · stratum_0(ν^{(k)}),  where ν^{(k)} = (ν_1 − k, ν_2, ν_3, …).

- **Module.** By Goursat, W ↔ (U ⊆ V′, ψ ∈ Hom(U, C̄)) with W ≅ E_ψ. Since C̄ is injective over 𝔽[x]/x^{m−k} and ν_2 ≤ m − k,
  ψ extends to V′, so V/W ≅ C̄ ⊕ V′/U. stratum_0(ν^{(k)}) has the same description with W ≅ U. Lemma 8 finishes.
- **Rule.** T″ holds m − k ≥ ν_2 ones. The ν_2 standard subwords that need a 1 take them from T″, so T′'s ones are dead: each is a
  subword of charge 0. Removing them leaves the charge unchanged, and so does rectifying T′ without its ones. Pairs of a skew
  tableau of shape α/(k) and its rectification give Σ_α c^α_{(k),γ} s_α = h_k s_γ. And n(ν^{(k)}) = n(ν). ∎

**Lemma 10 (stratum 0 is the top, exchanged).** stratum_0(ν) is top(ν) with α and β exchanged and every degree raised by n, on
both sides.
- **Module.** Goursat with k = 0 gives W ≅ U and V/W ≅ C ⊕ V′/U, with |Hom(U, C)| = q^{|U|}; then Hall symmetry
  g^{ν̂}_{θψ} = g^{ν̂}_{ψθ}.
- **Rule.** T ↦ T* = (T″; T′) maps top copies onto stratum-0 copies. Since T″ has no 1s, Lemma 1(a) gives
  charge(w(T′)w(T″)) = charge(w(T″)w(T′)) + |β|, so deg T* = deg T + n. ∎

**Theorem 11 (the first block).** For every ν, the conjecture holds in every degree at the first-block orbits ξ^{(1,d)} with d = 0
and with d ≥ ν_2 − 1. In particular, for every ν with ν_2 ≤ 2 it holds on the whole first block: hooks, and every shape with two
long columns.

*Proof.* H^{ξ^{(1,d)}} = bottom − Σ_{k < m−d} stratum_k. If d ≥ ν_2 − 1, every such k is 0 or low (k ≤ m − ν_2). Lemmas 9 and 10
and Theorem 6, for ν and for every ν^{(k)}, give these strata on both sides. The case d = 0 is Theorem 6. ∎

**What stays open.**
- The first block for ν_2 ≥ 3 at 1 ≤ d ≤ ν_2 − 2, which needs the single high strata.
- For two long columns, the later blocks and the joins: the heads at block 2 (when m > 2) and at block b + 2 (when c > 0).

## The look (before registration)

Scripts in /tmp/directions/s23 (look_*.py), which are not part of the record:
- **Lemma 9 and Lemma 10, module side, against the exotic rows with n ≤ 10:** 249 of 249 low strata and 135 of 135 bottom strata
  held.
- **Lemma 1:** cyclage held on 9,892 of 9,892 words of partition content of length ≤ 7. The prefix lemma held on 5,727 of 5,727.
- **Lemma 3:** held for 675 of 675 pairs (λ, M) with |λ| ≤ 10.
- **Lemma 4, independence of S:** 456 keys (γ, μ, m) with |γ| ≤ 6, with no dependence on S. The rule with S = Y_γ held on 4,398 of
  4,398 cases with |γ| ≤ 9 and m ≤ 5.
- **Proposition 5:** held on 17,497 of 17,497 classes: contents of size ≤ 6 on ≤ 4 letters, 0 ≤ m ≤ 4.
- **Theorem 6's middle step,** the genuine pairs against all pairs for each fixed T″: held for every T″ of 15 shapes ν̂ with
  |ν̂| ≤ 6, at every m from ν̂_1 to |ν̂|. For 11 shapes ν̂ with |ν̂| ≤ 6, the invalid pairs also cancel in groups with equal
  cocharge vectors over all T″.
- **Corollary 7:** held for 132 of 132 cases with |θ| ≤ 7.
- **Lemma 8 over 𝔽_2 and 𝔽_3:** held for 142 of 142 cases with |U| ≤ 4 and m ≤ 5.
- **Lemma 9 and Lemma 10, rule side, n ≤ 8:** 119 of 119 and 65 of 65 held.
- **A first guess that failed.** "L is zero-free exactly when λ/μ covers the columns 1, …, m" failed on 21,573 of 303,382 pairs.
  The right bound is M, the largest column of λ/γ, not m. That is Lemma 4 as stated.

## Checks (registered before any further run)

| | Check | Prediction |
|---|---|---|
| S1 | Lemma 1(a) on every word of partition content of length 8; Lemma 1(b) on every u with |u| = 7 and ν̂_1 ≤ m ≤ ν̂_1 + 2 | every case |
| S2 | Lemma 2(a) = (b) as operators on s_γ, |γ| ≤ 7 and m ≤ 4; Corollary 7 for |θ| = 8 and 9 and θ_1 ≤ m ≤ θ_1 + 2 | every case |
| S3 | Lemma 3 for 11 ≤ |λ| ≤ 14 and every 0 ≤ M ≤ λ_1 | every case |
| S4 | Lemma 4: the rule with S = Y_γ for |γ| = 10 and 11 and m ≤ 6; independence of S over every S of shape γ with |γ| = 7, entries ≤ 4, m ≤ 4 | every case |
| S5 | Proposition 5 for every tableau P whose letters ≥ 1 have content c of size 7, c a composition into at most 5 positive parts each ≤ 3, and 0 ≤ m ≤ 4 | every class |
| S6 | Theorem 6's middle step (genuine pairs = all pairs) for every ν̂ ⊢ 6 and ⊢ 7, every m from ν̂_1 to |ν̂| and every T″ | every case |
| S7 | Theorem 6 itself, (E): rule-side top copies against 𝔍^X_m H̃_{ν̂}[X + tY] (H̃_{ν̂}[X + tY] from the bottom exotic rows), every ν ⊢ 13 with two long columns | every case |
| S8 | Lemma 8 over 𝔽_2 and 𝔽_3 with |U| = 5 and m ≤ 7, and over 𝔽_5 with |U| ≤ 3 and m ≤ 5 | every case |
| S9 | Lemmas 9 and 10, module side, against the complete n = 11 exotic table | every stratum |
| S10 | Lemmas 9 and 10, rule side, by enumeration of all bitableaux with n = 9 and 10 | every stratum |
| S11 | Theorem 11's closed formula (bottom − Σ_{k<m−d} strata, built from 𝔍 and h_k) against the exotic rows, every orbit ξ^{(1,d)} with d = 0 or d ≥ ν_2 − 1, every ν with n ≤ 11 | every orbit |

**Reads (not predicted).** How much of stage 17's remainder is now explained by theorem, split by kind:
- the first block of two long columns;
- the first-block orbits d = 0 and d ≥ ν_2 − 1 of shapes with ν_2 ≥ 3;
- what is left.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
