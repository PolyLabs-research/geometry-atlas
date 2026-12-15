# Type D, stage 22: the remainder for hooks, every orbit. Predictions

2026-12-15. Michael: "lets get started on the remainer".

**Where things stand.**
- Stage 19's rule held on every orbit with n ≤ 11, but proofs so far cover only the first block (stage 20).
- The rest of stage 17's remainder, 53% of the 179,348 failures of min(m, R), needs the reflections and the joins.
- Hooks are the first family where all of it can be written down. For ν = (m, 1^r), the orbits not yet proved are those whose
  column of length r + 1 is D-type and whose single boxes are not all D-type. Their vector is v_s = x^{m−1−s} e_1 + e_2, for
  0 ≤ s ≤ m − 2:
  - for s = 0 it is equivalent to e_2, a later block, the reflection case;
  - for s ≥ 1 it has two parts, a join.
- Write (1, s) for this orbit: λ = (s+1, 1^r).

## What is proved on paper (before any code)

All of it rests on Kato's theorem and Achar–Henderson's Theorem 5.2 and Proposition 5.8, as in stage 20. It uses the third note's
Lemma 6.7 (shuffles) and Theorem 6.8 (the first block of hooks). Notation:
- C = 𝔽[x]e_1 and V′ = ⟨e_2, …, e_{r+1}⟩, with x = 0 on V′;
- H̃ = H̃[ · ; q], with q = t², and characteristics are in X (outside) and tY (sign);
- [n, k] is the Gaussian binomial.

**Lemma 1 (the module).** For 0 ≤ s ≤ m − 1, Frob H^{(1,s)} = M_s, where

M_s = Σ_{u=1}^{r} [r−1, u−1] · ( Σ_{k=s+1}^{m−1} (H̃_{(k,1^u)} + (q^{u−1} − 1) H̃_{(k+1,1^{u−1})})[X] · H̃_{(m−k,1^{r−u})}[tY]
      + q^{u−1} H̃_{(s+1,1^{u−1})}[X] · H̃_{(m−s,1^{r−u})}[tY] + H̃_{(m,1^u)}[X] · H̃_{(1^{r−u})}[tY] ).

*Proof.* Write W by Goursat's lemma, as in Theorem 6.8:
- W ∩ C = x^{m−k}C;
- U is the projection of W to V′;
- φ: U → C/x^{m−k}C, with image in the socle.

Then v_s ∈ W exactly when e_2 ∈ U and φ(e_2) ≡ x^{m−1−s}e_1. That residue is 0 for k ≥ s + 1. For k = s it is the socle generator,
and for k < s it is not in the socle, so no W exists. So:
- U ⊇ ⟨e_2⟩, which gives the factor [r−1, u−1];
- φ(e_2) = 0 for k ≥ s+1: q^{u−1} maps, of which one is 0;
- φ(e_2) = the socle generator for k = s: q^{u−1} maps, none of them 0.

The types are those of Theorem 6.8. For s = m − 1, q-Pascal turns M_s into stage 20's Theorem D. ∎

**Lemma 2 (N_2 for hooks).** Let T be a hook bitableau with k ones in T′.
- If k = 0, then N_2 = 0. If k = m, then N_2 = 1.
- If 1 ≤ k ≤ m − 1, then N_2 = 1 exactly when the letter 2 lies in row 2 of T′ or in row 1 of T″. Equivalently, the 2 stands left of
  T′'s last 1 or right of T″'s last 1 in w(T).

*Proof.* σ_1 sees m ones and one 2.
- If a 1 stands right of the 2, the 2 brackets with the first such 1, and that 1 is the only 1 to survive.
- If not, every letter is free, and the leftmost 1 becomes the only 1. ∎

**Lemma 3 (the copies of (1, s)).** For a hook, L(T) = (max(N_1, N_2), max([N_1 = m], N_2)^r). With Lemma 2:
- L(T) ⊇ (s+1, 1^r) exactly when N_1 ≥ s + 1 and N_2 = 1;
- for s = 0, exactly when N_2 = 1.

**Lemma 4 (the smallest single letter).** Take tableaux of shape γ with j ones and b single letters d_1 < ⋯ < d_b. Weight each by
q^{comaj} of the word of positions of d_1, …, d_b in its reading word, and sum. Then:
- F(j, b), the sum over all such tableaux, is h_j H̃_{(1^b)} (Gessel, as in Theorem 6.8);
- F^{(1)}(j, b), the part with d_1 in row 1, right after the ones, is H̃_{(j+1,1^{b−1})};
- F^{(2)}(j, b), the part with d_1 in row 2, below a one, is F − F^{(1)}.

*Proof of F^{(1)}.* Turn d_1 into a 1. The result has content (j+1, 1^{b−1}), and its rightmost 1 sits in d_1's cell. So its cocharge
is the comaj of the same word. ∎

**Theorem 5 (every orbit of every hook).** The conjecture holds at every orbit (1, s). With stage 20, it therefore holds at every orbit
of every hook.

*Proof.*
- **The pieces.** For 1 ≤ k ≤ m − 1, let Ψ_k be the copies with N_1 = k and N_2 = 1. By Lemma 3 the copies of (1, s) are
  Σ_{k ≥ s+1} Ψ_k, where Ψ_m is all copies with N_1 = m.
- **One shuffle.** The anchor is T″'s last 1, so the cocharge is comaj of a shuffle W of x (the letters of T′) and y (the anchor and
  the letters of T″), beginning with y. Removing W's first letter (Lemma 6.7's recursion):
  - **Case A** (2 in row 2 of T′). The second letter comes from x, which costs q^r. This gives
    A_k = Σ_a q^r [r−1, a−1] F^{(2)}(k, a)[X] F(m−k, r−a)[tY].
  - **Case B** (2 in row 1 of T″). The second letter is y_2 and is not a descent. This gives
    B_k = Σ_a q^a [r−1, a] F(k, a)[X] F^{(1)}(m−k, r−a)[tY].
- **The algebra.** Write X_1 = h_k H̃_{(1^a)}, X_2 = H̃_{(k+1,1^{a−1})} and X_3 = H̃_{(k,1^a)}, and Y_1, Y_2, Y_3 for m − k and r − a.
  - The Pieri identity of Theorem 6.8 gives q^a X_1 = X_3 + (q^a − 1) X_2, and the same for Y.
  - Hence A_k + B_k − (M_{k−1} − M_k) = Σ_a (X_3 − X_2) Y_2 · ([r−1, a−1](q^{r−a} − 1) − [r−1, a](q^a − 1)).
  - That is 0, by the ratio of consecutive Gaussian binomials.
- **Summing.** Ψ_m = M_{m−1} (the top). Summing over k ≥ s + 1 telescopes to M_s. ∎

**Proposition 6 (the exchange for hooks).** For every hook bitableau, W1 and W2 of stage 21 hold.
- **W1.** N_2(T*) = 1 − N_2(T) follows from Lemma 2: the anchors trade places. With the constraints of Lemma 2, the formula of Lemma 3
  then gives L(T*) = ν − L(T).
- **W2.** For words with a single standard subword, moving w(T′) behind w(T″) changes charge by a telescoping sum over the letters
  2, …, r+1, plus the anchors' terms. This gives charge(w(T′)w(T″)) − charge(w(T″)w(T′)) as:
  - r·N_2 − a, for 1 ≤ N_1 ≤ m − 1;
  - r − a, for N_1 = m;
  - −a, for N_1 = 0.

  Here a is the number of single letters in T′. In each case this is |L(T)| − |α|. ∎

**Corollary 7.** For every hook, stage 14's duality of the graded pieces holds (with Theorem 5 and Proposition 6).

## The look (before registration)

- Lemma 1's formula against the exotic rows: 156 of 156 orbits (1, s) of hooks with n ≤ 10.
- Lemma 2: 154,560 of 154,560 hook bitableaux with n ≤ 9.

## Checks (registered before any further run)

| | Check | Prediction |
|---|---|---|
| H1 | Lemma 1 against the exotic rows: every orbit (1, s) of every hook with n = 11 (complete table of stage 20) | every case |
| H2 | Lemma 2, every hook bitableau with 10 ≤ n ≤ 11 | every copy |
| H3 | Lemma 4: F, F^{(1)} and F^{(2)}, enumerated, for j + b ≤ 10 | every case |
| H4 | Theorem 5's steps, every hook with n ≤ 11: Ψ_k from the bitableaux equals A_k + B_k from Lemma 4, and equals M_{k−1} − M_k | every case |
| H5 | Proposition 6's charge differences, every hook bitableau with n ≤ 11 | every copy |

**Reads (not predicted).** How much of stage 17's remainder Theorem 5 and stage 20 now cover:
- every hook failure, 47,710 of 179,348 with n ≤ 10;
- which leaves the shapes with two or more long columns, 131,638.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
