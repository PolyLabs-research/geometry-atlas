# Type D, stage 20: the first block, as far as it can be proved. Predictions

2026-12-15. Michael: "go on 1 2 3". Item 1 of stage 19's next steps: prove the first-block case.

**The case.**
- Stage 19's rule for the first-block orbits ξ^{(1,d)} = (ν − d)⁺, 0 ≤ d ≤ ν_1, needs no reflections. These are the orbits whose
  D-type columns are columns d+1 to ν_1, the shortest ones.
- The copies of H^{ξ^{(1,d)}} are the bitableaux of content ν with at least ν_1 − d ones in the outside tableau. Degrees come from
  the charge of w(T′)w(T″).
- These orbits hold 47% of stage 17's remainder.

## What can be proved (worked out on paper before any code)

All of it rests on:
- Kato's theorem: the exotic rows are ch H^ξ;
- Achar–Henderson's Theorem 5.2 and Proposition 5.8:

  K̃_{(α;β),ξ}(t) = t^{|β|} Σ_{θ,ψ} g^ξ_{θ;ψ}(t²) K̃_{αθ}(t²) K̃_{βψ}(t²),

  where g^ξ_{θ;ψ}(q) counts, over 𝔽_q and for (v, x) in the orbit ξ, the x-stable W ∋ v with x|_W of type θ and x|_{V/W} of type ψ.

Throughout, V = ⊕_i 𝔽[x] e_i, with e_i generating a Jordan block of size ν_i.

**Lemma A (the vector).** v = x^d e_1 lies in the orbit ξ^{(1,d)}.
- Every endomorphism commuting with x sends e_1 to Σ_j p_j(x) e_j, for arbitrary polynomials p_j, because ν_1 ≥ ν_j.
- So E^x v = ⊕_j x^d 𝔽[x] e_j, of type (ν − d)⁺, and V/E^x v has type min(ν, d).
- Achar–Henderson's Corollary 2.9 then places (v, x) in the orbit ((ν − d)⁺; min(ν, d)) = ξ^{(1,d)}. ∎

**Lemma B (a dimension test).** Write C = 𝔽[x] e_1 and V′ = ⊕_{i≥2} 𝔽[x] e_i. For x-stable W, x^d e_1 ∈ W exactly when
dim(W ∩ C) ≥ ν_1 − d.
- W ∩ C is an x-stable subspace of the cyclic module C, so it is x^{ν_1−k} C with k = dim(W ∩ C).
- x^d e_1 lies in it exactly when d ≥ ν_1 − k. ∎

**Theorem C (every first-block orbit, ungraded).** Σ_e [H^{ξ^{(1,d)}} : χ^{(α;β)}]_e is the number of bitableaux of shape (α; β) and
content ν with at least ν_1 − d ones in T′.
- **The torus.** It scales the blocks e_2, …, e_L independently. It fixes v = x^d e_1 and acts on the variety of x-stable W ∋ v of
  given types.
- **Its fixed points.** The blocks are distinct weight spaces, so a fixed W is ⊕_i (W ∩ 𝔽[x]e_i). Each W ∩ 𝔽[x]e_i is the bottom a_i
  of its block, and v ∈ W exactly when a_1 ≥ ν_1 − d (Lemma B).
- **Euler characteristic.** g(q) is a polynomial (Achar–Henderson), so g(1) is the variety's Euler characteristic (Katz). That equals
  the number of fixed points.
- **Counting.** Achar–Henderson's formula at t = 1 gives Σ_a K_{α,a} K_{β,ν−a} over compositions a with a_1 ≥ ν_1 − d. Kostka numbers
  do not depend on the order of the content, so this is the number of bitableaux whose outside tableau holds a_i letters i. ∎

  (This is stage 19's L3 for the first block, now stated as a theorem.)

**Theorem D (the top orbit, graded).** For d = 0:

Frob H^{(ν;∅)} = Σ_{θ̂,ψ} g^{ν̂}_{θ̂;ψ}(t²) H̃_{(ν_1,θ̂)}[X; t²] H̃_ψ[tY; t²],

with ν̂ = (ν_2, ν_3, …) and g^{ν̂} the ordinary Hall polynomials of V′.
- **W splits.** e_1 ∈ W forces W ⊇ C. Since V = C ⊕ V′, the modular law gives W = C ⊕ (W ∩ V′).
- **The types.** x|_W has type (ν_1) ∪ type(W ∩ V′) = (ν_1, θ̂), because θ̂_1 ≤ ν_2 ≤ ν_1, and V/W ≅ V′/(W ∩ V′).
- **A bijection.** Conversely, every x-stable U ⊆ V′ gives a W = C ⊕ U containing e_1. So g^{(ν;∅)}_{θ;ψ} = g^{ν̂}_{θ̂;ψ} when
  θ = (ν_1, θ̂), and 0 otherwise. Achar–Henderson's formula then gives the display. ∎

In words: the top module is the bottom module of ν̂, Σ g^{ν̂} H̃_θ̂[X] H̃_ψ[tY], with every H̃_θ̂[X] replaced by H̃_{(ν_1,θ̂)}[X]. On the
H̃ basis this replacement is Jing's vertex operator, which adds a first row ν_1.

**Corollary E (the graded top case is a type-A identity).** At the top orbit the rule says: the copies are the bitableaux with all
ν_1 ones outside. By Theorem D, this holds for ν exactly when, for every (α; β),

(E)  Σ_{T ∈ SST((α;β),ν), all 1s in T′} s^{cc(T)} = Σ_{θ̂,ψ} g^{ν̂}_{θ̂;ψ}(s) K̃_{α,(ν_1,θ̂)}(s) K̃_{βψ}(s),

with cc(T) = n(ν) − charge(w(T′)w(T″)). Only charge, Hall polynomials and Kostka–Foulkes polynomials appear. For β = ∅, (E) is
Lascoux–Schützenberger's charge theorem. In general it is a two-alphabet form of Jing's theorem: bitableaux with every 1 outside
are counted by the vertex operator applied to the bottom of ν̂.

**What stays open.**
- (E) for all ν, a type-A statement.
- The graded first-block case for 0 < d < ν_1: there, W ∋ v does not split, and the weights g have no closed form.

## Checks

| | Check | Prediction |
|---|---|---|
| P1 | Theorem D's formula equals the exotic row of the top orbit (ν; ∅), every ν with 3 ≤ n ≤ 11 | holds in every case |
| P2 | identity (E), every ν with 3 ≤ n ≤ 12 and every (α; β) | holds in every case |
| P3 | stage 19's whole rule against the complete n = 11 table: every orbit, label and degree | holds in every case |
| P4 | Theorem C at n = 11: every first-block orbit, ungraded | holds in every case |

**Status of each check.**
- **P1** checks the derivation and its conventions. Hall polynomials come from the bottom rows, as solved weights at v = 0.
- **P2** is a test for n = 11 and 12, where it uses only type-A data. For n ≤ 10 it follows from stage 19's L1 and Theorem D.
- **P3** is a further out-of-sample test of stage 19. The n = 11 table (scripts/exotic_rows_modp.jl, allrows, n ≤ 11) was started
  before this registration as a throttled background run. It is data generation, and no row of it has been compared with anything.
- **P4** cross-checks Theorem C.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
