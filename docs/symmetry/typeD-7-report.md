# Type D, stage 7: a proof of the order law. Report

2026-12-15. Michael: "Great job, continue to push". Predictions: docs/symmetry/typeD-7-predictions.md (commit fd92310).

**Records:**
- scripts/typeD_stage7.py: exact integer arithmetic on sparse polynomials;
- data/symmetry/typeD7.json and typeD7_run.log.

## Result: the checks held, and the theorem is proved

| | Check | Prediction | Result |
|---|---|---|---|
| C1 | every cover of Ξ(ν) is a unit raise of one block, with the column lengths of T1, ν ⊢ n ≤ 16 | holds for every cover | **held**: 25,418 covers |
| C2 | the local identity, 1 ≤ i ≤ j ≤ 6 | holds for all 21, with \|c\| = (i−1)!(j−i+1)! Π_{t=i−1}^{j−1}(2t+1) | **held**: 21 of 21, c exact |
| C3 | the step on the real root products, every cover, ν ⊢ n ≤ 6 | holds for every cover | **held**: 122 of 122 |
| C4 | (read) the ν of stage 6's domain whose Ξ(ν) is a chain | (read) | 33 of 81 |

**Theorem (the order law, one direction).** For every n, every ν ⊢ n and all ξ ≤ η in Ξ(ν):
- f_η ∈ H^ξ, so H^η ⊆ H^ξ and Shoji's module R^η is a quotient of R^ξ;
- in particular H^{ξ∨η} ⊆ H^ξ ∩ H^η.

The proof uses no orbit, no geometry and no Kato: it is about the root products alone. Its constants are products of factorials and
odd numbers, so it holds over every field of characteristic 0 or larger than 2n − 1, including the primes used in stage 6.

**Corollary (chains).**
- **The statement.** Suppose ν has at most two distinct part sizes, and if two, they differ by one. Then Ξ(ν) is a chain, and the
  whole lattice law of stage 6 holds for ν, for every n:
  - K1: the theorem, with strictness from the top degrees b(ξ) > b(η);
  - K2: for comparable pairs it is K1;
  - K3: there are no antichains.
- **These are exactly the chains.** Two blocks with a gap of 2 or more contain the incomparable pair (2,0), (1,1) (block values of
  λ′). Three blocks contain (2,1,0), (1,1,1).
- **Examples:** (n), (1^n), every rectangle (m^k), and (m+1, m).
- **ν = (n) has an adapted basis.**
  - Here μ′ = (n − a) has n − a columns of length one and λ′ = (a) has a of them, so f_{(a;n−a)} = x_1 ⋯ x_{n−a}.
  - So H^{(a;n−a)} is the span of the squarefree monomials of degree at most n − a, and these monomials form one basis adapted to
    every H^ξ. This is stage 6's reading, now proved for every n.

## The proof

**Notation.**
- y_a = x_a².
- For a set C of coordinates, Δ_D(C) = Π_{a<b in C} (y_a − y_b) and Δ_B(C) = (Π_{a∈C} x_a) Δ_D(C).
- f_ξ is the product of Δ_B over the columns of μ′ and of Δ_D over the columns of λ′, on disjoint sets of coordinates.
- H^ξ is the smallest space that contains f_ξ and is closed under W(B_n) and under derivatives.
- A different choice of coordinates changes f_ξ by an element of W, up to sign, so H^ξ does not depend on it.

**Step 1 (covers).**
- **Block values.** Group the rows of ν into blocks of equal parts, with part sizes p_1 > … > p_m. For ξ ∈ Ξ(ν), both λ′ and
  μ′ = ν − λ′ are partitions. So 0 ≤ λ′_r − λ′_{r+1} ≤ ν_r − ν_{r+1}, and λ′ is constant on each block, with value t_b. Ξ(ν) is the
  set of t with 0 ≤ t_b − t_{b+1} ≤ p_b − p_{b+1} and 0 ≤ t_m ≤ p_m, ordered part by part.
- **A unit step always exists.** Let s < t, and let b be the first index with s_b < t_b.
  - Raising s_b by one keeps the constraint with block b − 1, since s_{b−1} = t_{b−1} ≥ t_b > s_b.
  - It breaks the constraint with block b + 1 only if s_b − s_{b+1} = p_b − p_{b+1}. Then t_{b+1} − s_{b+1} ≥ t_b − s_b > 0, and the
    same holds at b + 1: its upper constraint now has slack p_b − p_{b+1} ≥ 1.
  - Walking down in this way ends at some block whose raise s + e_b stays in Ξ(ν) and below t. At b = m the bound s_m + 1 ≤ t_m ≤ p_m
    holds.
- **So every cover raises λ′ by one on the rows i..j of exactly one block.** C1 checked this on 25,418 covers.
- **The columns.**
  - In μ′, rows i..j drop from q to q − 1. This needs μ′_{j+1} < q, so column q of μ′ is rows 1..j, and it loses its bottom boxes
    i..j.
  - In λ′, rows i..j rise from t to t + 1. This needs λ′_{i−1} > t, so column t + 1 of λ′ is rows 1..i−1, and it gains rows i..j.
  - So the cover moves j − i + 1 coordinates from a Δ_B factor on a column of length j to a Δ_D factor on a column of length i − 1.

**Step 2 (the local identity).**
- **The two polynomials.** Write the column of length j as x_1..x_j and the column of length i − 1 as z_1..z_{i−1}, with w_b = z_b².
  Put:
  - F = Δ_B(x_1..x_j) Δ_D(z_1..z_{i−1});
  - G = Δ_B(x_1..x_{i−1}) Δ_D(z_1..z_{i−1}, x_i..x_j).
- **The derivative.** Since ∂_x (x g(x²)) = (1 + 2y ∂_y) g,

  ∂_{x_i} ⋯ ∂_{x_j} F = (Π_{a<i} x_a) Δ(w) Π_{r=i}^{j} (1 + 2 y_r ∂_{y_r}) Δ(y_1..y_j).

- **The alternation.** Alternate over the j! permutations σ of v = (w_1..w_{i−1}, y_i..y_j). The factor (Π_{a<i} x_a) Δ(y_1..y_{i−1})
  is fixed, so only the rest matters.
  - A monomial in v survives alternation only if its exponents are distinct.
  - The w-exponents of Δ(w) are a permutation of {0, …, i−2}. So the y_i..y_j exponents must be distinct and at least i − 1, which
    needs total degree at least Σ_{t=i−1}^{j−1} t.
  - In Δ(y_1..y_j) = Δ(y_1..y_{i−1}) Π_{a<i≤r} (y_a − y_r) Δ(y_i..y_j), that is the top degree in y_i..y_j. Its part of that degree is
    ± Π_{r≥i} y_r^{i−1} Δ(y_i..y_j). The exponent sets there are exactly {i−1, …, j−1}, on which Π (1 + 2y_r∂_{y_r}) acts by the
    constant Π_{t=i−1}^{j−1}(2t+1).
  - Δ(w) Π_r y_r^{i−1} Δ(y_i..y_j) is the part of the expansion of Δ(v) that gives the exponents {0..i−2} to the w's. Alternating it
    gives (i−1)!(j−i+1)! Δ(v).
- **The result.**

  Σ_σ sgn(σ) σ(∂_{x_i} ⋯ ∂_{x_j} F) = c G, with |c| = (i−1)! (j−i+1)! Π_{t=i−1}^{j−1} (2t+1).

  Each term σ(∂ ⋯ F) lies in D(W·F), the space spanned by derivatives of W-images of F. C2 checked this exactly for all i ≤ j ≤ 6.

**Step 3 (assembling).**
- f_ξ = F·R, where R is the product of the other column factors. R involves other coordinates, so it is untouched by these
  derivatives and permutations.
- So the alternated derivative of f_ξ is c·G·R, and G·R is the root product of η. That η is the cover's target, with the moved
  coordinates in their new column (C3 checked this on all 122 covers with n ≤ 6).
- It lies in H^ξ, so f_η ∈ H^ξ and H^η ⊆ H^ξ.
- By Step 1, any ξ ≤ η are joined by a chain of covers. ∎

## What it means

**What is now proved, for every n:**
- K1's containments (the part 4,816 times seen in stage 6);
- the half H^{ξ∨η} ⊆ H^ξ ∩ H^η of K2;
- the whole lattice law for the ν with chain lattices;
- strictness for comparable pairs, which follows from the top degrees.

**Still open:**
- **K1 for incomparable pairs:** neither of H^ξ, H^η contains the other.
- **K2's dimension statement:** H^ξ ∩ H^η is no bigger than H^{ξ∨η}.
- **K3.**

These would all follow from one basis of H^{(∅;ν)} adapted to every H^ξ. For ν = (n) that basis is the squarefree monomials, by
stage 6's reading, which this stage proves. The next ν to understand are those with two blocks a gap of two apart, such as (3,1) and
(4,2), where the first incomparable pairs occur.

## Update (stage 9, 2026-12-15)

The other direction of K1 is proved too (typeD-9-report.md). At the top y-degree, H^ξ has only Specht constituents (α ⊆ μ′,
γ ⊇ λ′), so f_η ∈ H^ξ forces ξ ≤ η. K1 now holds in full for every n.
