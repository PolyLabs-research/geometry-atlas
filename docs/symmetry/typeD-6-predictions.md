# Type D, stage 6: the lattice law for Shoji's modules. Predictions

2026-12-15. Michael: "Great job, continue to push". Stage 5 (docs/symmetry/typeD-5-report.md) found H^ξ ∩ H^η = H^{ξ∨η} for the
42 pairs of tied maximizers of half orbits. Here the same law is tested on all of Ξ(ν), as a statement about Shoji's modules alone,
with no half orbit in it. Written before any code for this step was run.

## The statements

**The lattice.** Fix ν ⊢ n.
- Ξ(ν) is the set of ξ = (λ′; μ′) with λ′ + μ′ = ν part by part (aligned with ν).
- It is ordered by λ′ part by part. This makes it a distributive lattice:
  - the join ξ ∨ η takes the larger λ′ in each part, the meet ξ ∧ η the smaller;
  - the bottom is (∅; ν), the top (ν; ∅).
- On Ξ(ν), b(ξ) = 2n(ν) + |μ′| (stage 4), so b falls as ξ rises.

**The spaces.** H^ξ = D(V^ξ) ⊂ ℂ[x] is the space of harmonics of Shoji's module R^ξ = ℂ[x]/Ann(V^ξ).

**K1 (order).** H^η ⊆ H^ξ if and only if ξ ≤ η. Going up Ξ(ν), the modules become quotients: R^η is a quotient of R^ξ when ξ ≤ η.

**K2 (intersections are joins).** H^ξ ∩ H^η = H^{ξ∨η} for all ξ, η ∈ Ξ(ν).

**K3 (inclusion–exclusion).** For every antichain S ⊆ Ξ(ν), in every piece (k, e):

dim Σ_{ξ∈S} H^ξ = Σ_{∅≠T⊆S} (−1)^{|T|−1} dim H^{∨T}.

**Together.** ξ ↦ H^ξ is an order-reversing embedding of Ξ(ν) that turns joins into intersections, and sums of the H^ξ obey
inclusion–exclusion over joins. That is stage 5's join rule for any set of orbits of one Jordan type, not only for the maximizers of a
half orbit.

**Where the content is.** Given K1:
- K2 is automatic for comparable pairs.
- K3 is automatic for any set containing a comparable pair. This follows from the modular law.
So K2 is checked on incomparable pairs and K3 on antichains.

## Checks

| | Check | Prediction |
|---|---|---|
| K1 | for every ordered pair (ξ, η) of distinct orbits, f_η ∈ H^ξ exactly when ξ < η: 11,248 tests (4,816 comparable pairs, both ways, and 808 incomparable pairs, both ways) | holds in all 11,248 |
| K2 | dim(H^ξ + H^η) = dim H^ξ + dim H^η − dim H^{ξ∨η} in every piece, for the 808 incomparable pairs | holds for all 808 |
| K3 | inclusion–exclusion in every piece, for the 182 antichains of size three or more (175 of size three, 7 of size four) | holds for all 182 |

**Domain.** Every ν ⊢ n with 2 ≤ n ≤ 11 and |Y| = n!/Π ν_i! ≤ 840: 81 ν and 849 orbits, both odd and even n.
- The bound comes from the bottom (∅; ν). Its module is the whole type-B orbit ring, of dimension 2^n |Y|.
- The pairs of tied maximizers from stage 5 whose ν lies in this domain are among the 808. So K2 has seen part of its domain before;
  K1 and K3 have not.

## How it is computed

**The closures.** As in stages 4 and 5: in the reduced form, exactly modulo 2^26 − 5 and 2^26 − 27, starting from each root product
f_ξ.

**K1** is tested by membership. H^ξ is closed under derivatives and under W, so H^η ⊆ H^ξ exactly when f_η ∈ H^ξ.

**K2 and K3** are tested by ranks of stacked bases, piece by piece.
- When every f_ξ lies in H^{(∅;ν)}, which is part of K1, each basis is written in the coordinates of H^{(∅;ν)}'s basis. The ranks are
  the same, with fewer columns.
- Otherwise the full vectors are used.

## Read, not predicted

- **R1.** The graded pieces G_ξ = H^ξ / Σ_{η covers ξ} H^η: their dimensions, and any pattern in them.
- **R2.** Wherever a check fails, the pieces and dimensions where it fails.

## Amendments

Allowed only before the first full run, and recorded here with their reason.
