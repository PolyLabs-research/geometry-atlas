# Two structural oddities of the ladder: report

2026-12-14. Michael chose four directions in order; this is the third.

**Records**
- Predictions: docs/symmetry/oddities-predictions.md, commit 62df383, before any code for this step ran.
- Script: scripts/oddities_data.py, 3 seconds. Data: data/symmetry/oddities.json and oddities_run.log.
- Read after the verdicts:
  - scripts/oddities_followup.py and data/symmetry/oddities_followup.json, for the counting test;
  - scripts/oddities_pairs.py and data/symmetry/oddities_pairs.log, for the commutators and pairwise intersections.

## Result: 1 of 3 held, and the hypothesis is refuted

| | Check | Result |
|---|---|---|
| Q0 | control: automorphism groups of four known graphs | held: 24-cell 1,152; 600-cell 14,400; truncated icosahedron 120; omnitruncated 24-cell (edges coloured) 1,152 |
| Q1 | F4:1010 has automorphisms beyond W(F4) | **failed**: exactly 1,152, the stabilizer of a corner is W_J (order 4) |
| Q2 | E6:110010 has automorphisms beyond W(E6) | **failed**: exactly 51,840, the stabilizer of a corner is W_J (order 24) |

No hidden symmetry explains either oddity. The automorphisms were counted by colour refinement and backtracking. The search was
complete (7 and 41 nodes), and every control came out right.

## What the oddities are made of (read)

**Each edge kind is a copy of one face.** The kind-i edges form disjoint copies of a face polytope, the polytope of W_{J∪{i}}
ringed at i. So each kind-i Laplacian has only that face's few eigenvalues:

| shape | kind | face | eigenvalues |
|---|---|---|---|
| F4:1010 | 1 | triangle | 0, 3 |
| F4:1010 | 3 | cuboctahedron | 0, 2, 4, 6 |
| E6:110010 | 1 | segment | 0, 2 |
| E6:110010 | 2 | 16-cell (D4 ringed at a leg) | 0, 6, 8 |
| E6:110010 | 5 | 4-simplex | 0, 5 |

**The oddities are joint eigenspaces of these operators.**
- F4:1010's degenerate space is the joint eigenspace L₁ = 3, L₃ = 6, of dimension 46. On it every weighting acts as 3c₁ + 6c₃,
  so the degeneracy cannot split.
- E6:110010's odd vibration is one copy of an 81-dimensional representation with L₁ = 0, L₂ = 6, L₅ = 5.

**Counting forces some joint eigenspaces.** Take a representation occurring m times. Each eigenspace E_i(λ) cuts its
m-dimensional multiplicity space in a subspace of dimension d_i. So k of them must meet in dimension at least
d₁ + … + d_k − (k − 1)m. The follow-up computed every d_i and every actual intersection:

| piece of the joint space | copies m | d (kind 1, kind 3 or 2, kind 5) | forced dimension | actual |
|---|---|---|---|---|
| F4:1010, ρ16 | 4 | 3, 2 | 1 | 1 |
| F4:1010, ρ9′ | 4 | 3, 2 | 1 | 1 |
| F4:1010, ρ4 | 1 | 1, 1 | 1 | 1 |
| F4:1010, ρ9 | 5 | 3, 2 | 0 | **1** |
| F4:1010, ρ8 | 4 | 3, 1 | 0 | **1** |
| E6:110010, ρ81 | 5 | 2, 3, 4 | −1 | **1** |

- In F4:1010, 29 of the 46 dimensions are forced by counting (ρ16, ρ9′ and ρ4). The other 17 (ρ9 and ρ8) are not.
- In E6:110010, L₁ and L₅ commute exactly (their faces do not interact; the commutator is 0). That puts both copies of E₁(0) inside
  E₅(5), but it still leaves a coincidence. Inside ρ81's 5-dimensional multiplicity space:
  - E₁(0) is 2-dimensional;
  - E₂(6) is 3-dimensional;
  - they meet in a line, where general position gives nothing.
- The same counting does force a joint copy of a 90-dimensional representation (three copies, bound 1). That is a joint
  eigenspace stage 5 had not singled out.

## What it means

The oddities are not symmetries. They are coincidences in the algebra of W's action on the corners (its Hecke algebra), made
likely by two things:
- each edge kind contributes only a face's few eigenvalues;
- small multiplicity spaces.

Counting explains part of the F4 degeneracy. The rest of it, and the E6 vibration, remain open as exact coincidences of
subspaces:
- E₁(0) ∩ E₂(6) ≠ 0 in ρ81's multiplicity space;
- the (3, 6) joint copies of ρ9 and ρ8.

An explanation would have to come from how the induced modules of neighbouring faces sit inside the corners' functions. For
example, E₁(0) is the pull-back of the functions on E6:010010, the polytope with ring 1 removed.

## Reproduce

    OMP_NUM_THREADS=2 uv run python scripts/oddities_data.py        # 3 seconds
    OMP_NUM_THREADS=2 uv run python scripts/oddities_followup.py    # about 10 seconds
