# The ladder, stage 5: the purity puzzle. Predictions

2026-12-14. Michael: "1,2 then 3"; this is option 2. Written before any stage-5 code was run.

## The puzzle

Stage 2 (docs/symmetry/ladder2-report.md, N3) found 89 vibrations, in 49 shapes without ring symmetry, that are purer than
predicted.
- Their representation has two or more copies on the corners, yet each vibration lies wholly in one layer.
- They come in pairs pure at different layers. For example, in B4 with rings 1 and 3 an 8-dimensional representation has copies
  in layers 3 and 5, and its two vibrations (frequencies 6 ∓ √2) sit one in each.

Two structures meet on a representation's copies:
- **the polynomial layers**, which depend on where the corners are (the ring values of the base corner);
- **the Laplacian**, which with unit weights depends only on the graph, and so only on the ringed set, not on the ring values.

Purity means the Laplacian's eigenvectors line up with the layers. Each structure depends on parameters the other ignores, so I
expect the line-up to be a coincidence of the uniform shape (all ring values 1, all edge weights 1).

## What is measured

The 49 shapes and 89 vibrations are those of stage 2. Everything else is stage 2's machinery: the group built from its Coxeter
matrix, characters at class representatives, copy layers from layer characters, energy profiles.

- **(a) Unequal ring values.** The base corner becomes x₀ = Σ_{i∈R} a_i ω_i, with a_i drawn uniformly from [0.6, 1.4] (seed 1;
  seeds 2 and 3 as repeats).
  - The corners are taken in the same coset order as the uniform shape, so the graph and the unit-weight Laplacian are unchanged.
    Edges are carried over from the uniform shape (Fact 2.2: the combinatorics depend only on R).
  - The layers are recomputed on the new corners.
  - Each of the 89 eigenspaces, unchanged, is profiled against the new layers.
- **(b) Unequal edge weights.** The corners stay uniform. Each of the |R| edge orbits gets a weight drawn uniformly from [0.5, 2]
  (seed 1; seeds 2 and 3 as repeats).
  - Edge orbits are told apart by their lengths in (a)'s corners.
  - For each representation with a former pure pair, every eigenspace carrying it is found by characters and profiled against the
    uniform layers.
- A vibration is a **blend** if its energy reaches every copy layer of its representation (each at least 10⁻⁸). It is **pure** if
  all its energy is in one layer.

## Predictions

**P1 (moving the corners mixes them).** Under (a), every one of the 89 vibrations is a blend, for all three seeds.

**P2 (reweighting the edges mixes them).** Under (b), every eigenspace carrying one of the representations involved is a blend,
for all three seeds.

Held if there are no exceptions. Any vibration that stays pure under a perturbation points to structure, not coincidence. It will
be listed with its shape, representation and copy layers.

## Read, not predicted
- Whether the copy layers themselves move when the ring values change (stage 2's late copies came from a special position).
- The size of the mixing: the smallest share of energy on the minor layer.
- Whether purity returns for special non-uniform values (not searched).

## Amendments
Allowed only before the first full run, and recorded here with their reason.
