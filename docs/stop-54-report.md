# Stop 54 report: harmonic analysis on Euclidean spaces

2026-12-12. Predictions: docs/stop-54-predictions.md (commit a963460, before any code). No amendment.
Verdicts: data/fourier/judge.json. Sources: docs/sources.md rows 1085 to 1095.

## Result

5 of 6 held. H3 FAILED and is kept (imprecision 44): the closed form of a polygon's Fourier transform matched quadrature
to 6e-15 on all 16 of stop 1's polygons, and the decay along edge normals had slope -1.004 to -0.996, but I measured the
decay in generic directions from |xi| = 100, which for polygons with many sides is not yet the far range: the 20-gon's slope
was -1.913 against -2 +- 0.05 (the 9-, 16-, 18- and 22-gons were near the edge too). From |xi| = 1,000 to 10,000 every
polygon gives -1.98 to -2.01. I did not amend: I had already seen how a later window would come out.

| | Prediction | Result |
|---|---|---|
| H1 | Poisson summation on 14 lattices and their duals; stop 7's determinants and minimal vectors; E8 shells 240 sigma_3(m) | held (28) |
| H2 | Gauss circle: N(10), N(100), N(1000); the error's RMS grows like r^(1/2) | held (7) |
| H3 | Polygon transforms: closed form = quadrature; decay -1 along edge normals, -2 elsewhere | FAILED (16) |
| H4 | Hermite functions: eigenvalues (-i)^n; (Delta x)(Delta xi) = (2n+1)/(4 pi) | held (11) |
| H5 | Gauss sums for n = 1 to 2,000 by n mod 4 | held (2,000) |
| H6 | Stop 1's polygons approach the disk's transform like n^-2 | held (16) |

What each check is worth. H1 enumerates up to 385,000 lattice points per side and matches Poisson's two sides to 1e-14; the
dual lattices' minimal vectors (A3* 8, E6* 54, E7* 56) equal stop 7's, which came from a different construction. H2's
counts are exact integers; the RMS slope 0.4998 over three decades. H4 to 1.6e-13 and 4e-16. H5 to 7e-15. H6's slope is
-1.885, inside the 0.2 allowed but not on -2: at n = 12 to 24 the approach is still settling.

## What was built (data/fourier/)

- theta (28), gauss_circle (4), polygon_transforms (16), polygon_to_disk (16), hermite (11), gauss_sums (2,000);
  build_log.json holds E8's shells, the circle counts and the fitted slopes.

## The pieces, in plain terms

- Poisson summation: adding up a smooth bump over every point of a lattice equals, after a fixed rescaling, adding up its
  Fourier transform over the dual lattice. Checked on whole-number grids in 1 to 8 dimensions and on the root lattices of
  stop 7. E8 is its own dual, and its points at each distance come in the numbers of a modular form: 240, 2,160, 6,720, ...
- Counting grid points in a disk of radius r gives about pi r^2; the leftover wanders like the square root of r.
- The Fourier transform of a polygon can be written edge by edge. It fades like 1/distance straight across an edge and like
  1/distance^2 in between, but only well out; for many-sided polygons "well out" is further than I allowed.
- Hermite functions keep their shape under the Fourier transform (only multiplied by a power of -i), and the Gaussian is the
  one function that is as narrow as Heisenberg allows in both places at once.
- Quadratic Gauss sums, the sums of e^(2 pi i x^2/n), have size sqrt n and a phase fixed by n mod 4.

## Joins to earlier stops

- Stop 7's lattices (determinants, kissing numbers of lattices and duals, E8's shells); stop 1's regular polygons. Stop 3
  and stop 22 studied harmonic analysis on groups and spheres; this stop is the flat-space version.

## Not predicted, read from the data

- The circle error's RMS over [R, 2R]: 19.6, 63.4, 191.8, 629.0 for R = 10^2 to 10^5, each about sqrt(10) = 3.16 times the last.
- The edge-normal envelopes fall from 100 to 10,000 by almost exactly a factor 100.
- Differences of the n-gons from the disk at |xi| = 1: 0.0285, 0.0168, 0.0110, 0.0077 for n = 12, 16, 20, 24.

## Limits

1. Theta checked only at two values of t; enumeration to norm 17.
2. Circle counts at 1,000 radii per window; one lattice (the square grid).
3. Polygon decay measured at three window sizes; generic direction = halfway between neighbouring normals only.
4. Not found in a source (rows 1088, 1090, 1091, 1093, 1095): N(100) and N(1000), the polygon formula and its decay,
   the Hermite uncertainty products, the disk's transform. All are covered by computation.

## Reproduce

    uv run python -m atlas.stop54.build   # about 15 seconds; needs the data of stops 1 and 7
    uv run python -m atlas.stop54.judge
