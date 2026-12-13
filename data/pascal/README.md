# data/pascal: a prime looks at the cube

Made by scripts/pascal_data.py. Predictions and amendment 1: docs/pascal/predictions.md. Report: docs/pascal/report.md.
Page: docs/pascal/pascal-cube.html (scripts/pascal_page.py, scripts/pascal_template.html).

- powers.parquet: for every entry C(n, k), 0 <= k <= n <= 600, the exact power of 2, 3, 5, 7, 11, 13 dividing it (by division).
- row_counts.parquet: per prime and row: entries not divisible, the product of (digit + 1), the largest power in the row.
- cube_orbits.parquet: per prime (2, 3, 5, 7), dimension (p to 20) and layer: size, corners left in place by the block rotation,
  the number Lucas's rule expects, and the number of orbits of p. From enumerating every corner.
- cube_tower.parquet: the same for the whole tower of rotations: corners no level moves, the product of digit binomials, levels.
- checks.json: P1 to P10 with case counts; all held. summary.json: figures the page compares its own counts with.

## Round 2: how many times (scripts/carries_data.py; docs/pascal/carries-predictions.md; docs/pascal/carries-report.md)

- carries_layers.parquet: per prime (2, 3, 5, 7), cube dimension (1 to 20) and layer: size, carries, smallest orbit of the group
  of independent chunk turns and how many such orbits, all orbit sizes as [power of p, count], the smallest orbit when the
  chunks turn together, the number of generators and the group's order (by closure).
- carries_checks.json: G1 to G4, all held; and the read-only count of layers where turning together gives a different minimum (37 of 920).

## Round 3: carries are levels (scripts/forests_data.py; docs/pascal/forests-predictions.md; docs/pascal/forests-report.md)

- forests_layers.parquet: per prime (2, 3, 5, 7), cube dimension (1 to 20) and layer: carries and their heights, smallest orbit, how many
  cheapest corners and orbits, how many corners are shuffled at every carry level, orbit counts by size enumerated and by formula,
  one cheapest corner built from the digits (as a bit mask, first coordinate = lowest bit) and its stabilizer's order.
- forests_checks.json: F1 to F9, all held; read-only figures (corners alike at a carry level, cheapest corners).
- Page: docs/pascal/forests.html (scripts/forests_page.py, scripts/forests_template.html).

## Round 3b: where the extra shuffles go (scripts/trading_data.py; docs/pascal/trading-predictions.md; docs/pascal/trading-report.md)

- trading_layers.parquet: per prime, cube dimension (1 to 20) and layer: carries, corners skipping a carry level, which heights they
  skip, the fewest shuffles among them, their extra shuffles over the carries, and how far below the skipped level the replacements sit.
- trading_checks.json: T1 to T4, all held.

## Part 2: the permutohedron (scripts/orderings_data.py; docs/pascal/orderings-predictions.md; docs/pascal/orderings-report.md)

- orderings_rows.parquet: Mahonian numbers M(n, i) (orderings of n things with i inversions) for n = 0 to 40, as exact decimal strings.
- orderings_parity.parquet: for n up to 9, each layer's size and the number of its orderings fixed by w -> w0 w w0.
- orderings_checks.json: M1 to M7 (M7 failed, kept) and amendment checks A1 to A3 (held); first rows in which each prime to 97 divides a
  layer (permutohedron and cube); shares of entries divisible by each prime, rows 10 to 40.
- Page: docs/pascal/orderings.html (scripts/orderings_page.py, scripts/orderings_template.html).

## The remaining excess (scripts/excess_data.py; docs/pascal/excess-predictions.md; docs/pascal/excess-report.md)

- excess_bins.parquet, excess_curve.parquet, excess_bands.parquet, excess_above.parquet: shares of Mahonian entries divisible by p (as multiples of 1/p),
  by distance from p, by row region (ends, middle), by band from the row ends (distance 1-5), and for rows at or above p.
- excess_checks.json: E1-E4 (E2 failed, kept) and amendment checks X1-X2 (held); the M7 range split by row distance.

## Boxes between the cube and the permutohedron (scripts/boxes_data.py; docs/pascal/boxes-predictions.md; docs/pascal/boxes-report.md)

- boxes_layers.parquet: per box (sides), prime and layer: size, power of p, forced power (enumerated and by formula), extra.
- boxes_summary.parquet: per box: kind and whether some layer has extra. boxes_path.parquet: the 9-cube -> permutohedron of 10 path.
- boxes_checks.json: B1-B4, all held; read figures (kinds, single-type vs mixed layers).
- Page: docs/pascal/boxes.html (scripts/boxes_page.py, scripts/boxes_template.html).
