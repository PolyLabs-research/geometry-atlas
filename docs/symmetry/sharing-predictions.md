# Do less symmetric shapes share fewer numbers across fields? Predictions before any code

2026-12-13. Michael: "Test that", after my reading that understanding concentrates where symmetry works, and my proposed test:
the less symmetric shapes in stop 1's catalogue should show fewer numbers shared across fields than the regular ones.
Written and committed before scripts/sharing_data.py exists. Only the coverage of the tables was looked at (which tables, how
many shapes, which columns), not any sharing.

## The data object, and why the comparison must be narrow

Most tables that measured a shape were built for the regular shapes only, so the regular shapes were measured by far more stops;
comparing raw counts would mostly measure my choice of test set. The fair comparison uses only tables that measured both kinds:
16 tables from 9 stops (20, 21, 23, 48, 49, 50, 55, 56, 57), one row per shape. Values: result columns only. Left out: run times,
booleans, zeros, copies of another stop's value (column names with a stop number, expected, recalled and the like), counts of
corners, edges, faces and cells, radii, volumes, areas, group orders, solver status codes and tour lengths (equal to the corner
count). Shapes of dimension 3 to 8 measured by at least 2 of these stops; regular = stop 1's flag.

Most of these values are small whole numbers, and regular shapes are small, so small numbers would match by chance more often for
them. Hence a baseline per shape:

- within(s, A, B) = 1 if some value of shape s at stop A equals (6 significant figures) some value of s at stop B;
- baseline(s, A, B) = the same indicator between s at one stop and another shape at the other stop, averaged over the 5 shapes of
  the same dimension closest in corner count (measured at both stops), both directions;
- lift(s) = mean over the pairs of stops that measured s of within - baseline.

## Checks, with the expected result (my hypothesis; less sure)

C1. The regular shapes' mean lift exceeds the non-regular shapes' mean lift; a permutation test shuffling the two labels within
each dimension (10,000 times, fixed seed) gives one-sided p < 0.05.

C2. Graded: across all shapes, lift rises with the number of symmetries fixing a corner (stop 1's largest constructing group order
divided by the corner count): Spearman correlation above 0, one-sided p < 0.05 by the same within-dimension permutation.

Each check holds only if its condition holds; a check on fewer than 10 shapes of either kind fails.

## Not predicted, read

The same comparison with only non-whole values; the raw (unfair) comparison using every table; which pairs of stops share numbers.
