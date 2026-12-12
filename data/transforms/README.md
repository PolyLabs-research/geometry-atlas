# data/transforms

Built by `atlas.stop55.build`.

- radon_polygons.parquet (stop 1's polygons, circumradius 1, 360 directions): shape, sides, largest_integral_error, mean_width, expected_mean_width.
- back_projection.parquet (Ram-Lak, 360 views, 1,001 offsets, 201 x 201 grid): shape, sides, largest_inside_error, largest_outside_error,
  pixels_checked (farther than 0.05 from the boundary), reconstructed_area.
- abel.parquet: function, points, largest_error.
- talbot.parquet (M = 20): transform, t, talbot, exact, relative_error.
- mellin_zeta.parquet: quantity, computed, expected.
- hilbert.parquet: case (Lorentzian, Kramers-Kronig), at, computed, expected, error.
- shadows.parquet (stop 1's solids, edge 1, 20,000 directions): shape, name, surface_from_hull, surface_from_stop1, largest_shadow_formula_difference,
  mean_shadow, standard_error, expected_mean.
- first_run_buggy_chords/: the first build's radon and back-projection tables, made with a chord routine later fixed (kept, not judged).
- build_log.json, judge.json.
