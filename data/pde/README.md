# data/pde

Built by `atlas.stop34.build`. A note is an eigenvalue of minus the Laplacian; drums are held at the edge.

- exact_drums.parquet (square of side 1; equilateral triangle of side 1; right isosceles triangle with legs 1; half of the
  equilateral triangle): drum, note (1 to 6), exact, finite_elements_extrapolated, on_the_finest_mesh, relative_error,
  mesh_area, area.
- heat_traces.parquet: drum, t, notes_summed, heat_trace, area_term, perimeter_term, corner_term, formula, difference.
- weyl_counts.parquet: drum, notes_below_50000, area_term_alone, two_terms, relative_difference.
- regular_polygons.parquet (stop 1's regular n-gons with edge 1): n, stop1_shape, side, circumradius, area, lowest_note,
  what_extrapolation_changed, note_times_area, over_the_disc, excess_times_n_cubed, torsion_P (twice the integral of u,
  -Laplacian u = 2), what_extrapolation_changed_in_P, largest_u, P_over_area_squared, P_times_note_squared.
- solid_surfaces.parquet (edge 1, flat faces): solid, stop1_shape, corners, area, points_of_the_finest_mesh, notes (the
  lowest, 0 first), first_note_above_0, spread_of_the_first_three, fourth_note_over_first, what_extrapolation_changed,
  note_times_area, over_eight_pi.
- tetrahedron_surface.parquet: note, exact, finite_elements_extrapolated, relative_error.
- tetrahedron_heat_trace.parquet: t, notes_summed, heat_trace, area_term, formula, difference.
- waves.parquet (u = 0, u_t = (1 - r^2)^2 inside r < 1 at t = 0): dimensions, t, finite_differences_at_the_centre, formula,
  difference.
- burgers.parquet (from sin(pi x) on [-1, 1]): quantity, godunov (4,000 cells), exact.
- build_log.json (the disc's values, the triangle's torsion function, the tetrahedron's groups), judge.json.
