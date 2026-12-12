# data/geophysics

Built by `atlas.stop38.build`.

- maclaurin.parquet (uniform spheroid, long axes 1, G rho = 1): e, short_axis, potential_at_the_equator, potential_at_the_pole,
  omega2_over_pi_G_rho_from_the_potentials, maclaurins_formula, difference, spread_of_the_total_potential_over_its_size
  (over 5 latitudes).
- buried_cube.parquet (edge 1, density 1): distance, point_mass, above_a_face_over_point_mass_less_1,
  along_a_diagonal_over_point_mass_less_1.
- geodesic_grids.parquet: nu, corners, edges, triangles, corners_with_five_neighbours, corners_with_six_neighbours,
  sum_of_areas_less_4_pi, largest_area_over_smallest.
- maps.parquet (1,000 random points, latitudes -80 to 80 degrees): map, largest_ratio_of_the_two_scales_less_1,
  largest_departure_of_area_scale_from_1, largest_departure_from_the_scale_formula.
- core_shadow.parquet (core radius 3480/6371, speed 8.0/13.7 of the mantle's; 100,001 rays): quantity, value.
- tides.parquet: body, range_from_the_first_term_m, range_from_the_exact_potential_m, relative_difference,
  high_water_under_the_body_m, high_water_on_the_far_side_m, low_water_m.
- build_log.json (the fastest spheroid, two three-axis figures, the Earth's flattenings, the cube's exponents, the grid for
  nu = 1, the gnomonic check), judge.json.
