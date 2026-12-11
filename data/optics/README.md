# data/optics

Built by `atlas.stop36.build`.

- kaleidoscopes.parquet: mirrors, angles, images_with_the_point_itself, stop1_shape, stop1_name,
  largest_difference_of_distances (sorted distances between the images and between stop 1's corners, edge 1),
  circumradius_for_edge_1, stop1_circumradius.
- diffraction.parquet (regular n-gon of circumradius 1; F(k) = integral of exp(-i k.x)): n, area,
  F_at_0_by_the_direct_integral, largest_difference_of_the_two_ways, change_under_a_turn_of_2pi_over_n,
  change_under_k_to_minus_k, change_under_a_turn_of_pi_over_n, largest_intensity_among_the_samples,
  decay_along_a_normal, decay_through_a_corner (exponents as O2 (c) prescribes), power_* and largest_intensity_times_power_*
  (amendment 1), first_zero_along_a_normal, size_of_F_there, first_zero_through_a_corner, size_of_F_there_ (the first
  minimum of |F|; empty when there is none), disc_of_equal_area_first_zero.
- waveguides.parquet (edge 1): n, area, lowest_free_note, its_partner, spread_of_the_pair, third,
  what_extrapolation_changed, free_note_times_area, stop34_lowest_drum_note, drum_over_free.
- fresnel.parquet (air to glass 1.5): angle_degrees, reflected_s, reflected_p, transmitted_s, transmitted_p (powers).
- films.parquet (quarter-wave films on glass 1.5, normal incidence): films, reflected.
- polarisers.parquet: polarisers, step_degrees, power_kept (of unpolarised light).
- geometric_phase.parquet: solid, stop1_shape, faces, corners_of_a_face, smallest_phase, largest_phase, two_pi_over_faces.
- rainbow.parquet (index 4/3): reflections_inside, extreme_angle_degrees, at_height, kind.
- resonators.parquet: g1, g2, g1_g2, farthest_from_the_axis (two rays, 2,000 round trips), with_the_one_ray_first_used,
  stays_near, predicted.
- build_log.json (the corner reflector, the disc's values, the surface, the wave plates), judge.json.
