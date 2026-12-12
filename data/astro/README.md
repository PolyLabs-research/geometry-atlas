# data/astro

Built by `atlas.stop39.build`.

- kepler_equation.parquet (1,000 random mean anomalies): e, largest_residual, newton_steps, bessel_terms,
  largest_difference_from_bessel, q (Kapteyn's factor), largest_J_over_q_to_the_n, kapteyn_checked_up_to_n.
- laplace_branch.parquet: M, nearest_singular_e (the size of e where 1 - e cos E = 0, on the branch through pi/2 + i y).
- polytropes.parquet: n, first_zero, omega (-xi^2 theta' there), central_over_mean_density, energy_over_GM2_over_R,
  minus_3_over_5_minus_n.
- roche_lobes.parquet (separation 1, q = m2/m1, lobe of body 2): q, lobe_radius, with_half_the_points, eggleton,
  relative_difference.
- hill.parquet: mass_ratio, hill_radius, L1_distance, L2_distance, L1_less_first_order, L2_less_first_order, hill_radius_cubed.
- kepler_solids.parquet: solid, stop1_shape, inradius_over_circumradius, expected.
- kepler_orders.parquet (all 120 orders of the five solids from Saturn inwards): rank, order_from_outside, score
  (sum of squared logs of planet ratio over solid ratio), is_keplers.
- third_law.parquet: planet, a_AU (J2000 mean elements), T_years (sidereal), a3_over_T2.
- light.parquet: quantity, value.
- equation_of_time.parquet: kind (max, min, zero), day (0 = 1 January), minutes.
- build_log.json (Laplace's branch, the polytrope checks, stop 28's points found again), judge.json.
