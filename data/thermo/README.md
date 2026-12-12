# data/thermo

Built by `atlas.stop47.build`.

- cycles.parquet (ideal gas, gamma = 1.4, pV = T): cycle, efficiency, formula, work, heat_in, heat_out, heat_over_T_round_the_cycle,
  first_law_gap.
- cycle_strokes.parquet: cycle, stroke, V_start, T_start, V_end, T_end, work, heat_in, heat_out, heat_over_T.
- ts_polygons.parquet (random closed polygons in the entropy-temperature plane, temperatures 0.3 to 1): polygon, corners, work,
  heat_in, efficiency, lowest_T, highest_T, carnot_of_its_own_range.
- surface_heat.parquet (heat from one corner over each solid's surface, edge 1, stop 34's mesh at 16 cuts, Crank-Nicolson): solid,
  step, t, t_times_note, mean, spread, corner_temperature.
- surface_heat_rates.parquet: solid, stop1_shape, mesh_points, corner_point, time_step, stop34_note, mesh_note, mesh_threefold_spread,
  mesh_next_note, measured_rate (between t = 6 and 10 over stop 34's note), relative_to_mesh_note, relative_to_stop34, mean_drift.
- stefan_front.parquet (one-phase melting, Stefan number 1, enthalpy method, step 0.002): t, front_enthalpy, front_neumann, relative_error.
- view_factors.parquet (a million cosine-weighted rays from each face of each solid): solid, from_face, to_face, corners_per_face,
  angle_between_normals, rays, hits, view_factor, standard_error.
- view_factor_classes.parquet (pooled by angle): solid, angle_between_normals, face_pairs, pooled_view_factor, pooled_standard_error,
  faces_seen_from_one.
- vdw_critical.parquet (p = RT/(V - b) - a/V^2; the first row is the reduced gas a = 3, b = 1/3, R = 8/3): a, b, R, p_c, V_c, T_c, Z_c,
  V_c_over_b, T_c_R_b_over_a, p_c_b2_over_a, dp_dV_scaled, d2p_dV2_scaled.
- vdw_coexistence.parquet (reduced units, Maxwell's equal areas): T, p_saturation, V_liquid, V_gas, spinodal_p_low, spinodal_p_high,
  check_p_liquid, check_p_gas.
- build_log.json (rectangle's efficiency, Neumann's lambda, Hottel's value), judge.json.
