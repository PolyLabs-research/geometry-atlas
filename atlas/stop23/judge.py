"""Stop 23 judge: checks data/relativity against docs/stop-23-predictions.md and data/expected/stop-23.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/relativity")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-23.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))
    pi = math.pi

    # E1
    Lc, W = load("lorentz_checks"), load("wigner_rotations")
    bad = [l["check"][:40] for l in Lc if l["largest_error"] > 1e-9]
    wig = max(abs(w["rotation_angle"] - w["predicted"]) for w in W)
    small = abs(log["wigner_angle_at_u_v_0_01"] / 5e-5 - 1)
    halves = log["dirac_halves"] == [[0.0, 0.0, 0.75, 0.75], [0.0, 0.0, 0.75, 0.75]]
    judge("E1", not bad and len(Lc) == 9 and len(W) == 10 and wig < 1e-9 and small < 1e-3 and halves and log["icosahedron_distances_change_by_at_least"] > 1e-3
          and Lc[0]["cases"] == exp["lorentz"]["random_pairs"],
          f"{len(Lc)} checks, largest error {max(l['largest_error'] for l in Lc):.1e} (failures {bad}); 10 rotation angles to {wig:.0e}, at u = v = 0.01 within {small:.0e} of uv/2; "
          f"cross-ratios kept while distances change by at least {log['icosahedron_distances_change_by_at_least']:.3f}; the two halves are spin 1/2 and 0: {halves}", len(Lc) + len(W))

    # E2
    O, B, S, SO, C, F = load("orbits"), load("light_bending"), load("solar_system"), load("special_orbits"), load("circular_orbits"), load("free_fall")
    ok_a = len(O) == 5 and all(o["difference"] < 1e-8 and o["relative_gap_to_second_order"] < o["thirty_over_p_squared"] and o["start_error"] < 1e-8 for o in O)
    merc, sun = S[0]["value"], S[1]["value"]
    ok_a &= abs(merc - exp["orbits"]["mercury_arcsec_per_century"]) < 0.01
    ok_b = [b["impact_parameter"] for b in B] == exp["light"]["impact_parameters"] and all(b["gap"] < b["twenty_over_b_squared"] for b in B) \
        and all(b["relative_difference"] < 1e-6 for b in B if b["by_integrating_the_ray"] is not None) and sum(1 for b in B if b["by_integrating_the_ray"] is not None) == 3 \
        and abs(sun - exp["light"]["sun_arcsec"]) < 1e-3
    so = {r["orbit"]: r for r in SO}
    e = exp["special_orbits"]
    lc, isco, bd = so["circle of light"], so["innermost stable circular orbit"], so["circular orbit with energy 1"]
    ok_c = abs(lc["radius"] - e["light_circle"]) < 1e-9 and abs(lc["impact_parameter"] - e["critical_impact"]) < 1e-9 and abs(isco["radius"] - e["isco"]) < 1e-6 \
        and abs(isco["energy"] - e["isco_energy"]) < 1e-9 and abs(isco["angular_momentum"] - e["isco_angular_momentum"]) < 1e-9 and abs(bd["radius"] - e["bound"]) < 1e-9 \
        and log["rays_near_the_critical_impact_parameter"] == {"0.1% below": "falls in", "0.1% above": "escapes"}
    ok_d = [c["radius"] for c in C] == exp["kepler_radii"] and all(abs(c["angular_velocity_squared_times_r_cubed"] - 1) < 1e-9
                                                                   and abs(c["proper_time_over_coordinate_time"] - c["sqrt_1_minus_3_over_r"]) < 1e-9 for c in C)
    ok_e = abs(F[0]["proper_time_to_r_0_0001"] - exp["free_fall"]["from_10"]) < 1e-4 and abs(F[1]["proper_time_to_r_0_0001"] - pi) < 1e-3 and all(f["crossed_the_horizon"] for f in F)
    judge("E2", ok_a and ok_b and ok_c and ok_d and ok_e,
          f"(a) 5 orbits: advance = elliptic formula to {max(o['difference'] for o in O):.0e}, within 30/p^2 of the second-order formula; Mercury {merc:.3f}\" per century: {ok_a}; "
          f"(b) bending: 6 impact parameters within 20/b^2 of the series, ray integration agrees to {max(b['relative_difference'] for b in B if b['relative_difference'] is not None):.0e}; "
          f"Sun {sun:.4f}\": {ok_b}; (c) light circle {lc['radius']:.6f} (impact {lc['impact_parameter']:.6f}), innermost stable orbit {isco['radius']:.6f}, energy {isco['energy']:.6f}, "
          f"bound orbit {bd['radius']:.6f}; rays fall in / escape: {ok_c}; (d) Kepler's law on 4 circular orbits: {ok_d}; (e) free fall {F[0]['proper_time_to_r_0_0001']:.5f} and "
          f"{F[1]['proper_time_to_r_0_0001']:.5f}: {ok_e}", len(O) + len(B) + len(S) + len(SO) + len(C) + len(F))

    # E3
    Cv = {c["metric"]: c for c in load("curvature")}
    U, A = load("universes"), load("ages")
    bad = []
    for name in exp["vacuum"]:
        if not (Cv[name]["einstein_constant_tested"] == 0.0 and Cv[name]["ricci_error"] < 1e-9):
            bad.append(name)
    if not Cv["empty expanding universe"]["largest_riemann_entry"] < 1e-9:
        bad.append("empty universe: Riemann")
    wave = Cv["plane wave, x^2 + y^2"]["ricci_uu_over_half_laplacian"]
    if not abs(wave) > 0.1:
        bad.append("wave with x^2 + y^2")
    for name in ("Schwarzschild", "Schwarzschild (Painleve-Gullstrand)", "Kerr", "Reissner-Nordstrom", "de Sitter", "anti-de Sitter"):
        if not Cv[name]["squared_riemann_error"] < 1e-9:
            bad.append(name + ": squared Riemann")
    for name in ("de Sitter", "anti-de Sitter", "Schwarzschild-de Sitter"):
        if not Cv[name]["ricci_error"] < 1e-9:
            bad.append(name + ": Einstein")
    for name in ("de Sitter", "anti-de Sitter"):
        if not Cv[name]["constant_curvature_error"] < 1e-9:
            bad.append(name + ": constant curvature")
    rn = Cv["Reissner-Nordstrom"]
    if not (rn["largest_scalar_curvature"] < 1e-9 and rn["einstein_tensor_error"] < 1e-9):
        bad.append("Reissner-Nordstrom: Einstein tensor")
    if abs(log["stop21_ricci_over_curvature_on_the_4_sphere"] - exp["ricci_over_curvature"]) > 1e-9:
        bad.append("stop 21 ratio")
    bad += [u["scale_factor"] for u in U if abs(u["pressure_over_density"] - exp["pressure_over_density"][u["scale_factor"]]) > 1e-9 or u["spread"] > 1e-9 or u["isotropy_error"] > 1e-9]
    names = {"matter only": "matter", "radiation only": "radiation", "0.3 matter + 0.7 constant": "0.3 matter + 0.7 constant"}
    bad += [a["universe"] for a in A if abs(a["age_times_H0"] - exp["ages"][names[a["universe"]]]) > 1e-4]
    judge("E3", not bad and len(Cv) == 10 and len(U) == 3 and len(A) == 3,
          f"10 metrics at 20 points each: (a) Ricci = 0 for {len(exp['vacuum'])}, not for the wave with x^2 + y^2 (R_uu = {wave:+.3f} x half the Laplacian); (b) squared Riemann as predicted "
          f"(largest error {max(c['squared_riemann_error'] for c in Cv.values() if c['squared_riemann_error'] is not None):.0e}); (c) de Sitter, anti-de Sitter, Schwarzschild-de Sitter are "
          f"Einstein, the first two of constant curvature, ratio 3 as on stop 21's 4-sphere; (d) Reissner-Nordstrom; (e) pressure / density "
          f"{[round(u['pressure_over_density'], 6) for u in U]}; (f) ages {[round(a['age_times_H0'], 5) for a in A]} (failures {bad})", len(Cv) + len(U) + len(A))

    # E4
    G = load("regge")
    reg = {g["name"]: g["action_over_round_sphere"] for g in G if g["regular"]}
    bad = [g["shape"] for g in G if g["smallest_deficit"] <= 0]
    bad += [n for n, v in exp["regge"]["ratios"].items() if abs(reg.get(n, 0) - v) > exp["regge"]["tolerance"]]
    judge("E4", not bad and len(G) == exp["regge"]["shapes"] and len(reg) == 6,
          f"{len(G)} shapes: every deficit positive (smallest {min(g['smallest_deficit'] for g in G):.4f}); regular ones {[(n, round(v, 4)) for n, v in reg.items()]} (failures {bad})", len(G))

    # E5
    Hh = load("kerr_holes")
    bad = []
    for h in Hh:
        a = h["a"]
        ok = abs(h["area_from_the_metric"] / h["eight_pi_r_plus"] - 1) < 1e-10 and h["spread_over_latitude"] < 1e-12 and abs(h["angular_velocity_from_the_metric"] - h["a_over_2_r_plus"]) < 1e-12 \
            and h["smarr_error"] < 1e-10
        if a < 1:
            ok &= abs(h["kappa_over_8_pi_from_differences"] - h["surface_gravity"] / (8 * pi)) < 1e-6 and abs(h["angular_velocity_from_differences"] - h["angular_velocity_from_the_metric"]) < 1e-6
        else:
            ok &= h["surface_gravity"] == 0 and abs(h["irreducible_mass"] - exp["kerr"]["extremal_irreducible_mass"]) < 1e-10
        if not ok:
            bad.append(a)
    sw = log["schwarzschild"]
    ok_s = abs(sw["half_slope_of_f_at_the_horizon"] - 0.25) < 1e-6 and abs(sw["temperature"] - sw["one_over_8_pi"]) < 1e-6 and abs(sw["entropy_quarter_area"] - sw["four_pi"]) < 1e-12 \
        and abs(Hh[0]["surface_gravity"] - 0.25) < 1e-12
    judge("E5", not bad and [h["a"] for h in Hh] == exp["kerr"]["spins"] + [1.0] and ok_s,
          f"6 holes: area = 8 pi r+, angular velocity a/(2 r+) at every latitude, first law by differences (largest error "
          f"{max(abs(h['kappa_over_8_pi_from_differences'] - h['surface_gravity'] / (8 * pi)) for h in Hh if h['a'] < 1):.0e}), Smarr's formula; at a = 1 irreducible mass "
          f"{Hh[-1]['irreducible_mass']:.6f}, {100 * (1 - Hh[-1]['irreducible_mass']):.2f}% extractable; Schwarzschild: k = 1/4, T = 1/(8 pi), S = 4 pi: {ok_s} (failures {bad})", len(Hh))

    (OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
