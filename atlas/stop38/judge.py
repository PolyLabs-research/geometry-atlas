"""Stop 38 judge: every prediction of docs/stop-38-predictions.md against data/geophysics/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/geophysics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-38.json"))
    log = json.load(open(OUT / "build_log.json"))

    # T1
    e = exp["T1"]
    m = load("maclaurin")
    f = log["figures"]
    a = len(m) == 5 and all(abs(r["difference"]) < 1e-9 * r["maclaurins_formula"] and r["spread_of_the_total_potential_over_its_size"] < 1e-9 for r in m)
    b = abs(f["largest_rate_at_e"] - e["largest_rate"]["e"]) < 1e-5 and abs(f["largest_omega2_over_pi_G_rho"] - e["largest_rate"]["omega2_over_pi_G_rho"]) < 1e-6
    c = abs(f["triaxial_b_0.999"]["short_axis"] - e["triaxial_c_over_a_at_b_0.999"]) < 2e-4 and abs(f["triaxial_b_0.999"]["omega2_over_pi_G_rho"] - e["jacobi_recalled"]["omega2_over_pi_G_rho"]) < 1e-4
    d = abs(f["uniform_earth_flattening"] - e["earth"]["homogeneous_flattening"]) < 1e-9 and abs(f["radau_darwin_flattening"] / e["earth"]["observed"] - 1) < 0.005
    judge("T1", a and b and c and d, f"(a) potentials against Maclaurin's formula, largest difference {max(abs(r['difference']) for r in m):.0e}, level surface to {max(r['spread_of_the_total_potential_over_its_size'] for r in m):.0e}: {a}; "
          f"(b) largest rate {f['largest_omega2_over_pi_G_rho']:.6f} at e = {f['largest_rate_at_e']:.5f}: {b}; (c) three-axis figure with b = 0.999: short axis {f['triaxial_b_0.999']['short_axis']:.5f}, rate "
          f"{f['triaxial_b_0.999']['omega2_over_pi_G_rho']:.5f}: {c}; (d) flattening 1/{1 / f['uniform_earth_flattening']:.1f} uniform, 1/{1 / f['radau_darwin_flattening']:.1f} by Radau and Darwin: {d}", len(m) + 3)

    # T2
    cb = {r["distance"]: r for r in load("buried_cube")}
    lc = log["cube"]
    a = abs(lc["mean_pull_at_distance_3"] - 1 / 9) < 1e-9
    b = all(r["above_a_face_over_point_mass_less_1"] < 0 and r["along_a_diagonal_over_point_mass_less_1"] > 0 for r in cb.values())
    c = abs(lc["exponent_above_a_face_3_to_6"] - exp["T2"]["exponent"]) < 0.15
    judge("T2", a and b and c, f"(a) mean pull at distance 3 less 1/9: {lc['mean_pull_at_distance_3'] - 1 / 9:.0e}: {a}; (b) weaker above a face ({cb[3.0]['above_a_face_over_point_mass_less_1']:.2e}), "
          f"stronger along a diagonal ({cb[3.0]['along_a_diagonal_over_point_mass_less_1']:.2e}): {b}; (c) exponent {lc['exponent_above_a_face_3_to_6']:.3f}: {c}", len(cb))

    # T3
    g = {r["nu"]: r for r in load("geodesic_grids")}
    a = all(g[n]["corners"] == 10 * n * n + 2 and g[n]["edges"] == 30 * n * n and g[n]["triangles"] == 20 * n * n and g[n]["corners_with_five_neighbours"] == 12
            and g[n]["corners_with_six_neighbours"] == 10 * n * n - 10 for n in range(1, 17)) and log["nu_1"]["corners_are_stop1s_icosahedron"] and log["nu_1"]["face_middles_point_at_stop1s_dodecahedron"]
    b = all(abs(r["sum_of_areas_less_4_pi"]) < 1e-9 for r in g.values())
    seq = [g[n]["largest_area_over_smallest"] for n in (2, 4, 8, 16, 32, 64)]
    lim = exp["T3"]["limit_of_area_ratio"]
    c = all(x < y for x, y in zip(seq, seq[1:])) and seq[-1] < lim and seq[-1] > 0.97 * lim
    judge("T3", a and b and c, f"(a) counts and neighbours for nu = 1 to 16; nu = 1 is stop 1's icosahedron, its face middles stop 1's dodecahedron: {a}; (b) areas add to 4 pi: {b}; "
          f"(c) largest over smallest area {[round(x, 4) for x in seq]} towards {lim:.4f}: {c}", len(g))

    # T4
    mp = {r["map"]: r for r in load("maps")}
    a = mp["Mercator"]["largest_ratio_of_the_two_scales_less_1"] < 1e-6 and mp["Mercator"]["largest_departure_from_the_scale_formula"] < 1e-6
    b = mp["Lambert cylindrical"]["largest_departure_of_area_scale_from_1"] < 1e-6 and mp["Lambert cylindrical"]["largest_ratio_of_the_two_scales_less_1"] > 0.1
    c = mp["stereographic from the south pole"]["largest_ratio_of_the_two_scales_less_1"] < 1e-6 and mp["stereographic from the south pole"]["largest_departure_from_the_scale_formula"] < 1e-6
    d = log["gnomonic_largest_departure_from_a_line"] < 1e-9
    judge("T4", a and b and c and d, f"(a) Mercator keeps shapes, scale 1/cos: {a}; (b) Lambert keeps areas, not shapes: {b}; (c) stereographic keeps shapes, scale 2/(1 + sin): {c}; "
          f"(d) great circles straight on the gnomonic map ({log['gnomonic_largest_departure_from_a_line']:.0e}): {d}", len(mp) + 1)

    # T5
    e = exp["T5"]
    s = {r["quantity"]: r["value"] for r in load("core_shadow")}
    ok = abs(s["farthest arrival of rays that miss the core, degrees"] - e["shadow_from_degrees"]) < 0.01 and abs(s["nearest arrival of rays through the core, degrees"] - e["shadow_to_degrees"]) < 0.01 \
        and abs(s["least total angle of a ray through the core, degrees"] - e["least_total_angle_degrees"]) < 0.01 and s["arrivals inside the shadow"] == 0 \
        and s["rays that missed the core while aimed at it, or the reverse"] == 0
    judge("T5", ok, f"rays that miss the core reach {s['farthest arrival of rays that miss the core, degrees']:.3f} degrees, rays through it arrive from {s['nearest arrival of rays through the core, degrees']:.3f}, "
          f"least total angle {s['least total angle of a ray through the core, degrees']:.3f}; none in the shadow", len(s))

    # T6
    e = exp["T6"]
    t = {r["body"]: r for r in load("tides")}
    ok = abs(t["Moon"]["range_from_the_first_term_m"] - e["moon_range_m"]) < 1e-9 and abs(t["Sun"]["range_from_the_first_term_m"] - e["sun_range_m"]) < 1e-9 \
        and abs(t["Moon"]["relative_difference"]) < 0.025 and abs(t["Sun"]["relative_difference"]) < 1e-3
    judge("T6", ok, f"ranges {t['Moon']['range_from_the_first_term_m']:.4f} m and {t['Sun']['range_from_the_first_term_m']:.4f} m; the exact potential changes them by "
          f"{t['Moon']['relative_difference']:.4f} and {t['Sun']['relative_difference']:.1e}", len(t))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
