"""Stop 37 judge: every prediction of docs/stop-37-predictions.md against data/fluids/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/fluids")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-37.json"))
    rising = lambda xs: all(a < b for a, b in zip(xs, xs[1:]))
    falling = lambda xs: all(a > b for a, b in zip(xs, xs[1:]))

    # Q1
    e = exp["Q1"]
    p = {r["n"]: r for r in load("pipes")}
    fr = [p[n]["friction_times_reynolds"] for n in range(3, 13)]
    a = abs(fr[0] / e["friction_times_reynolds"]["3"] - 1) < 1e-5 and abs(fr[1] - e["friction_times_reynolds"]["4"]) < 1e-9 and abs(fr[3] - e["friction_times_reynolds"]["6_recalled"]) < 0.01 \
        and rising(fr) and max(fr) < e["disc"] and all(abs(p[int(n)]["friction_times_reynolds"] - v) < 1e-9 for n, v in e["from_stop34"].items())
    pk = [p[n]["largest_over_mean"] for n in range(3, 13)]
    b = abs(pk[0] / e["triangle_peak_over_mean"] - 1) < 1e-5 and abs(pk[1] - e["peak_over_mean"]["4"]) < 1e-9 and falling(pk) and min(pk) > e["disc_peak_over_mean"]
    c = all(abs(p[n]["rate_over_lowest_note"] - 1) < 1e-3 for n in (3, 4, 6))
    judge("Q1", a and b and c, f"(a) friction times Reynolds {[round(x, 4) for x in fr]}: {a}; (b) largest over mean speed {[round(x, 4) for x in pk]}: {b}; "
          f"(c) rate of approach over stop 34's lowest note {[round(p[n]['rate_over_lowest_note'], 6) for n in (3, 4, 6)]}: {c}", len(p))

    # Q2
    e = exp["Q2"]
    am = {r["n"]: r for r in load("added_mass")}
    fc = [am[n]["from_the_capacity"] for n in range(3, 13)]
    a = all(abs(am[int(n)]["from_the_capacity"] - v) < 1e-9 for n, v in e["added_mass_over_displaced_mass"].items()) and falling(fc) and min(fc) > 1 and abs(fc[1] - e["square_recalled"]) < 1e-3
    b = all(abs(am[n]["added_mass_over_displaced_mass"] / am[n]["from_the_capacity"] - 1) < 0.005 and abs(am[n]["the_other_direction"] - am[n]["added_mass_over_displaced_mass"]) < 1e-6 for n in (3, 4, 6, 12))
    judge("Q2", a and b, f"(a) from stop 25's capacities {[round(x, 4) for x in fc]}: {a}; (b) boundary elements {[round(am[n]['added_mass_over_displaced_mass'], 5) for n in (3, 4, 6, 12)]}, "
          f"off by at most {max(abs(am[n]['added_mass_over_displaced_mass'] / am[n]['from_the_capacity'] - 1) for n in (3, 4, 6, 12)):.4f}, the same both ways: {b}", len(am))

    # Q3
    e = exp["Q3"]
    v = {r["solid"]: r for r in load("sphere_vortices")}
    a = len(v) == 5 and all(r["largest_speed_at_rest"] < 1e-12 for r in v.values())
    b = all(abs(v[k]["largest_real_part_of_a_rate"]) < 1e-6 for k in e["steady_and_stable"]) and all(v[k]["largest_real_part_of_a_rate"] > 0.01 for k in e["steady_and_unstable"])
    c = v["octahedron"]["farthest_from_the_corners_to_t_100"] < 1e-4 and v["cube"]["farthest_from_the_corners_to_t_100"] > 0.1
    judge("Q3", a and b and c, f"(a) all five at rest: {a}; (b) largest real part of a rate {[round(v[k]['largest_real_part_of_a_rate'], 6) for k in v]}: {b}; "
          f"(c) farthest from the corners to t = 100 {[float(f'{v[k][chr(102) + 'arthest_from_the_corners_to_t_100']:.2g}') for k in v]}: {c}", len(v))

    # Q4
    e = exp["Q4"]
    w = {r["quantity"]: r for r in load("water_waves")}
    a = abs(w["group speed over phase speed, kh = 1"]["value"] - e["group_over_phase_at_kh_1"]) < 1e-6 and abs(w["group speed over phase speed, kh = 40 (deep)"]["value"] - 0.5) < 1e-6
    b = abs(w["wake half-angle in degrees, speed on deep water"]["value"] - e["kelvin_degrees"]) < 1e-4 and abs(w["wake half-angle in degrees, speed 0.5 sqrt(g h)"]["value"] - e["kelvin_degrees"]) < 0.2 \
        and all(abs(w[f"wake half-angle in degrees, speed {k} sqrt(g h)"]["value"] - x) < 0.01 for k, x in e["shallow"].items())
    c = abs(w["slowest ripple, m/s"]["value"] / e["slowest_ripple_m_per_s"] - 1) < 1e-5 and abs(w["its wavelength, m"]["value"] / e["its_wavelength_m"] - 1) < 1e-5
    judge("Q4", a and b and c, f"(a) group over phase speed: {a}; (b) wake angles {[round(r['value'], 4) for q, r in w.items() if q.startswith('wake')]}: {b}; (c) slowest ripple "
          f"{w['slowest ripple, m/s']['value']:.5f} m/s, {100 * w['its wavelength, m']['value']:.4f} cm: {c}", len(w))

    # Q5
    e = exp["Q5"]
    bl = {r["quantity"]: r["value"] for r in load("boundary_layers")}
    a = abs(bl["Blasius wall shear f''(0)"] - e["blasius_wall_shear"]) < 1e-5 and abs(bl["displacement thickness"] - e["displacement"]) < 1e-5 and abs(bl["momentum thickness"] - e["momentum"]) < 1e-5 \
        and abs(bl["where f' = 0.99"] - e["edge_99_percent"]) < 1e-3 and abs(bl["momentum thickness"] - 2 * bl["Blasius wall shear f''(0)"]) < 1e-8
    b = abs(bl["stagnation point f''(0) (b = 1)"] - e["stagnation_wall_shear"]) < 1e-5 and abs(bl["b at which the wall shear vanishes"] - e["separation_beta"]) < 1e-5
    judge("Q5", a and b, f"(a) Blasius {bl[chr(66) + 'lasius wall shear f' + chr(39) + chr(39) + '(0)']:.7f}, {bl['displacement thickness']:.6f}, {bl['momentum thickness']:.7f}, {bl[chr(119) + 'here f' + chr(39) + ' = 0.99']:.4f}: {a}; "
          f"(b) stagnation {bl['stagnation point f' + chr(39) + chr(39) + '(0) (b = 1)']:.7f}, separation at b = {bl['b at which the wall shear vanishes']:.7f}: {b}", len(bl))

    # Q6
    e = exp["Q6"]
    st = [r for r in load("vortex_street") if r["speed"] is not None]
    a = len(st) == 5 and all(abs(r["speed"] - r["tanh_over_2a"]) < 1e-12 and r["spread_of_velocities"] < 1e-12 for r in st)
    karman = min(st, key=lambda r: abs(r["h_over_a"] - e["spacing_ratio"]))
    b = abs(karman["h_over_a"] - e["spacing_ratio"]) < 1e-12 and karman["fastest_growth"] < 1e-6 and all(r["fastest_growth"] > 0.01 for r in st if r is not karman) \
        and abs(karman["speed"] * 2 - e["speed_times_2a_over_strength"]) < 1e-12
    judge("Q6", a and b, f"(a) every vortex moves at tanh(pi h/a)/(2a): {a}; (b) fastest growth {[round(r['fastest_growth'], 6) for r in st]} at h/a = {[round(r['h_over_a'], 4) for r in st]}: {b}", len(st))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
