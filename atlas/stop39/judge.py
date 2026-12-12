"""Stop 39 judge: every prediction of docs/stop-39-predictions.md against data/astro/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/astro")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-39.json"))
    log = json.load(open(OUT / "build_log.json"))

    # A1
    e = exp["A1"]
    k = {r["e"]: r for r in load("kepler_equation")}
    a = len(k) == 5 and all(r["largest_residual"] < 1e-14 for r in k.values())
    b = all(k[x]["largest_difference_from_bessel"] < 1e-10 for x in (0.1, 0.3, 0.6, 0.9)) and all(k[x]["largest_J_over_q_to_the_n"] <= 1 for x in (0.1, 0.3, 0.6, 0.9)) \
        and all(abs(k[x]["q"] - e["q_values"][str(x)]) < 1e-12 for x in (0.1, 0.3, 0.6, 0.9))
    br = load("laplace_branch")
    la = log["laplace"]
    c = abs(la["at_pi_over_2"] - e["laplace_limit_recalled"]) < 1e-9 and abs(la["smallest_along_the_branch"] - la["at_pi_over_2"]) < 1e-15 and la["at_M"] == br[0]["M"]
    judge("A1", a and b and c, f"(a) residuals below {max(r['largest_residual'] for r in k.values()):.0e}: {a}; (b) Bessel's series within {max(k[x]['largest_difference_from_bessel'] for x in (0.1, 0.3, 0.6, 0.9)):.0e}, "
          f"Kapteyn's bound (largest |J|/q^n {max(k[x]['largest_J_over_q_to_the_n'] for x in (0.1, 0.3, 0.6, 0.9)):.3f}; checked to n = {[k[x]['kapteyn_checked_up_to_n'] for x in (0.1, 0.3, 0.6, 0.9)]}): {b}; "
          f"(c) nearest singular e at pi/2 {la['at_pi_over_2']:.10f}, the branch's smallest there: {c}", len(k) + len(br))

    # A2
    e = exp["A2"]
    p = {r["n"]: r for r in load("polytropes")}
    a = all(abs(p[float(n)]["first_zero"] - x) < 1e-5 and abs(p[float(n)]["omega"] - w) < 1e-5 for n, (x, w) in e["first_zero_and_omega"].items()) and len(p) == 6
    b = all(abs(p[float(n)]["central_over_mean_density"] / v - 1) < 1e-4 for n, v in e["central_over_mean_density"].items())
    lp = log["polytropes"]
    c = abs(lp["n5_minus_xi2_dtheta_at_1000"] - e["n5_limit"]) < 1e-5 and abs(lp["n5_theta_error"]) < 1e-9
    d = all(abs(p[float(n)]["energy_over_GM2_over_R"] / -v - 1) < 1e-6 for n, v in e["energy_factor"].items())
    ee = abs(lp["chandrasekhar_solar_masses"] / e["chandrasekhar_solar_masses"] - 1) < 1e-4
    judge("A2", a and b and c and d and ee, f"(a) first zeros {[round(p[n]['first_zero'], 5) for n in p]}, omegas {[round(p[n]['omega'], 5) for n in p]}: {a}; (b) density ratios: {b}; "
          f"(c) n = 5: {lp['n5_minus_xi2_dtheta_at_1000']:.7f} at 1000: {c}; (d) energies -3/(5 - n): {d}; (e) Chandrasekhar {lp['chandrasekhar_solar_masses']:.5f} solar masses: {ee}", len(p) + 2)

    # A3
    e = exp["A3"]
    s28 = log["stop28"]
    a = abs(s28["L1"] - e["stop28_L1"]) < 1e-9
    ro = load("roche_lobes")
    b = len(ro) == 5 and all(abs(r["relative_difference"]) < 0.01 and abs(r["eggleton"] - e["eggleton"][str(r["q"])]) < 1e-12 for r in ro)
    hi = load("hill")
    c = len(hi) == 4 and all(abs(r["L1_less_first_order"]) < r["hill_radius_cubed"] and abs(r["L2_less_first_order"]) < r["hill_radius_cubed"] for r in hi)
    judge("A3", a and b and c, f"(a) L1 {s28['L1']:.10f} against stop 28's {s28['stop28_L1']:.10f}: {a}; (b) lobes against Eggleton {[round(r['relative_difference'], 4) for r in ro]}: {b}; "
          f"(c) Hill's second-order remainders over r_H^3: {[round(r['L1_less_first_order'] / r['hill_radius_cubed'], 3) for r in hi]}, {[round(r['L2_less_first_order'] / r['hill_radius_cubed'], 3) for r in hi]}: {c}", 1 + len(ro) + len(hi))

    # A4
    e = exp["A4"]
    so = load("kepler_solids")
    a = len(so) == 5 and all(abs(r["inradius_over_circumradius"] - r["expected"]) < 1e-12 for r in so)
    od = load("kepler_orders")
    best = od[:4]
    b = len(od) == 120 and any(r["is_keplers"] for r in best) and max(r["score"] for r in best) - min(r["score"] for r in best) < 1e-12 \
        and abs(best[0]["score"] - e["kepler_score"]) < 1e-12 and abs(od[4]["score"] - e["fifth_score"]) < 1e-12
    orders = {tuple(json.loads(r["order_from_outside"])) for r in best}
    want = {("cube", "tetrahedron", "dodecahedron", "icosahedron", "octahedron"), ("cube", "tetrahedron", "icosahedron", "dodecahedron", "octahedron"),
            ("octahedron", "tetrahedron", "dodecahedron", "icosahedron", "cube"), ("octahedron", "tetrahedron", "icosahedron", "dodecahedron", "cube")}
    b = b and orders == want
    t = load("third_law")
    c = len(t) == 6 and all(abs(r["a3_over_T2"] - 1) < 0.002 for r in t)
    judge("A4", a and b and c, f"(a) stop 1's ratios: {a}; (b) the four best of 120 are Kepler's and its three swaps, tied at {best[0]['score']:.6f}, fifth {od[4]['score']:.6f}: {b}; "
          f"(c) a^3/T^2 {[round(r['a3_over_T2'], 5) for r in t]}: {c}", len(so) + len(od) + len(t))

    # A5
    e = exp["A5"]
    l = {r["quantity"]: r["value"] for r in load("light")}
    a = abs(l["integral of x^3/(e^x - 1)"] - e["planck_integral"]) < 1e-10 and abs(l["peak of x^3/(e^x - 1)"] - e["x_frequency"]) < 1e-8 and abs(l["peak of x^5/(e^x - 1)"] - e["x_wavelength"]) < 1e-8 \
        and abs(l["Wien's constant, m K"] / e["wien_m_K"] - 1) < 1e-8 and abs(l["Stefan-Boltzmann constant"] / e["sigma"] - 1) < 1e-12
    b = abs(l["Sun's effective temperature, K"] - e["sun_kelvin"]) < 0.5 and abs(l["Sun's peak wavelength, nm"] - e["sun_peak_nm"]) < 0.05
    judge("A5", a and b, f"(a) Planck's integral and peaks, Wien {l[chr(87) + 'ien' + chr(39) + 's constant, m K']:.7e}, sigma {l['Stefan-Boltzmann constant']:.6e}: {a}; (b) Sun {l[chr(83) + 'un' + chr(39) + 's effective temperature, K']:.1f} K: {b}", len(l))

    # A6
    e = exp["A6"]
    q = load("equation_of_time")
    mx = sorted([r for r in q if r["kind"] == "max"], key=lambda r: -r["minutes"])
    mn = sorted([r for r in q if r["kind"] == "min"], key=lambda r: r["minutes"])
    zs = sorted(r["day"] for r in q if r["kind"] == "zero")
    ok = len(mx) == 2 and len(mn) == 2 and len(zs) == 4 \
        and abs(mx[0]["minutes"] - e["largest_minutes"]) < 0.3 and abs(mx[0]["day"] - e["largest_day"]) < 3 \
        and abs(mn[0]["minutes"] - e["smallest_minutes"]) < 0.3 and abs(mn[0]["day"] - e["smallest_day"]) < 3 \
        and abs(mx[1]["minutes"] - e["second_largest_minutes"]) < 0.3 and abs(mx[1]["day"] - e["its_day"]) < 3 \
        and abs(mn[1]["minutes"] - e["second_smallest_minutes"]) < 0.3 and abs(mn[1]["day"] - e["its_day_"]) < 3 \
        and all(abs(z - w) < 3 for z, w in zip(zs, e["zeros_days"]))
    judge("A6", ok, f"extremes {[(round(r['minutes'], 2), round(r['day'], 1)) for r in mx + mn]}, zeros {[round(z, 1) for z in zs]}", len(q))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
