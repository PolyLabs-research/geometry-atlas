"""Stop 36 judge: every prediction of docs/stop-36-predictions.md against data/optics/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/optics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-36.json"))
    log = json.load(open(OUT / "build_log.json"))
    rising = lambda xs: all(a < b for a, b in zip(xs, xs[1:]))
    falling = lambda xs: all(a > b for a, b in zip(xs, xs[1:]))

    # O1
    e = exp["O1"]
    k = load("kaleidoscopes")
    two = {r["angles"]: r for r in k if r["mirrors"] == 2}
    three = [r for r in k if r["mirrors"] == 3]
    a = all(two[f"pi/{n}"]["images_with_the_point_itself"] == v for n, v in e["images_between_two_mirrors"].items()) and len(two) == 11
    b = [r["images_with_the_point_itself"] for r in three] == list(e["images_among_three"].values()) \
        and all(r["largest_difference_of_distances"] < 1e-9 and abs(r["circumradius_for_edge_1"] - e["circumradius_for_edge_1"][r["stop1_name"]]) < 1e-9
                and abs(r["stop1_circumradius"] - r["circumradius_for_edge_1"]) < 1e-6 for r in three)
    c = log["corner_reflector_largest_error"] < 1e-15
    judge("O1", a and b and c, f"(a) 2n images between two mirrors, n = 2 to 12: {a}; (b) {[r['images_with_the_point_itself'] for r in three]} images among three, and the corners of stop 1's "
          f"three solids (distances within {max(r['largest_difference_of_distances'] for r in three):.0e}): {b}; (c) three mirrors at right angles reverse every ray: {c}", len(k))

    # O2
    e = exp["O2"]
    d = {r["n"]: r for r in load("diffraction")}
    a = len(d) == 10 and all(abs(r["F_at_0_by_the_direct_integral"] - r["area"]) < 1e-9 and r["largest_difference_of_the_two_ways"] < 1e-9 for r in d.values())
    b = all(r["change_under_a_turn_of_2pi_over_n"] < 1e-9 and r["change_under_k_to_minus_k"] < 1e-9 for r in d.values()) and all(d[n]["change_under_a_turn_of_pi_over_n"] < 1e-9 for n in (3, 5, 7, 9, 11))
    c = all(abs(d[n]["decay_along_a_normal"] + 2) < 0.15 for n in range(3, 9)) and all(abs(d[n]["decay_through_a_corner"] + 4) < 0.15 for n in (4, 6, 8)) \
        and all(abs(d[n]["decay_through_a_corner"] + 2) < 0.15 for n in (3, 5, 7))
    z = e["twelve_gon_first_zero"]
    dd = abs(d[12]["first_zero_along_a_normal"] / z - 1) < 0.01 and abs(d[12]["first_zero_through_a_corner"] / z - 1) < 0.01 and max(d[12]["size_of_F_there"], d[12]["size_of_F_there_"]) < 1e-9
    judge("O2", a and b and c and dd, f"(a) the sum over sides against a direct integral, largest difference {max(r['largest_difference_of_the_two_ways'] for r in d.values()):.0e}: {a}; "
          f"(b) symmetries (the turn by pi/n changes the even ones by up to {max(d[n]['change_under_a_turn_of_pi_over_n'] for n in (4, 6, 8, 10, 12)):.2f}): {b}; "
          f"(c) decay along a normal {[round(d[n]['decay_along_a_normal'], 2) for n in range(3, 9)]}, through a corner {[round(d[n]['decay_through_a_corner'], 2) for n in range(3, 9)]}: {c}; "
          f"(d) 12-gon first zero {d[12]['first_zero_along_a_normal']:.4f} and {d[12]['first_zero_through_a_corner']:.4f} against {z:.4f}: {dd}", len(d))

    eb = exp["O2b"]
    ok = True
    worst = 0.0
    for n in range(3, 9):
        r = d[n]
        ok &= r["power_along_a_normal"] == eb["power_along_a_normal"] and r["power_through_a_corner"] == eb["power_through_a_corner"][str(n)]
        for a_, b_ in ((r["largest_intensity_times_power_50_to_100_normal"], r["the_same_100_to_200_normal"]), (r["largest_intensity_times_power_50_to_100_corner"], r["the_same_100_to_200_corner"])):
            worst = max(worst, abs(b_ / a_ - 1))
    judge("O2b", ok and worst < eb["tolerance"], f"(amendment 1) intensity times |k|^2 or |k|^4: the largest values over 50 to 100 and 100 to 200 differ by at most {worst:.3f}", 12)

    # O3
    e = exp["O3"]
    g = {r["n"]: r for r in load("waveguides")}
    a = all(abs(g[int(n)]["lowest_free_note"] / v - 1) < 1e-4 for n, v in e["lowest_free_note"].items()) and all(r["spread_of_the_pair"] < 1e-6 and r["third"] > 1.2 * r["lowest_free_note"] for r in g.values()) and len(g) == 10
    ma = [g[n]["free_note_times_area"] for n in range(3, 13)]
    b = rising(ma) and max(ma) < e["disc_free_note_times_area"]
    ratio = [g[n]["drum_over_free"] for n in range(3, 13)]
    c = min(ratio) > 1 and falling(ratio) and min(ratio) > e["disc_ratio"] and abs(ratio[0] - 3) < 1e-3 and abs(ratio[1] - 2) < 1e-3
    judge("O3", a and b and c, f"(a) lowest free note {g[3]['lowest_free_note']:.4f} (triangle), {g[4]['lowest_free_note']:.4f} (square), double for all: {a}; (b) times area "
          f"{[round(x, 3) for x in ma]} below {e['disc_free_note_times_area']:.3f}: {b}; (c) drum over free {[round(x, 4) for x in ratio]} above {e['disc_ratio']:.4f}: {c}", len(g))

    # O4
    e = exp["O4"]
    s = log["surface"]
    f = {r["films"]: r["reflected"] for r in load("films")}
    a = s["largest_departure_from_fresnels_formulas"] < 1e-12 and s["largest_departure_of_power_from_1"] < 1e-12 and abs(s["reflected_at_normal_incidence"] - e["normal_reflectance"]) < 1e-12
    b = abs(s["brewster_degrees"] - e["brewster_degrees"]) < 1e-6 and s["p_reflectance_there"] < 1e-20
    c = abs(s["first_total_reflection_degrees"] - e["critical_degrees"]) < 1e-3 and abs(s["largest_phase_difference_degrees"] - e["largest_phase_difference_degrees"]) < 1e-3 \
        and abs(s["at_degrees"] - e["at_degrees"]) < 1e-3 and s["smallest_reflected_amplitude_when_total"] > 1 - 1e-12
    dd = f["one of index sqrt 1.5"] < 1e-12 and abs(f["one of index 1.38"] - e["coated_reflectance"]) < 1e-9 and all(abs(f[f"{N} pairs of 2.3 and 1.38"] - v) < 1e-9 for N, v in e["mirror_stack"].items())
    judge("O4", a and b and c and dd, f"(a) Fresnel's formulas from the boundary conditions, power kept, {s['reflected_at_normal_incidence']:.4f} at normal incidence: {a}; (b) Brewster "
          f"{s['brewster_degrees']:.4f}: {b}; (c) total beyond {s['first_total_reflection_degrees']:.4f}, phase difference at most {s['largest_phase_difference_degrees']:.4f} at {s['at_degrees']:.3f}: {c}; "
          f"(d) films {[round(v, 6) for v in f.values()]}: {dd}", len(f) + len(load("fresnel")))

    # O5
    e = exp["O5"]
    p = load("polarisers")
    a = all(abs(next(r["power_kept"] for r in p if r["polarisers"] == int(N) + 1 and r["step_degrees"] < 90) - v) < 1e-12 for N, v in e["polarisers"].items()) \
        and next(r["power_kept"] for r in p if r["step_degrees"] == 90.0) < 1e-30
    b = log["wave_plates_largest_error"] < 1e-12
    ph = {r["solid"]: r for r in load("geometric_phase")}
    c = len(ph) == 5 and all(abs(ph[k]["smallest_phase"] - v) < 1e-9 and abs(ph[k]["largest_phase"] - v) < 1e-9 for k, v in e["phase_round_a_face"].items())
    judge("O5", a and b and c, f"(a) polarisers {[round(r['power_kept'], 6) for r in p]}: {a}; (b) wave plates as rotations, largest error {log['wave_plates_largest_error']:.0e}: {b}; "
          f"(c) phase round every face {[round(ph[k]['largest_phase'], 6) for k in e['phase_round_a_face']]}: {c}", len(p) + len(ph))

    # O6
    e = exp["O6"]
    r = {x["reflections_inside"]: x for x in load("rainbow")}
    a = abs(r[1]["extreme_angle_degrees"] - e["rainbow_degrees"]["primary"]) < 1e-3 and abs(r[2]["extreme_angle_degrees"] - e["rainbow_degrees"]["secondary"]) < 1e-3
    c = load("resonators")
    b = len(c) > 100 and all(x["stays_near"] == x["predicted"] for x in c)
    judge("O6", a and b, f"(a) rainbows at {r[1]['extreme_angle_degrees']:.4f} and {r[2]['extreme_angle_degrees']:.4f} degrees: {a}; (b) {len(c)} resonators, "
          f"{sum(x['stays_near'] for x in c)} stable, all as 0 < g1 g2 < 1 says: {b}", len(r) + len(c))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
