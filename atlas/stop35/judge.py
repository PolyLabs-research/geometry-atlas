"""Stop 35 judge: every prediction of docs/stop-35-predictions.md (with amendment 1) against data/potential/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/potential")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-35.json"))
    log = json.load(open(OUT / "build_log.json"))
    rising = lambda xs: all(a < b for a, b in zip(xs, xs[1:]))

    # V1
    e = exp["V1"]
    n = {r["solid"]: r for r in load("networks")}
    res = load("resistances")
    a = all(n[k]["between_neighbours"] == v == n[k]["corners_less_1_over_edges"] for k, v in e["neighbours"].items()) and len(n) == 5
    cube = [r["resistance"] for r in res if r["solid"] == "cube"]
    b = all(n[k]["between_farthest_corners"] == v for k, v in e["opposite"].items()) and cube == e["cube_three"] and all(r["one_value_only"] for r in res)
    c = all(abs(r["sum_as_decimal"] - r["corners_times_sum_of_inverse_stop20_eigenvalues"]) < 1e-9 for r in n.values())
    d = all(n[k]["mean_steps_to_the_farthest_corner"] == v == n[k]["edges_times_resistance"] for k, v in e["steps_to_the_opposite_corner"].items()) \
        and all(json.loads(n[k]["potentials_by_layer"]) == v and n[k]["one_potential_per_layer"] for k, v in e["potentials_by_layer"].items())
    judge("V1", a and b and c and d, f"(a) neighbours {[n[k]['between_neighbours'] for k in n]}: {a}; (b) farthest corners {[n[k]['between_farthest_corners'] for k in n]}, cube {cube}: {b}; "
          f"(c) sums over pairs {[n[k]['sum_over_all_pairs'] for k in n]} as from stop 20's eigenvalues: {c}; (d) mean steps {[n[k]['mean_steps_to_the_farthest_corner'] for k in n]} and the layers' potentials: {d}", len(n) + len(res))

    # V2 (numbers of (c) as amended)
    e = exp["V2"]
    br = {r["n"]: r for r in load("brownian_exits")}
    a = all(abs(br[int(k)]["mean_time_to_leave"] - v) < 4 * br[int(k)]["standard_error"] and abs(br[int(k)]["mean_time_to_leave"] / v - 1) < 0.005
            and abs(br[int(k)]["stop34_largest_u"] - v) < 1e-6 for k, v in e["mean_exit_time"].items())
    b = all(r["largest_departure_from_1_over_n_in_standard_errors"] < 4 for r in br.values())
    c = all(abs(br[int(k)]["through_the_middle_half"] - v) < 4 * br[int(k)]["its_standard_error"] for k, v in e["middle_half"].items()) and e.get("amendment") == 1
    g = load("green_at_the_centre")
    d = len(g) == 10 and all(abs(r["difference"]) < 1e-6 for r in g)
    judge("V2", a and b and c and d, f"(a) mean time to leave {[round(br[k]['mean_time_to_leave'], 5) for k in (3, 4, 6)]} against stop 34's {[round(br[k]['stop34_largest_u'], 5) for k in (3, 4, 6)]}: {a}; "
          f"(b) sides alike (largest departure {max(r['largest_departure_from_1_over_n_in_standard_errors'] for r in br.values()):.1f} standard errors): {b}; (c, amended numbers) middle half "
          f"{[round(br[k]['through_the_middle_half'], 5) for k in (3, 4, 6)]} against {[round(v, 5) for v in e['middle_half'].values()]}: {c}; (d) the centre value against stop 25's conformal radius, "
          f"largest difference {max(abs(r['difference']) for r in g):.0e}: {d}", len(br) + len(g))

    # V3
    e = exp["V3"]
    gr = {r["solid"]: r for r in load("gravity")}
    a = len(gr) == 5 and all(abs(r["difference"]) < 1e-9 for r in gr.values()) and abs(gr["cube"]["potential_at_the_centre"] - e["cube_centre"]) < 1e-8
    ratios = [gr[k]["over_the_ball"] for k in e["order"]]
    b = rising(ratios) and max(ratios) < 1
    c = all(abs(gr[k]["fitted_exponent"] - v) < 0.2 for k, v in e["far_exponent"].items())
    judge("V3", a and b and c, f"(a) centre potential = half inradius times surface potential, largest difference {max(abs(r['difference']) for r in gr.values()):.0e} (with the 16-point rule first "
          f"used: {max(abs(r['with_the_16_point_rule_first_used'] - r['half_inradius_times_surface_potential']) for r in gr.values()):.0e}); cube {gr['cube']['potential_at_the_centre']:.7f}: {a}; "
          f"(b) over the ball, in the predicted order {[round(x, 5) for x in ratios]}: {b}; (c) exponents {[round(gr[k]['fitted_exponent'], 3) for k in e['far_exponent']]}: {c}", len(gr))

    # V4
    e = exp["V4"]
    ch = {r["solid"]: r for r in load("charges")}
    a = all(abs(ch[k]["energy"] - v) < 1e-9 for k, v in e["energies"].items()) and len(ch) == 5
    b = all(abs(ch[k]["energy_less_the_least"]) < 1e-6 for k in e["minimal"]) and all(ch[k]["energy_less_the_least"] > 1e-6 for k in e["saddles"])
    c = all(r["largest_force_along_the_sphere"] < 1e-10 and r["zero_directions_on_the_sphere"] == 3 for r in ch.values()) \
        and all(ch[k]["negative_directions"] == 0 for k in e["minimal"]) and all(ch[k]["negative_directions"] >= 1 for k in e["saddles"])
    lc = log["charges"]
    d = abs(lc["antiprism_energy"] - e["recalled_minima"]["8"]) < 1e-6 and lc["descent_from_the_shaken_dodecahedron_ends_at"] < ch["dodecahedron"]["energy"] \
        and lc["descent_from_the_shaken_dodecahedron_ends_at"] > e["recalled_minima"]["20"] - 1e-6
    judge("V4", a and b and c and d, f"(a) energies as predicted: {a}; (b) above the recalled least by {[round(ch[k]['energy_less_the_least'], 6) for k in ch]}: {b}; (c) at rest; negative directions "
          f"{[ch[k]['negative_directions'] for k in ch]}: {c}; (d) twisted cube {lc['antiprism_energy']:.6f}; descent from the dodecahedron ends at {lc['descent_from_the_shaken_dodecahedron_ends_at']:.6f}: {d}", len(ch) + 2)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
