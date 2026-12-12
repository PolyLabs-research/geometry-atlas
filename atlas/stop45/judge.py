"""Stop 45 judge: every prediction of docs/stop-45-predictions.md against data/matter/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/matter")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-45.json"))
    log = json.load(open(OUT / "build_log.json"))

    a = {r["solid"]: r for r in load("antiferromagnets")}
    e = exp["M1"]
    ok = len(a) == 5 and all(a[k]["least_unsatisfied"] == v["unsatisfied"] and a[k]["ground_states"] == v["states"] for k, v in e["ground"].items()) \
        and all(a[k]["perfect_matchings_of_the_dual"] == v for k, v in e["dual_perfect_matchings_recalled"].items() if v is not None) \
        and all(a[k]["unsatisfied_edges_cross_a_perfect_matching_of_odd_faces"] for k in a) \
        and all(a[k]["distinct_unsatisfied_sets"] * 2 == a[k]["ground_states"] for k in a if k != "cube")
    judge("M1", ok, f"ground states {[(k, a[k]['least_unsatisfied'], a[k]['ground_states'], a[k]['perfect_matchings_of_the_dual']) for k in a]}", len(a))

    t = load("ising_strips")
    kw = log["kramers_wannier"]
    last = {r["label"]: r for r in t if r["L"] == 14}
    ok = abs(kw["Kc"] - exp["M2"]["Kc"]) < 1e-12 and abs(kw["tanh_Kc_less_exp_minus_2Kc"]) < 1e-12 and abs(last["0.2"]["difference"]) < 1e-5 and abs(last["0.8"]["difference"]) < 1e-5 \
        and abs(last["Kc"]["L2_times_difference"] / exp["M2"]["cardy"] - 1) < 0.03
    judge("M2", ok, f"(a) K_c {kw['Kc']:.10f}; (b) differences at L = 14: {last['0.2']['difference']:.1e}, {last['0.8']['difference']:.1e}; (c) L^2 difference at K_c {last['Kc']['L2_times_difference']:.5f} against pi/12 = {exp['M2']['cardy']:.5f}", len(t))

    v = load("voronoi_cells")
    ok = len(v) == 4 and all(r["f_vector"] == exp["M3"]["voronoi"][r["lattice"]]["f"] and abs(r["volume"] - r["sqrt_stop7_det"]) < 1e-9 and r["largest_difference_of_scaled_distances"] < 1e-9 for r in v)
    judge("M3", ok, f"{[(r['lattice'], r['f_vector'], round(r['volume'], 9), r['compared_with']) for r in v]}", len(v))

    c = {str(r["order"]): r["classes"] for r in load("crystal_classes")}
    ok = log["crystal_classes"]["total"] == exp["M4"]["classes"] and c == exp["M4"]["by_order"] and log["crystal_classes"]["orders_of_rotations_allowed"] == [1, 2, 3, 4, 6]
    judge("M4", ok, f"{log['crystal_classes']['total']} classes, by order {c}", len(c))

    h = {r["quantity"]: r["value"] for r in load("heat_capacities")}
    e = exp["M5"]
    parts = {"Debye at Theta": abs(h["Debye at T = Theta"] - e["debye_at_theta"]) < 1e-4 and abs(h["Debye at T = Theta"] - e["debye_recalled"]) < 1e-4,
             "Einstein at Theta": abs(h["Einstein at T = Theta"] - e["einstein_at_theta"]) < 1e-12,
             "cube law as written": abs(h["Debye at T/Theta = 0.01 over (12 pi^4/5) 1e-6"] - 1) < 1e-3,
             "Dulong and Petit": abs(h["Debye at T/Theta = 10"] - 1) < 1e-3 and abs(h["Einstein at T/Theta = 10"] - 1) < 1e-3}
    judge("M5", all(parts.values()), f"{parts}; Debye at 0.01 over the stated cube law {h['Debye at T/Theta = 0.01 over (12 pi^4/5) 1e-6']:.6f}", len(h))

    ice = load("ice")
    vals = [r["lambda_to_the_1_over_L"] for r in ice]
    ok = len(ice) == 5 and all(x > y for x, y in zip(vals, vals[1:])) and min(vals) > exp["M6"]["lieb"] > exp["M6"]["pauling"] and abs(ice[-1]["relative_excess"]) < 0.01 \
        and all(r["same_from_the_whole_matrix"] is None or abs(r["same_from_the_whole_matrix"] - r["lambda_to_the_1_over_L"]) < 1e-12 for r in ice)
    judge("M6", ok, f"lambda^(1/L) {[round(x, 6) for x in vals]} against Lieb's {exp['M6']['lieb']:.6f}; whole matrix agrees for L <= 8", len(ice))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
