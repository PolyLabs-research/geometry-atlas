"""Stop 41 judge: every prediction of docs/stop-41-predictions.md against data/control/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/control")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-41.json"))
    log = json.load(open(OUT / "build_log.json"))

    # S1
    n = load("networks")
    rates = {r["graph"]: r["relative_difference"] for r in n}
    a = len(n) == 23 and all(r["edges"] == r["stop20_edges"] for r in n) and all(abs(v) < 1e-3 for v in rates.values())
    simplices = [r for r in n if r["simplex_one_step_spread"] is not None]
    others = [r for r in n if r["simplex_one_step_spread"] is None]
    b = len(simplices) == 6 and len(others) == 17 and all(r["simplex_one_step_spread"] < 1e-12 for r in simplices) \
        and all(abs(r["best_step_contraction_measured"] / r["best_step_contraction_expected"] - 1) < 1e-3 for r in others) and all(r["growth_with_too_long_steps"] > 1 for r in n)
    worst = sorted(rates.items(), key=lambda kv: -abs(kv[1]))[:4]
    judge("S1", a and b, f"(a) decay rates against stop 20's lambda_2: largest relative differences {[(k, float(f'{v:.1e}')) for k, v in worst]} (the tolerance is 1e-3): {a}; "
          f"(b) best steps within {max(abs(r['best_step_contraction_measured'] / r['best_step_contraction_expected'] - 1) for r in others):.1e}, simplices in one step, too long steps grow: {b}", len(n))

    # S2
    a = all(r["single_corner_rank"] == r["stop20_distinct_eigenvalues"] == exp["S2"]["single_corner_rank"][r["graph"]] for r in n)
    f = {r["solid"]: r for r in load("fewest_corners")}
    b = len(f) == 5 and all(f[k]["largest_multiplicity"] == v and f[k]["sets_that_steer"] > 0 and f[k]["smaller_sets_that_steer"] == 0 and f[k]["exact_kalman_rank_of_that_set"] == f[k]["corners"]
                            for k, v in exp["S2"]["fewest_corners"].items())
    judge("S2", a and b, f"(a) single-corner ranks equal the distinct eigenvalues for all 23: {a}; (b) fewest corners {[(k, f[k]['largest_multiplicity'], f[k]['sets_that_steer']) for k in f]}, none smaller: {b}", len(n) + len(f))

    # S3
    r = log["routh"]
    a = r["disagree"] == 0 and r["agree"] + r["skipped_near_the_axis"] == 10000 and r["agree"] > 0
    b = r["kharitonov_counterexamples"] == 0 and r["kharitonov_families_with_four_stable"] > 0
    sh = {x["degree"]: x for x in load("stable_share")}
    c = sh[2]["share_stable"] == 1.0 and all(abs(sh[d]["share_stable"] - exp["S3"]["fraction_stable"][str(d)]) < 4 * sh[d]["standard_error"] for d in (3, 4))
    judge("S3", a and b and c, f"(a) Routh against roots: {r['agree']} agree, {r['disagree']} disagree: {a}; (b) {r['kharitonov_families_with_four_stable']} families with four stable Kharitonov polynomials, "
          f"{r['kharitonov_counterexamples']} with an unstable member: {b}; (c) shares {[(d, sh[d]['share_stable']) for d in (2, 3, 4)]}: {c}", 10000 + 200 + 3)

    # S4
    e = exp["S4"]
    pd = log["pendulum"]
    a = all(abs(pd["P"][i][j] - e["P"][i][j]) < 1e-12 for i in range(2) for j in range(2)) and all(abs(pd["K"][i] - e["K"][i]) < 1e-12 for i in range(2)) \
        and all(abs(x - y) < 1e-12 for x, y in zip(sorted(pd["poles"]), sorted(e["poles"])))
    pe = load("pendulum")
    b = len(pe) == 4 and all(abs(x["angle_at_t_20"]) < 1e-6 for x in pe)
    judge("S4", a and b, f"(a) P, K, roots: {a}; (b) angles at t = 20 {[float(f'{x[chr(97) + 'ngle_at_t_20']:.1e}') for x in pe]}: {b}", len(pe) + 1)

    # S5
    e = exp["S5"]
    lp = log["loop"]
    ok = abs(lp["critical_gain"] - e["critical_gain"]) < 1e-9 and abs(lp["phase_crossover_frequency"] - e["crossing_frequency"]) < 1e-9 and abs(lp["real_part_there_over_K"] + 1 / 8) < 1e-12 \
        and round(abs(lp["winding_K4"])) == 0 and round(abs(lp["winding_K12"])) == 2 and lp["right_half_plane_roots_K4"] == 0 and lp["right_half_plane_roots_K12"] == 2 \
        and abs(lp["gain_crossover_K4"] - e["gain_crossover_at_K4"]) < 1e-6 and abs(lp["phase_margin_K4"] - e["phase_margin_degrees_at_K4"]) < 1e-6 and abs(lp["gain_margin_K4"] - 2) < 1e-6
    judge("S5", ok, f"critical gain {lp['critical_gain']:.10f}, crossing at {lp['phase_crossover_frequency']:.9f}; windings {lp['winding_K4']:.3f}, {lp['winding_K12']:.3f}; "
          f"phase margin {lp['phase_margin_K4']:.6f}, gain margin {lp['gain_margin_K4']:.6f}", 1)

    # S6
    e = exp["S6"]
    rc = load("riccati")
    km = log["kalman"]
    ok = len(rc) == 21 and all(x["equals_F_2k_plus_2_over_F_2k_plus_1"] and x["prior_variance"] == e["riccati_iterates"][x["k"]] for x in rc) \
        and abs(rc[-1]["as_decimal"] - e["prior_variance"]) < 1e-12 and abs(km["gain_after_60_steps"] - e["gain"]) < 1e-12 \
        and abs(km["mean_squared_error_after_update"] / e["posterior_variance"] - 1) < 0.02
    judge("S6", ok, f"Riccati iterates as Fibonacci ratios to k = 20; gain {km['gain_after_60_steps']:.12f}; mean squared error {km['mean_squared_error_after_update']:.4f} against {e['posterior_variance']:.4f}", len(rc) + 1)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
