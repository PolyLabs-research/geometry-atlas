"""Stop 44 judge: every prediction of docs/stop-44-predictions.md against data/probability/."""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/probability")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-44.json"))
    log = json.load(open(OUT / "build_log.json"))

    w = {r["graph"]: r for r in load("walks")}
    a = len(w) == 23 and all(Fraction(w[k]["return_time"]) == v for k, v in exp["P1"]["return_time"].items()) and all(r["quotient_equals_full_solve"] in (True, None) for r in w.values())
    b = all(w[k]["commute_equals_2E_times_stop35_resistance"] for k in exp["P1"]["hitting_to_farthest"])
    far = {k: max(json.loads(w[k]["hitting_by_distance"]).items(), key=lambda kv: int(kv[0]))[1] for k in exp["P1"]["hitting_to_farthest"]}
    b = b and all(far[k] == [v] for k, v in exp["P1"]["hitting_to_farthest"].items())
    cv = {r["solid"]: r for r in load("cover_times")}
    c = abs(cv["tetrahedron"]["cover_time"] - 5.5) < 1e-12 and all(r["at_least"] <= r["cover_time"] <= r["at_most"] for r in cv.values())
    judge("P1", a and b and c, f"(a) return times equal the corners for all 23: {a}; (b) farthest {far}, commute = 2E R: {b}; (c) cover times {[(k, round(r['cover_time'], 6)) for k, r in cv.items()]} within Matthews's bounds: {c}", len(w) + len(cv))

    bl = load("ballot")
    a = len(bl) > 0 and all(r["equals_a_minus_b_over_a_plus_b"] for r in bl)
    p = log["polya"]
    b = abs(p["u_by_integral"] - p["u_watson"]) < 1e-7 and abs(p["return_chance"] - exp["P2"]["recalled"]) < 1e-7
    judge("P2", a and b, f"(a) {len(bl)} ballots: {a}; (b) u {p['u_by_integral']:.10f} against Watson's {p['u_watson']:.10f}; return chance {p['return_chance']:.9f}: {b}", len(bl) + 1)

    bf = load("buffon")
    mw = load("mean_widths")
    a = len(bf) == 11 and all(abs(r["chance_of_meeting_a_line"] - r["expected"]) < 4 * r["standard_error"] for r in bf)
    b = len(mw) == 5 and all(abs(r["mean_width"] - r["twice_stop25_mean_curvature_radius"]) < 4 * r["standard_error"] for r in mw) and abs(exp["P3"]["mean_width"]["cube"] - 1.5) < 1e-12
    judge("P3", a and b, f"(a) needle and polygons within {max(abs(r['chance_of_meeting_a_line'] - r['expected']) / r['standard_error'] for r in bf):.2f} standard errors: {a}; (b) mean widths within "
          f"{max(abs(r['mean_width'] - r['twice_stop25_mean_curvature_radius']) / r['standard_error'] for r in mw):.2f} standard errors of twice stop 25's radius: {b}", len(bf) + len(mw))

    be = load("berry_esseen")
    ok = len(be) == 5 and all(r["largest_distance_over_bound_n_1_to_50"] < 1 and abs(r["sqrt_n_distance_at_50"] / r["half_jump_limit"] - 1) < 0.03 for r in be)
    judge("P4", ok, f"largest distance over the bound {[round(r['largest_distance_over_bound_n_1_to_50'], 3) for r in be]}; sqrt n distance at 50 over the half jump {[round(r['sqrt_n_distance_at_50'] / r['half_jump_limit'], 4) for r in be]}", len(be))

    ur = load("polya_urn")
    u = log["urn"]
    ok = len(ur) == 30 and all(r["all_equal_to_1_over_n_plus_1"] for r in ur) and abs(u["mean_share"] - 2 / 3) < 4 * u["standard_error"] and abs(u["variance"] / u["beta_variance"] - 1) < 0.03
    judge("P5", ok, f"uniform for n = 1 to 30; share {u['mean_share']:.5f} (standard error {u['standard_error']:.5f}), variance {u['variance']:.5f} against 1/18", len(ur) + 1)

    st = load("spanning_trees")
    st_ok = len(st) == 21 and all(abs(r["relative_difference"]) < 1e-9 for r in st) and int([r for r in st if r["graph"] == "icosahedron"][0]["spanning_trees"]) == 5184000 == int([r for r in st if r["graph"] == "dodecahedron"][0]["spanning_trees"])
    rl = {r["solid"]: r for r in load("reliability")}
    trees = {r["graph"]: int(r["spanning_trees"]) for r in st}
    b = rl["tetrahedron"]["chance_connected_at_half"] == exp["P6"]["tetrahedron_reliability_at_half"] and rl["tetrahedron"]["connected_edge_sets_by_size"][3:] == [16, 15, 6, 1] \
        and all(rl[k]["lowest_coefficient"] == trees[k] for k in rl)
    pc = {(r["solid"], r["p"]): r["chance_connected"] for r in load("percolation")}
    c = all(pc[("icosahedron", p)] > pc[("dodecahedron", p)] for p in (0.3, 0.5, 0.7))
    judge("P6", st_ok and b and c, f"(a) 21 determinants against stop 20's eigenvalues, largest relative difference {max(abs(r['relative_difference']) for r in st):.0e}; 5,184,000 twice: {st_ok}; "
          f"(b) tetrahedron {rl['tetrahedron']['chance_connected_at_half']}, lowest coefficients {[rl[k]['lowest_coefficient'] for k in rl]}: {b}; (c) {[(k, round(v, 4)) for k, v in pc.items()]}: {c}", len(st) + len(rl) + len(pc))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
