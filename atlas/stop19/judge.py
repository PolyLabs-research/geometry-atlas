"""Stop 19 judge: compare data/complex with data/expected/stop-19.json. A check on no rows fails.

  uv run python -m atlas.stop19.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/complex")
exp = json.loads(Path("data/expected/stop-19.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
PM, PZ, ZV, ZZ, EF, RS = (load(x) for x in ("polygon_maps", "polynomial_zeros", "zeta_values", "zeta_zeros", "explicit_formula", "riemann_surfaces"))
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


pm = {p["n"]: p for p in PM}
bad = [p["n"] for p in PM if p["largest_deviation_from_straight"] > exp["polygons"]["straightness"] or abs(p["corner_distance_by_quadrature"] / p["corner_distance_formula"] - 1) > 1e-9
       or p["side_times_stop1_circumradius"] is None or abs(p["side_times_stop1_circumradius"] / p["corner_distance_formula"] - 1) > 1e-9]
R = [p["corner_distance_formula"] for p in PM]
judge("W1", not bad and [p["n"] for p in PM] == exp["polygons"]["n"] and abs(pm[3]["corner_distance_formula"] - exp["polygons"]["R_3"]) < 1e-5
      and abs(pm[4]["corner_distance_formula"] - exp["polygons"]["R_4"]) < 1e-9 and all(a > b > 1 for a, b in zip(R, R[1:])),
      f"n = 3 to 12: arcs go to straight segments (largest deviation {max(p['largest_deviation_from_straight'] for p in PM):.1e}); corner distance by quadrature = the Gamma formula; "
      f"R(3) = {pm[3]['corner_distance_formula']:.5f}, R(4) = {pm[4]['corner_distance_formula']:.10f}; decreasing towards 1; side x stop 1's circumradius = R (failures {bad})", len(PM))
nineteen = [z for z in PZ if z["stop17_group"] is not None]
lehmer = next(z for z in PZ if z["stop17_group"] is None)
undefined = [z["polynomial"] for z in nineteen if z["winding_number_radius_1"] is None]
wrong = [z["polynomial"] for z in nineteen if z["winding_number_radius_1"] is not None and z["winding_number_radius_1"] != z["zeros_inside_unit_circle"]]
hull_bad = [z["polynomial"] for z in PZ if not z["critical_points_in_hull"]]
cyc = [z for z in nineteen if abs(z["mahler_measure"] - 1) < 1e-9]
low = [z["polynomial"] for z in nineteen if z not in cyc and z["mahler_measure"] <= exp["mahler"]["others_above"]]
mahler_ok = sorted(z["polynomial"] for z in cyc) == sorted(exp["mahler"]["cyclotomic_among_19"]) and not low and abs(lehmer["mahler_measure"] - exp["lehmer"]["mahler_measure"]) < 1e-9
judge("W2", not undefined and not wrong and not hull_bad and mahler_ok,
      f"(a) winding number = zeros inside for {len(nineteen) - len(undefined) - len(wrong)} of 19; undefined for {undefined} (zeros on the circle); (b) critical points in the hull "
      f"(failures {hull_bad}); (c) Mahler measure 1 for {len(cyc)}, others above 1.17628 (failures {low}), Lehmer's {lehmer['mahler_measure']:.10f}: {mahler_ok}", len(PZ))
others_ok = all(z["winding_number_radius_1"] == z["zeros_inside_unit_circle"] for z in nineteen if z not in cyc)
cyc_ok = all(z["winding_number_radius_0_99"] == 0 and z["winding_number_radius_1_01"] == z["degree"] for z in cyc)
judge("W2b", others_ok and cyc_ok and len(cyc) == 3, f"(amendment) the other 16: winding = zeros inside: {others_ok}; the 3 cyclotomic: winding 0 at radius 0.99 and the degree at 1.01: {cyc_ok}", len(nineteen))
vals = [v for v in ZV if v["expected"] is not None]
fe = next(v for v in ZV if v["expected"] is None)["relative_error"]
zeros = [z["height"] for z in ZZ]
first_bad = [k + 1 for k, (a, b) in enumerate(zip(zeros, exp["first_zeros"])) if abs(a - b) > 1e-5]
zl = log["zeta"]
counts_ok = zl["sign_changes"] == {k: v for k, v in exp["zeros_up_to"].items()} and all(abs(zl["zeros_by_argument_principle"][k] - v) < 1e-6 for k, v in exp["zeros_up_to"].items())
judge("W3", all(v["relative_error"] < 1e-12 for v in vals) and fe < 1e-9 and not first_bad and counts_ok,
      f"(a) five special values to {max(v['relative_error'] for v in vals):.1e}; functional equation to {fe:.1e} (predicted 1e-9); (b) first ten zeros (mismatches {first_bad}); "
      f"(c) sign changes {zl['sign_changes']}; (d) argument principle {zl['zeros_by_argument_principle']}", len(ZV) + len(ZZ))
ee = exp["explicit_formula"]
bad = [e["x"] for e in EF if e["relative_error_with_zeros"] >= ee["relative_error_below"] or e["relative_error_without_zeros"] < ee["zeros_improve_by_at_least"] * e["relative_error_with_zeros"]]
judge("W4", not bad and [e["x"] for e in EF] == ee["x"], f"relative error with the {EF[0]['zeros_used']} zeros {[f'{e['relative_error_with_zeros']:.1e}' for e in EF]}, "
      f"without them {[f'{e['relative_error_without_zeros']:.1e}' for e in EF]} (failures {bad})", len(EF))
bad = [r["equation"] for r in RS if r["genus"] != exp["riemann_surfaces"][r["equation"]][0] or not r["genus_is_whole"] or not r["connected"]
       or (exp["riemann_surfaces"][r["equation"]][1] is not None and r["group_order"] != exp["riemann_surfaces"][r["equation"]][1])]
judge("W5", not bad and len(RS) == 14, f"14 equations: genus {[r['genus'] for r in RS]}, group orders {[r['group_order'] for r in RS]} (failures {bad})", len(RS))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
