"""Stop 21 judge: checks data/diffgeo against docs/stop-21-predictions.md and data/expected/stop-21.json."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/diffgeo")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-21.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))
    pi = math.pi

    # V1
    G = load("group_curvature")
    bad_a, bad_b = [], []
    for g in G:
        d = g["dimension"]
        if g["ricci_error"] > 1e-8 or abs(g["scalar_curvature"] - d / 4) > 1e-8 or d != g["stop2_dimension"] or g["rank_found"] != g["stop2_rank"]:
            bad_a.append(g["algebra"])
        top = 1 / (4 * g["stop2_dual_coxeter_number"])
        if g["stop2_short_roots"]:
            m = 3 if g["algebra"] == "G2" else 2
            want = [(top / m, g["stop2_short_roots"] // 2), (top, g["stop2_long_roots"] // 2)]
        else:
            want = [(top, g["stop2_positive_roots"])]
        got = json.loads(g["root_plane_curvatures"])
        ok = len(got) == len(want) and all(abs(a[0] - b[0]) < 1e-8 and a[1] == b[1] for a, b in zip(sorted(got), sorted(want)))
        ok &= (g["torus_plane_curvature"] is None) == (g["stop2_rank"] < 2) and abs(g["torus_plane_curvature"] or 0.0) < 1e-9
        ok &= g["random_planes_smallest"] > -1e-9 and g["random_planes_largest"] < top + 1e-9
        if not ok:
            bad_b.append(g["algebra"])
    M = load("left_invariant_metrics")
    bad_c = []
    for m in M:
        if m["pair"] == "SU(2)/U(1)":
            ok = abs(m["killing_ratio_c"]) < 1e-9 and not m["other_einstein_values"]
            ok &= all(abs(m[f"ricci_on_k_{tag}"] - t / 4) < 1e-9 and abs(m[f"ricci_on_p_{tag}"] - (0.5 - t / 4)) < 1e-9 for t, tag in ((0.5, "t_0_5"), (2, "t_2"), (3, "t_3")))
        else:
            num, den, tstr = exp["second_einstein"][m["pair"]]
            c, tstar = num / den, float(Fraction(tstr))
            ok = abs(m["killing_ratio_c"] - c) < 1e-9 and m["killing_ratio_spread"] < 1e-9 and abs(tstar - c / (2 - c)) < 1e-12
            for t, tag in ((0.5, "t_0_5"), (2, "t_2")):
                ok &= abs(m[f"ricci_on_k_{tag}"] - (c + t * t * (1 - c)) / (4 * t)) < 1e-9 and abs(m[f"ricci_on_p_{tag}"] - (0.5 - t / 4)) < 1e-9 and m[f"spread_{tag}"] < 1e-9
            ok &= len(m["other_einstein_values"]) == 1 and abs(m["other_einstein_values"][0] - tstar) < 1e-9 and m["einstein_spread_there"] < 1e-9
        ok &= abs(m["gap_at_1"]) < 1e-9
        if not ok:
            bad_c.append(m["pair"])
    judge("V1", not bad_a and not bad_b and not bad_c and len(G) == exp["groups"]["count"] and len(M) == 8,
          f"(a) {len(G) - len(bad_a)} of {len(G)} groups: Ricci = metric/4 (largest error {max(g['ricci_error'] for g in G):.1e}), dimensions and ranks of stop 2; "
          f"(b) root planes at 1/(4h) and its half or third with stop 2's counts, torus planes flat, random planes within the range (failures {bad_b}); "
          f"(c) Ricci of the scaled metrics and the second Einstein value "
          f"{[(m['pair'], str(Fraction(m['other_einstein_values'][0]).limit_denominator(100))) for m in M if m['other_einstein_values']]} (failures {bad_c})", len(G) + len(M))

    # V2
    S = load("symmetric_spaces")
    bad = {k: [] for k in "abcdef"}
    for s in S:
        n = s["n"]
        if s["stop2_rows_matching"] != 1 or s["bracket_inclusion_error"] > 1e-9 or s["involution_error"] > 1e-9:
            bad["a"].append(s["space"])
        if s["ricci_error"] > 1e-8:
            bad["b"].append(s["space"])
        want_rank = exp["symmetric_spaces"]["ranks"].get(s["space"], 1)
        if s["rank"] != want_rank or s["rank_predicted"] != want_rank or (s["rank"] == s["algebra_rank"]) != s["stop2_split"]:
            bad["c"].append(s["space"])
        if s["family"] == "sphere":
            top, low = 1 / (2 * (n - 1)), 1 / (2 * (n - 1))
        elif s["family"] == "complex projective":
            top = 1 / (n + 1)
            low = top if n == 1 else top / 4
        elif s["family"] == "quaternionic projective":
            top = 1 / (2 * (n + 2))
            low = top if n == 1 else top / 4
        elif s["family"] == "octonionic projective":
            top, low = 1 / 18, 1 / 72
        else:
            top, low = None, 0.0
        ok = abs(s["smallest_curvature"] - low) < 1e-6 and (top is None or abs(s["largest_curvature"] - top) < 1e-6)
        if top is None:
            ok &= s["flat_plane_curvature"] is not None and abs(s["flat_plane_curvature"]) < 1e-9
        if not ok:
            bad["d"].append(s["space"])
        if s["rank_predicted"] == 1 and (s["closed_geodesic_length"] is None or abs(s["closed_geodesic_length"] - 2 * pi / math.sqrt(top)) > 1e-6):
            bad["e"].append(s["space"])
        if s["centre_of_k"] != s["stop2_centre_dim"] or (s["stop2_hermitian"] and not (s["centre_of_k"] == 1 and s["complex_structure_error"] < 1e-8 and s["invariance_error"] < 1e-8)) \
                or (not s["stop2_hermitian"] and s["centre_of_k"] != 0):
            bad["f"].append(s["space"])
    rank_one = sum(1 for s in S if s["rank_predicted"] == 1)
    judge("V2", not any(bad.values()) and len(S) == exp["amendment_1"]["symmetric_spaces"] and rank_one == exp["amendment_1"]["rank_one"],
          f"{len(S)} spaces, {rank_one} of rank 1 (the text's 26 and 16 were mis-added: amendment 1): (a) one row of stop 2 each, brackets as they should; "
          f"(b) Ricci = metric/2 (largest error {max(s['ricci_error'] for s in S):.1e}); (c) ranks, and rank = algebra's rank exactly where stop 2 says split; "
          f"(d) curvature ranges; (e) closed geodesics of length 2 pi / sqrt(K); (f) complex structures on the {sum(1 for s in S if s['stop2_hermitian'])} hermitian rows "
          f"(failures {{k: v for k, v in bad.items() if v}})".replace("{k: v for k, v in bad.items() if v}", str({k: v for k, v in bad.items() if v})), len(S))

    # V3
    B = load("gauss_bonnet")
    bad_a = [b["surface"] for b in B if abs(b["total_curvature"] - b["expected_total"]) > 1e-8 or (b["euler_characteristic"] == 0 and abs(b["total_absolute_curvature"] - 8 * pi) > 1e-8)]
    T = load("triangles")
    wrap = lambda x: (x + pi) % (2 * pi) - pi
    rand = [t for t in T if t["source"].startswith("random")]
    bad_b = [t["source"] for t in rand if abs(wrap(t["turn"] - t["orientation"] * t["angle_sum_minus_pi"])) > 1e-8 or t["closing_error"] > 1e-8
             or (t["model"] == "hyperbolic" and t["angle_sum_minus_pi"] >= 0)]
    grp = [t for t in T if not t["source"].startswith("random")]
    kind_of = {"sphere": "finite", "plane": "flat", "hyperbolic": "hyperbolic compact"}
    bad_c = [t["source"] for t in grp if abs(t["turn"] - t["predicted"]) > 1e-8 or kind_of[t["model"]] not in t["source"] or t["orientation"] != 1.0
             or (t["group_order"] and abs(t["turn"] * t["group_order"] - 4 * pi) > 1e-8)]
    X = load("surface_curvature")
    bad_d = [x["surface"] for x in X if abs(x["turn_times_6_faces_over_2_pi"] - x["euler_characteristic"]) > 1e-8]
    judge("V3", not bad_a and not bad_b and not bad_c and not bad_d and len(B) == 4 and len(rand) == 40 and len(grp) == 50 and len(X) == 5,
          f"(a) total curvature 4 pi on 3 ellipsoids, 0 and 8 pi on the torus (largest error {max(abs(b['total_curvature'] - b['expected_total']) for b in B):.1e}); "
          f"(b) turn = angle sum - pi on {len(rand)} random triangles (failures {bad_b}); (c) {len(grp)} groups of rank 3 "
          f"({sum(1 for t in grp if t['model'] == 'sphere')} finite, {sum(1 for t in grp if t['model'] == 'plane')} flat, {sum(1 for t in grp if t['model'] == 'hyperbolic')} hyperbolic) "
          f"(failures {bad_c}); (d) surfaces X(p): {[(x['surface'], round(x['turn_times_6_faces_over_2_pi'], 6)) for x in X]} (failures {bad_d})",
          len(B) + len(T) + len(X))

    # V4
    H = load("hopf_polytopes")
    hl = log["hopf"]
    ok_a = max(hl["map_onto_unit_sphere_error"], hl["vertical_derivative"], hl["horizontal_stretch_minus_2"]) < 1e-9
    ok_b = len(hl["linking_numbers"]) == 10 and all(abs(abs(x) - 1) < 1e-6 for x in hl["linking_numbers"]) and len({x > 0 for x in hl["linking_numbers"]}) == 1
    bad_c = []
    for h in H:
        name, pts, each = exp["hopf"][h["polytope"]][str(h["axis_order"])]
        if h["stop1_shape_with_these_distances"] != name or h["image_points"] != pts or h["vertices_over_each_point"] != [each]:
            bad_c.append((h["polytope"], h["axis_order"]))
    ok_d = hl["great_decagons"] == exp["hopf"]["great_decagons"] and hl["axes"] == 6 and hl["decagons_per_axis"] == [12] and hl["each_family_covers_all_vertices_once"] and hl["each_decagon_in_a_plane"]
    judge("V4", ok_a and ok_b and not bad_c and ok_d and len(H) == 5,
          f"(a) onto the unit sphere, fibre direction killed, horizontal vectors doubled (errors below {max(hl['map_onto_unit_sphere_error'], hl['vertical_derivative'], hl['horizontal_stretch_minus_2']):.0e}); "
          f"(b) linking numbers of 10 pairs of fibres all {round(hl['linking_numbers'][0])}: {ok_b}; (c) images "
          f"{[(h['polytope'], h['axis_order'], h['stop1_shape_with_these_distances'], h['image_points'], h['vertices_over_each_point'][0]) for h in H]} (failures {bad_c}); "
          f"(d) {hl['great_decagons']} great decagons, 12 for each of {hl['axes']} axes: {ok_d}", len(H) + 10)

    # V5
    K = load("torus_curves")
    bad = [(k["p"], k["q"]) for k in K if k["total_curvature"] <= k["two_pi_min_p_q"] or abs(abs(k["linking_with_pushed_copy"]) - k["p_times_q"]) > 1e-6
           or abs(k["writhe_plus_twist"] - k["linking_with_pushed_copy"]) > 1e-3]
    same_sign = len({k["linking_with_pushed_copy"] > 0 for k in K}) == 1
    judge("V5", not bad and same_sign and len(K) == 8,
          f"{len(K)} curves: (a) total curvature / pi {[round(k['total_curvature'] / pi, 3) for k in K]} above 2 min(p, q); (b) linking numbers "
          f"{[round(k['linking_with_pushed_copy']) for k in K]}; (c) writhe + twist differs from them by at most {max(abs(k['writhe_plus_twist'] - k['linking_with_pushed_copy']) for k in K):.1e} (failures {bad})", len(K))

    # V6
    O = load("moment_map")
    V = load("projective_volumes")
    worst = max(abs(o["z"]) for o in O)
    judge("V6", worst <= exp["moment_map"]["standard_errors"] and sorted({o["n"] for o in O}) == exp["moment_map"]["n"] and max(v["relative_difference"] for v in V) < 1e-12 and len(V) == 9,
          f"(a) {len(O)} statistics for n = 1 to 4, largest deviation {worst:.2f} standard errors; (b) pi^n/n! = stop 6's area / 2 pi for n = 1 to 9 "
          f"(largest relative difference {max(v['relative_difference'] for v in V):.1e})", len(O) + len(V))

    # V7
    Y = load("closed_geodesics")
    rest = [y for y in Y if y["label"] != "3-sphere"]
    bad = [y["class"] for y in rest if abs(y["shortest_closed_geodesic"] - y["two_pi_over_largest_order"]) > 1e-9
           or abs(y["shortest_over_pi"] - float(Fraction(exp["systole_over_pi"][y["label"]]))) > 1e-9]
    judge("V7", not bad and len(rest) == 41 and len(Y) == 42,
          f"{len(rest)} classes: shortest closed geodesic = 2 pi / largest element order = the predicted value for each label (failures {bad}); "
          f"values / pi: {sorted({round(y['shortest_over_pi'], 4) for y in rest})}", len(rest))

    (OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
