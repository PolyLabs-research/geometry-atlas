"""Stop 32 judge: every prediction of docs/stop-32-predictions.md against data/gentopology/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/gentopology")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-32.json"))
    log = json.load(open(OUT / "build_log.json"))

    # G1
    e = exp["G1"]
    c = {r["n"]: r for r in load("topology_counts")}
    a = all([c[n][k] for n in range(1, 7)] == e[j] for k, j in (("topologies", "all"), ("T0", "T0"), ("connected", "connected"),
                                                            ("every_open_set_closed", "every_open_set_closed"), ("points_closed", "T1")))
    a &= [c[n]["up_to_relabelling"] for n in range(1, 6)] == e["classes_n_1_to_5"] and [c[n]["T0_up_to_relabelling"] for n in range(1, 6)] == e["T0_classes_n_1_to_5"]
    o = load("open_set_counts")
    cnt = lambda n, k: next((r["topologies"] for r in o if r["n"] == n and r["open_sets"] == k), 0)
    b = {str(r["open_sets"]): r["topologies"] for r in o if r["n"] == 3} == e["open_sets_n_3"]
    b &= all(cnt(int(n), 3) == v for n, v in e["exactly_3_open_sets"].items()) and all(cnt(int(n), 4) == v for n, v in e["exactly_4_open_sets"].items())
    for n, (size, many) in e["largest_non_discrete_[open_sets, how_many]"].items():
        sizes = sorted(r["open_sets"] for r in o if r["n"] == int(n))
        b &= sizes[-1] == 2 ** int(n) and sizes[-2] == size and cnt(int(n), size) == many
    cc = [c[n]["as_families_of_subsets"] for n in range(1, 5)] == e["subset_families_n_1_to_4"] and all(c[n]["families_are_the_up_sets"] for n in range(1, 5))
    judge("G1", a and b and cc, f"(a) counts {[c[n]['topologies'] for n in range(1, 7)]}, T0, connected, partitions, classes {[c[n]['up_to_relabelling'] for n in range(1, 6)]}: {a}; "
          f"(b) open sets: {b}; (c) families of subsets {[c[n]['as_families_of_subsets'] for n in range(1, 5)]}: {cc}", len(c) + len(o))

    # G2
    e = exp["G2"]
    k = {r["n"]: r for r in load("kuratowski")}
    a = all(k[n]["never_above_14"] and k[n]["closing_a_seventh_time_gives_the_third_set"] for n in range(1, 7))
    b = all(k[int(n)]["largest_number_of_sets"] == v for n, v in e["largest_by_n"].items()) and all(k[n]["largest_number_of_sets"] < 14 for n in range(1, 7)) \
        and k[7]["largest_number_of_sets"] == 14 and k[7]["topologies"] == e["topologies_on_7_points"]
    line = {r["word"]: r["set"] for r in load("kuratowski_line")}
    named = {"kA": "kA", "iA": "ckcA", "kiA": "kckcA", "ikiA": "ckckckcA", "ikA": "ckckA", "kikA": "kckckA"}
    cc = len(set(line.values())) == 14 == len(line) and all(line[w] == e["line_example"][nm] for nm, w in named.items())
    judge("G2", a and b and cc, f"(a) never above 14 and the identity on 1 to 6 points: {a}; (b) largest by number of points {[k[n]['largest_number_of_sets'] for n in range(1, 8)]}, "
          f"{k[7]['topologies']} topologies on 7 points, {k[7]['topologies_with_a_14_set']} with a 14-set: {b}; (c) the line: {len(set(line.values()))} sets, named ones as predicted: {cc}", len(k) + len(line))

    # G3
    e = exp["G3"]
    p = load("polytope_spaces")
    a = len(p) == 19 and all(r["points"] == r["sum_of_stop10_f_vector"] and r["T0"] and r["connected"] and r["points_removable_by_stongs_rule"] == 0
                             and r["points_left_when_the_body_is_added"] == 1 for r in p)
    by = {r["name"]: r for r in p}
    b = all(by[f"regular {n}-gon"]["open_sets"] == v for n, v in e["open_sets_polygon"].items()) and by["tetrahedron"]["open_sets"] == e["open_sets_tetrahedron"] \
        and by["5-cell"]["open_sets"] == e["open_sets_5_cell"] and by["cube"]["open_sets"] == by["octahedron"]["open_sets"] is not None
    cc = all(r["betti_mod_2_of_the_chains"] == r["stop10_betti_mod_2"] for r in p)
    m = {r["n"]: r for r in load("small_models")}
    d = all(m[int(n)]["with_first_betti_number_above_0"] == v for n, v in e["labelled_T0_with_b1_by_n"].items()) and m[4]["shapes_with_first_betti_number_above_0"] == 1 \
        and all(m[int(n)]["with_second_betti_number_above_0"] == v for n, v in e["labelled_T0_with_b2_by_n"].items()) \
        and m[6]["shapes_with_second_betti_number_above_0"] == 1 and m[6]["all_three_layers_of_two"]
    judge("G3", a and b and cc and d, f"(a) 19 shapes: points = faces, T0, connected, nothing removable, one point left with the body: {a}; (b) open sets (polygons, "
          f"tetrahedron {by['tetrahedron']['open_sets']}, 5-cell {by['5-cell']['open_sets']}, cube = octahedron = {by['cube']['open_sets']}): {b}; (c) Betti numbers as stop 10: {cc}; "
          f"(d) with a hole: {[m[n]['with_first_betti_number_above_0'] for n in range(1, 7)]}, with a void: {[m[n]['with_second_betti_number_above_0'] for n in range(1, 7)]}: {d}", len(p) + len(m))

    # G4
    e = exp["G4"]
    t = load("cantor_two_adic")
    a = len(t) == 10 and all(r["all_strictly_between_one_third_and_1"] for r in t) and log["two_adic"]["two_largest_distances_equal"]
    s = load("cantor_square")
    b = all(r["different_pairs_of_intervals_of_step_k"] == r["intervals_of_step_2k"] for r in s) and len(s) == 5 and log["cantor_square"]["inside_one_ninth_and_9"] \
        and 1 / 9 <= s[-1]["smallest_ratio_of_squared_distance_to_distance"] and s[-1]["largest_ratio_of_squared_distance_to_distance"] <= 9
    en = load("staircase_ends")
    cc = len(en) == 12 and all(r["values_hit"] == r["fractions_k_over_2_to_the_n"] and r["inner_ones_hit_twice"] and r["the_two_outer_ones_hit_once"] for r in en)
    h = load("hilbert_orders")
    pts = {r["t"]: [r["x"], r["y"]] for r in load("hilbert_points")}
    ratios = [r["largest_squared_distance_over_steps"] for r in h[:6]]
    d = len(h) == 8 and all(r["different_cells_visited"] == r["cells"] and r["every_step_to_a_cell_sharing_a_side"] for r in h) \
        and all(pts[tt] == [str(v) for v in xy] for tt, xy in e["hilbert_points"].items()) and len(pts) == 13 \
        and max(ratios) <= e["hilbert_ratio_at_most"] and all(x <= y for x, y in zip(ratios, ratios[1:])) and ratios[5] >= e["hilbert_ratio_at_order_6_at_least"]
    judge("G4", a and b and cc and d, f"(a) 2-adic distances and Cantor's set, all triples isosceles: {a}; (b) the square: one-to-one, ratio "
          f"{s[-1]['smallest_ratio_of_squared_distance_to_distance']:.4f} to {s[-1]['largest_ratio_of_squared_distance_to_distance']:.4f}: {b}; (c) the staircase on the ends: {cc}; "
          f"(d) Hilbert: 13 points exact, ratios {[round(x, 3) for x in ratios]}: {d}", len(t) + len(s) + len(en) + len(h) + len(pts))

    # G5
    e = exp["G5"]
    g = {r["n"]: r for r in load("gluings_by_genus")}
    a = all(g[int(n)]["by_genus"] == v for n, v in e["orientable_by_genus"].items()) and len(g) == 6
    w = load("gluings_all")
    count = lambda n, kind: next((r["words"] for r in w if r["n"] == n and r["surface"] == kind), 0)
    sq = {"sphere": count(2, "orientable, genus 0"), "torus": count(2, "orientable, genus 1"), "projective plane": count(2, "non-orientable, 1 crosscap(s)"),
          "Klein bottle": count(2, "non-orientable, 2 crosscap(s)")}
    total = sum(2 ** n * math.prod(range(1, 2 * n, 2)) for n in range(1, 6))
    b = [count(n, "orientable, genus 0") for n in range(1, 6)] == e["spheres"][:5] and sq == e["square"] and log["gluings"]["first_homology_as_classified"] \
        and log["gluings"]["words_checked"] == total == sum(r["words"] for r in w)
    tr = load("polygon_gluings")
    cc = len(tr) == 11
    for r in tr:
        n = r["n"]
        want = [2 * n - 2] if n % 2 == 0 else [n - 1, n - 1]
        cc &= r["translations_carry_sides_to_opposite_sides"] and r["genus"] == e["translation_gluing_genus"][str(n)] \
            and r["corner_classes"] == e["translation_gluing_vertex_classes"][str(n)] and all(abs(x - y) < 1e-6 for x, y in zip(r["angle_sums_over_pi"], want)) \
            and len(r["angle_sums_over_pi"]) == len(want) and r["half_turn_carries_corners_to_opposite_corners"] and r["half_turn_corner_classes"] == n \
            and r["half_turn_surface"] == "non-orientable, 1 crosscap(s)"
    judge("G5", a and b and cc, f"(a) two-sided gluings by genus {[g[n]['by_genus'] for n in range(1, 7)]}: {a}; (b) spheres {[count(n, 'orientable, genus 0') for n in range(1, 6)]}, "
          f"the square {sq}, first homology of {log['gluings']['words_checked']} words: {b}; (c) opposite sides of the 4- to 24-gon: genus {[r['genus'] for r in tr]}: {cc}", len(g) + len(w) + len(tr))

    # G6
    e = exp["G6"]
    hd = load("hausdorff")
    want = {f"regular {n}-gon": v for n, v in e["polygon"].items()} | e["solid"]
    err = max(max(abs(r["distance_from_support_functions"] - want[r["shape"]]), abs(r["distance_from_points"] - want[r["shape"]])) for r in hd)
    hp = load("hausdorff_pairs")
    gap = max(abs(r["distance_from_support_functions"] - r["distance_from_corners"]) for r in hp)
    sampled = all(log["hausdorff_sampled"][r["shape"]] <= r["distance_from_support_functions"] + 1e-12 for r in hd if r["round_body"] == "sphere")
    judge("G6", len(hd) == 15 and err < 1e-9 and len(hp) == 3 and gap < 1e-6 and sampled, f"15 shapes against the circle or sphere, largest error {err:.1e}; "
          f"3 pairs of polygons, two methods apart by at most {gap:.1e}; no sampled direction beyond: {sampled}", len(hd) + len(hp))

    # G7
    e = exp["G7"]
    props = e["properties"]
    broken = []
    for name, row in e["table"].items():
        has = {q: row[i] == "1" for i, q in enumerate(props)}
        broken += [(name, ifs, then) for ifs, then in e["implications"] if all(has[q] for q in ifs) and not has[then]]
    sp = load("spaces_and_properties")
    name_rows = [r for r in sp if r["matching"] == "by name"]
    decided = [r for r in name_rows if r["agree"] is not None]
    wrong = [(r["space"], r["property"]) for r in decided if not r["agree"]]
    judge("G7", not broken and len(decided) >= e["smallest_number_of_decided_cells"] and len(wrong) <= e["largest_number_of_disagreements"],
          f"none of the 19 implications broken: {not broken}; spaces matched by name: pi-base decides {len(decided)} of {len(name_rows)} cells; {len(wrong)} disagree: {wrong}", len(decided))
    eb = exp["G7b"]
    moved = {r["space"] for r in sp if r["matching"] != "by name"}
    rows_b = [r for r in sp if (r["matching"] != "by name") == (r["space"] in moved)]
    decided = [r for r in rows_b if r["agree"] is not None]
    wrong = [(r["space"], r["property"]) for r in decided if not r["agree"]]
    ok_match = all(r["pibase_space"] == eb["closed long ray is matched to"] for r in rows_b if r["space"] in moved) and moved == {"closed long ray"}
    judge("G7b", ok_match and len(rows_b) == 234 and len(decided) >= eb["smallest_number_of_decided_cells"] and len(wrong) <= eb["largest_number_of_disagreements"],
          f"(amendment 1) the closed long ray matched by definition to pi-base's Long ray: pi-base decides {len(decided)} of {len(rows_b)} cells; {len(wrong)} disagree: {wrong}", len(decided))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
