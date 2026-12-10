"""Stop 13 judge: compare data/algebraic with data/expected/stop-13.json. A check on no rows fails.

  uv run python -m atlas.stop13.judge
"""
import json
from collections import Counter
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/algebraic")
exp = json.loads(Path("data/expected/stop-13.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
ET, EP, EX, G2, KQ, BG, FC, BU, TS, RP, TC = (load(x) for x in ("elliptic_traces", "elliptic_primes", "elliptic_extensions", "genus2_curves", "klein_quartic",
                                                                 "binary_groups", "fermat_cubic", "blow_ups", "twenty_seven", "reflexive_polygons", "toric_coxeter"))
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


bad_a = [r["p"] for r in EP if not r["hasse_holds"]]
bad_b = [(r["p"], r["trace"]) for r in ET if r["classes"] != r["kronecker_class_number"]]
bad_c = [r["p"] for r in EP if r["classes"] != r["classes_expected"]]
bad_d = [(r["p"], r["a"], r["b"]) for r in EX if r["points_over_p_squared"] != r["predicted"]]
j7 = log["stop7_join"]
judge("G1", not (bad_a or bad_b or bad_c or bad_d) and len(EP) == 34 and j7["fundamental_discriminants_used"] == j7["class_numbers_agree"] > 0,
      f"{len(EP)} primes from {EP[0]['p']} to {EP[-1]['p']}, {sum(r['smooth_curves'] for r in EP):,} curves, {sum(r['classes'] for r in EP):,} classes: Hasse (failures {bad_a}); "
      f"classes by trace = Kronecker class number on {len(ET):,} (p, t) pairs (failures {bad_b[:5]}); totals 2p + 6/2/4/0 (failures {bad_c}); "
      f"counts over p^2 on {len(EX)} curves (failures {bad_d[:5]}); stop 7 agrees on {j7['class_numbers_agree']} fundamental discriminants", len(ET))
bad = [(r["p"], r["a"], r["b"]) for r in G2 if not (r["weil_holds"] and r["a2_is_whole"] and r["points_p3"] == r["points_p3_from_zeta"])]
kq = {r["q"]: r for r in KQ}
bad_k = [r["q"] for r in KQ if r["smooth"] and not r["weil_holds"]]
judge("G2", not bad and not bad_k and kq[2]["points"] == exp["klein_quartic"]["2"] and kq[8]["points"] == exp["klein_quartic"]["8"] and {r["p"] for r in G2} == {3, 5, 7},
      f"{len(G2)} curves of genus 2 over 3, 5, 7: Weil's bound and the third count from the zeta function (failures {bad}); Klein's quartic: "
      f"{kq[2]['points']} points over 2, {kq[8]['points']} over 8; bound holds on {sum(1 for r in KQ if r['smooth'])} fields (failures {bad_k})", len(G2) + len(KQ))
bad = []
for r in BG:
    n = r["group_order"]
    ok = r["affine_type"] == exp["mckay"][str(n)] and r["mckay_symmetric"] and r["dimension_vector_is_null"] and r["mckay_rounding_error"] < 1e-8 and r["character_rounding_error"] < 1e-8
    if r["in_stop2"]:
        ok &= bool(r["equals_stop2_affine_matrix"]) and r["stop2_marks"] == r["irrep_dimensions"]
    if r["affine_type"].startswith("A") and r["classes"] >= 3:
        ok &= bool(r["equals_cycle"])
    if str(n) in exp["irrep_dimensions"]:
        ok &= r["irrep_dimensions"] == exp["irrep_dimensions"][str(n)]
    ok &= r["finite_invariant_factors"] == r["stop10_h1"] and r["finite_determinant"] == r["group_made_abelian_order"]
    if r["stop8_invariant_factors"] is not None:
        ok &= r["stop8_invariant_factors"] == r["finite_invariant_factors"]
    if not ok:
        bad.append(n)
judge("G3", not bad and len(BG) == 12, f"McKay graphs {[(r['group_order'], r['affine_type']) for r in BG]}; equal to stop 2's affine matrix and marks for "
      f"{sum(1 for r in BG if r['in_stop2'])} groups; Smith form of the finite part = stop 10's H1 for all 12 (failures {bad})", len(BG))
bad = [r["group_order"] for r in BG if not r["molien_matches_degrees"] or r["invariant_degrees"] != exp["invariant_degrees"][str(r["group_order"])] or r["molien_rounding_error"] > 1e-6]
kj = log["klein_join"]
join = kj["icosahedron_vertices_faces_edges"] == exp["invariant_degrees"]["120"] and kj["octahedron_vertices_faces_edges"] == exp["invariant_degrees"]["24"]
judge("G4", not bad and join, f"Molien series to degree {len(BG[0]['molien_coefficients']) - 1} equal the predicted quotients for all 12 groups (failures {bad}); "
      f"degrees 12, 20, 30 and 6, 8, 12 are the icosahedron's and octahedron's vertices, faces, edges: {join}", len(BG))
fc = {r["q"]: r for r in FC}
bad = [q for q in fc if fc[q]["lines_on_surface"] != exp["fermat_cubic"]["lines"][str(q)] or fc[q]["points"] != exp["fermat_cubic"]["points"][str(q)]]
c27 = exp["configuration_of_27"]
bad27 = [q for q in fc if fc[q]["lines_on_surface"] == 27 and not (fc[q]["each_meets"] == [c27["each_meets"]] and fc[q]["triangles"] == c27["triangles"]
         and fc[q]["sixes_of_skew_lines"] == c27["sixes_of_skew_lines"] and fc[q]["symmetries"] == c27["symmetries"] and fc[q]["isomorphic_to_q4"])]
e6 = next(g["order"] for g in pq.read_table("data/coxeter/groups.parquet").to_pylist() if g["group"] == "E6")
judge("G5", not bad and not bad27 and e6 == c27["symmetries"] and len(FC) == 7, f"lines {[(q, fc[q]['lines_on_surface']) for q in sorted(fc)]}, points {[(q, fc[q]['points']) for q in sorted(fc)]} "
      f"(mismatches {bad}); the configurations of 27: 10 met, 45 triangles, 72 sixes, {c27['symmetries']:,} symmetries = stop 1's E6 ({e6:,}), all isomorphic (failures {bad27})", len(FC))
ex = [b["exceptional_classes"] for b in BU]
ro = [b["roots"] for b in BU]
bad = [b["points_blown_up"] for b in BU if b["stop2_type"] and not (b["equals_stop2_cartan"] and b["roots"] == b["stop2_roots"])]
ts = log["twenty_seven"]
judge("G6", ex == exp["blow_ups"]["exceptional_classes"] and ro == exp["blow_ups"]["roots"] and not bad and ts["classes_to_lines"] and ts["classes_to_weights"]
      and all(t["line_over_4_elements"] is not None and t["e6_weight"] is not None for t in TS) and len(TS) == 27,
      f"exceptional classes {ex}, roots {ro}; Cartan matrix and root count of stop 2's A4, D5, E6, E7, E8 (failures {bad}); the 27 classes = the 27 lines over 4 elements: "
      f"{ts['classes_to_lines']}; = the 27 weights of E6 (node {ts['e6_node']}, dimension {ts['stop2_dimension_of_that_representation']}): {ts['classes_to_weights']}", len(BU) + len(TS))
dist = Counter(r["boundary_points"] for r in RP)
smooth = sorted(r["n_vertices"] for r in RP if r["smooth"])
bad = [r["polygon"] for r in RP if r["sum_with_dual"] != 12 or r["dual_polygon"] is None]
bad_h = [r["polygon"] for r in RP if r["smooth"] and r["stop5_h_vector"] is not None and r["stop5_h_vector"] != r["toric_betti_numbers"]]
bad_t = [r["group"] for r in TC if not r["identity_holds"] or r["euler_characteristic"] != r["group_order"]]
judge("G7", len(RP) == 16 and {str(k): v for k, v in dist.items()} == exp["reflexive_polygons"]["by_boundary_points"] and not bad and smooth == exp["reflexive_polygons"]["smooth_vertex_counts"]
      and not bad_h and not bad_t and len(TC) > 0,
      f"{len(RP)} reflexive polygons, by boundary points {sorted(dist.items())}; sum with dual = 12 for all (failures {bad}); smooth ones have {smooth} vertices; "
      f"h-vector join (failures {bad_h}); point-count identity for {len(TC)} fully ringed polytopes (failures {bad_t})", len(RP) + len(TC))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
