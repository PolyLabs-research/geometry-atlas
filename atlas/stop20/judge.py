"""Stop 20 judge: checks data/globalanalysis against docs/stop-20-predictions.md and data/expected/stop-20.json."""
from __future__ import annotations

import json
import math
from collections import defaultdict
from pathlib import Path

import pyarrow.parquet as pq

from atlas.globalanalysis import same_spectrum

OUT = Path("data/globalanalysis")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-20.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()

    # G1
    H = load("hodge")
    bad = [h["complex"] for h in H if h["zero_eigenvalues"] != h["betti_expected"]]
    for h in H:
        if h["source"] == "stop 12 census" and h["betti_expected"] != exp["betti"]["three_manifolds"]:
            bad.append(h["complex"])
        if h["source"] == "stop 12 surfaces" and h["betti_expected"] != exp["betti"]["surfaces"][h["complex"]]:
            bad.append(h["complex"])
    trace_err = max(abs(h[c] - h["euler_characteristic"]) for h in H for c in ("supertrace_t_0_1", "supertrace_t_1", "supertrace_t_10"))
    kinds = defaultdict(int)
    for h in H:
        kinds[h["source"]] += 1
    judge("G1", not bad and trace_err < 1e-8 and dict(kinds) == {"stop 12 census": 42, "stop 12 surfaces": 11, "stop 12 products": 7},
          f"(a) zero eigenvalues = Betti numbers for {len(H) - len(set(bad))} of {len(H)} complexes {dict(kinds)} (failures {sorted(set(bad))}); "
          f"smallest positive eigenvalue {min(h['smallest_positive_eigenvalue'] for h in H):.4f}; (b) heat traces = Euler characteristic to {trace_err:.1e}", len(H))

    # G2
    G = load("graph_spectra")
    fams = defaultdict(int)
    for g in G:
        fams[g["family"]] += 1
    bad = [g["name"] for g in G if g["predicted"] and not g["matches"]]
    for g in G:
        if g["name"] in exp["graph_spectra"] and not same_spectrum(json.loads(g["spectrum"]), exp["graph_spectra"][g["name"]], 1e-9):
            bad.append(g["name"])
    QG = load("quotient_graph_spectra")
    bad_q = [q["class"] for q in QG if not q["matches"]]
    bad_six = [q["class"] for q in QG if not q["six_smallest_equal"]]
    first = next(q for q in QG if q["class"] == 1)
    full_ok = same_spectrum(json.loads(first["spectrum_by_characters"]), exp["graph_spectra"]["600-cell"], 1e-8)
    judge("G2", not bad and fams["simplex"] == 6 and fams["cube"] == 6 and fams["orthoplex"] == 6 and fams["listed"] == 4 and not bad_q and not bad_six
          and len(QG) == 42 and full_ok,
          f"(a) {sum(1 for g in G if g['predicted'])} regular polytopes, spectra as predicted (failures {bad}); (b) the 600-cell's spectrum from the characters: {full_ok}; "
          f"quotient graphs = character formula for {len(QG) - len(bad_q)} of {len(QG)}; (c) six smallest multiplicities = the smooth ones for {len(QG) - len(bad_six)}",
          len(G) + len(QG))

    # G3
    S = load("space_form_spectra")
    bad_a = [s["class"] for s in S if not s["averaging_matches"] or s["projection_error"] > 1e-8 or s["invariant_error"] > 1e-6]
    left = [s for s in S if s["left_factor_order"] == 2]
    bad_b = [s["class"] for s in S if s["one_sided"] and not s["molien_matches_k_0_to_80"]]
    bad_c = [(s["label"], s["first_k"], s["first_multiplicity"]) for s in S
             if [s["first_k"], s["first_multiplicity"]] != exp["first_eigenvalue_k_and_multiplicity"][s["label"]]]
    by_spec, by_kind = defaultdict(set), defaultdict(set)
    for s in S:
        by_spec[tuple(s["multiplicities_k_0_to_120"])].add(s["class"])
        by_kind[s["kind"]].add(s["class"])
    same_partition = sorted(map(sorted, by_spec.values())) == sorted(map(sorted, by_kind.values()))
    heat = max(abs(s["heat_ratio_t_0_0005"] - 1) for s in S)
    weyl = max(abs(s["weyl_ratio_k_1000"] - 1) for s in S)
    poincare = next(s for s in S if s["label"] == "3-sphere / binary icosahedral")
    judge("G3", not bad_a and len(left) == 12 and not bad_b and not bad_c and same_partition and len(by_spec) == exp["different_spectra"]
          and heat < exp["heat_trace"]["tolerance"] and weyl < exp["weyl"]["tolerance"] and len(S) == 42,
          f"(a) characters = averaging on polynomials, k up to 12, for {len(S) - len(bad_a)} of {len(S)}; (b) Molien join holds for the {len(left)} one-sided classes "
          f"and their mirrors (failures {bad_b}); (c) first eigenvalues as predicted (failures {bad_c}); the Poincare sphere's is {poincare['first_eigenvalue']} "
          f"with multiplicity {poincare['first_multiplicity']}; (d) {len(by_spec)} different spectra, same spectrum exactly when same kind: {same_partition}; "
          f"(e) heat trace gives the order to {heat:.1e}; (f) Weyl ratio within {weyl:.5f}", len(S))

    # G4
    P = load("morse_polytopes")
    bad = [p["shape"] for p in P if not p["all_five_directions_equal_h"] or not p["every_vertex_has_dim_edges"]]
    E = load("geodesics")
    bad_e = [(e["sphere_dim"], e["length_over_pi"]) for e in E if e["negative_directions"] != e["predicted"] or e["zero_directions"] or e["gradient"] > 1e-6]
    judge("G4", not bad and len(P) == 99 and not bad_e and len(E) == 24,
          f"(a) vertices by descending edges = h-vector for {len(P) - len(bad)} of {len(P)} simple shapes, 5 directions each (dimensions "
          f"{sorted({p['dim'] for p in P})}, up to {max(p['vertices'] for p in P)} vertices); (b) {len(E) - len(bad_e)} of {len(E)} geodesics have "
          f"(n - 1) floor(L/pi) negative directions and no zero direction (failures {bad_e})", len(P) + len(E))

    # G5
    L = load("lefschetz_summary")
    bad = [l["name"] for l in L if not l["all_three_agree"]]
    bad_order = [l["name"] for l in L if l["exhaustive"] and l["elements_examined"] != l["group_order_stop1"]]
    bad_counts = [l["name"] for l in L if l["counts_match_stop3"] is False]
    cell = next(l for l in L if l["name"] == "600-cell")
    e6 = exp["lefschetz_600_cell"]
    cell_ok = (cell["elements_with_lefschetz_0"], cell["elements_with_lefschetz_2"], cell["without_fixed_point"], cell["without_fixed_point_and_rotation"]) == \
              (e6["zero"], e6["two"], e6["without_fixed_point"], e6["without_fixed_point"])
    judge("G5", not bad and not bad_order and not bad_counts and cell_ok and len(L) == 24,
          f"{len(L)} polytopes, {sum(l['elements_examined'] for l in L)} symmetries ({sum(1 for l in L if l['exhaustive'])} groups in full): face count = 1 +- det = "
          f"Euler characteristic of the fixed sphere (failures {bad}); group orders (failures {bad_order}); fixed-space counts = stop 3 for "
          f"{sum(1 for l in L if l['counts_match_stop3'])} groups (failures {bad_counts}); 600-cell: {cell['elements_with_lefschetz_0']} with 0, "
          f"{cell['elements_with_lefschetz_2']} with 2, {cell['without_fixed_point']} without fixed point, all rotations: {cell_ok}", len(L))

    # G6
    M = load("morsifications")
    bad = []
    for m in M:
        want = exp["hessian_sign_sums"][m["singularity"]]
        if m["complex_critical_points"] != [m["nodes_of_diagram_stop18"]] or not m["all_non_degenerate"] or m["hessian_sign_sums_seen"] != [want] \
                or m["largest_residual"] > 1e-6:
            bad.append(m["singularity"])
    extra = next(m for m in M if m["singularity"] == "x^2 y - y^3")
    judge("G6", not bad and len(M) == 17 and extra["nodes_of_diagram_stop18"] == exp["milnor_number_of_x2y_minus_y3"],
          f"{len(M)} functions x 20 perturbations: (a) complex critical points = nodes of the diagram, all non-degenerate; (b) sums of Hessian signs "
          f"{[m['hessian_sign_sums_seen'][0] if len(m['hessian_sign_sums_seen']) == 1 else m['hessian_sign_sums_seen'] for m in M]} (failures {bad}); "
          f"largest residual {max(m['largest_residual'] for m in M):.1e}", len(M))

    # G7
    A = load("angle_defects")
    bad = [a["name"] for a in A if abs(a["smallest_defect"] - a["four_pi_over_vertices"]) > 1e-9 or abs(a["largest_defect"] - a["four_pi_over_vertices"]) > 1e-9
           or a["dual_vertices"] != a["faces_stop1"] or abs(a["dual_total_defect"] - exp["angle_defect_total"]) > 1e-9]
    judge("G7", not bad and len(A) == 16,
          f"{len(A)} shapes: every vertex falls short by 4 pi / vertices; the {len(A)} duals have stop 1's face counts as vertices and total 4 pi "
          f"(largest error {max(abs(a['dual_total_defect'] - 4 * math.pi) for a in A):.1e}; failures {bad})", len(A))

    (OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
