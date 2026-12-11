"""Stop 22 judge: checks data/quantum against docs/stop-22-predictions.md and data/expected/stop-22.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/quantum")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    exp = json.load(open("data/expected/stop-22.json"))
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    log = json.load(open(OUT / "build_log.json"))

    # U1
    S, C, P, A = load("spins"), load("clebsch_gordan"), load("su3_products"), load("clifford")
    ok_a = [s["spin"] for s in S] == exp["spins"] and all(s["commutator_error"] < 1e-10 and s["casimir_error"] < 1e-10 for s in S) \
        and [s["twice_equals_stop3"] for s in S] == [True, True, True] + [None] * 5
    ok_b = len(C) == exp["clebsch_gordan_pairs"] and all(c["as_predicted"] for c in C)
    r = log["spin_rotations"]
    ok_c = r["full_turn_plus_identity"] < 1e-10 and r["quaternions"] == 120 and r["rotations"] == exp["rotations_from_120_quaternions"] and r["each_hit"] == [2] \
        and r["all_proper"] and r["closed_under_products"] and r["orbit_of_a_fivefold_axis"] == 12 and r["orbit_has_stop1_icosahedron_distances"] and r["stop1_order_of_H3"] == 2 * r["rotations"]
    bad_d = []
    want_dims = {"0": [1], "6": [8], "8/3": [3], "20/3": [6], "12": [10], "32/3": [15], "16": []}
    for p in P:
        got = json.loads(p["casimir_multiplicities"])
        if got != exp["su3_products"][p["product"]] or json.loads(p["stop3_dimensions_at_these_values"]) != [want_dims[v] for v, _ in got]:
            bad_d.append(p["product"])
    ca = {a["algebra"]: a for a in A}
    ok_e = all(ca[name]["real_span"] == exp["clifford"][key]["span"] == ca[name]["stop15_span"] and ca[name]["real_commutant"] == exp["clifford"][key]["commutant"] == ca[name]["stop15_commutant"]
               and ca[name]["real_module_dimension"] == ca[name]["stop15_module_dimension"] and ca[name]["anticommutation_error"] < 1e-12
               for name, key in (("Pauli matrices", "pauli"), ("Dirac matrices", "dirac"))) and log["dirac_spectrum_error"] < 1e-10
    judge("U1", ok_a and ok_b and ok_c and not bad_d and len(P) == 5 and ok_e,
          f"(a) spins 1/2 to 4: relations and j(j+1) hold, twice it = stop 3's value for 3 weights: {ok_a}; (b) {sum(c['as_predicted'] for c in C)} of {len(C)} products decompose as predicted; "
          f"(c) full turn = -1; 120 quaternions give {r['rotations']} rotations, each twice, of an icosahedron of stop 1's shape: {ok_c}; (d) su(3) products (failures {bad_d}); "
          f"(e) Pauli algebra (8, 2), Dirac algebra (16, 4) as in stop 15, Dirac spectrum to {log['dirac_spectrum_error']:.0e}: {ok_e}", len(S) + len(C) + len(P) + len(A))

    # U2
    L, H, O = load("radial_levels"), load("shells"), load("so4_shells")
    coul = [l for l in L if l["potential"] == "-1/r"]
    osc = [l for l in L if l["potential"] == "r^2/2"]
    scr = {(l["shell"], l["l"]): l["energy"] for l in L if l["expected"] is None}
    err_c, err_o = max(abs(l["energy"] - l["expected"]) for l in coul), max(abs(l["energy"] - l["expected"]) for l in osc)
    ok_a = len(coul) == exp["coulomb"]["levels"] and err_c < 1e-6 and all(h["dimension"] == h["shell"] ** 2 == h["joined_dimension"] for h in H if h["system"] == "Coulomb") \
        and sum(1 for h in H if h["system"] == "Coulomb") == 5
    ok_b = [o["n"] for o in O] == exp["so4_n"] and all(o["each_l_below_n_once"] and o["L_dot_M"] < 1e-10 and o["L2_plus_M2_minus_n2_plus_1"] < 1e-10
                                                        and o["stop20_multiplicity"] == o["dimension"] and o["stop20_eigenvalue_at_degree_n_minus_1"] == o["n"] ** 2 - 1 for o in O)
    oh = [h for h in H if h["system"] == "oscillator"]
    ok_c = len(osc) == exp["oscillator"]["levels"] and err_o < 1e-6 and all(h["dimension"] == (h["shell"] + 1) * (h["shell"] + 2) // 2 for h in oh) \
        and all((h["joined_dimension"] == h["dimension"]) if h["shell"] <= 3 else True for h in oh) and len(oh) == 6
    gap = scr[(2, 1)] - scr[(2, 0)]
    ok_d = gap > exp["screened_2s_below_2p_by_more_than"] and scr[(3, 0)] < scr[(3, 1)] < scr[(3, 2)] < 0
    vir_c = max(abs(l["mean_potential"] / l["energy"] - 2) for l in coul)
    vir_o = max(abs(l["mean_potential"] / l["energy"] - 0.5) for l in osc)
    judge("U2", ok_a and ok_b and ok_c and ok_d and vir_c < 1e-5 and vir_o < 1e-5,
          f"(a) {len(coul)} Coulomb levels = -1/(2n^2) to {err_c:.0e}; shells of dimension n^2 = stop 20's multiplicities: {ok_a}; (b) so(4) model for n = 1 to 6: {ok_b}; "
          f"(c) {len(osc)} oscillator levels = N + 3/2 to {err_o:.0e}; shells (N+1)(N+2)/2 = stop 3's dimensions for N up to 3: {ok_c}; "
          f"(d) screened: E(2p) - E(2s) = {gap:.5f}, 3s < 3p < 3d < 0 {[round(scr[(3, l)], 5) for l in range(3)]}: {ok_d}; (e) virial ratios to {max(vir_c, vir_o):.0e}", len(L) + len(H) + len(O))

    # U3
    B = {b["test"]: b for b in load("bell")}
    ch, me, pm = B["CHSH"], B["Mermin, 3 qubits"], B["Peres-Mermin square"]
    tb = 2 * math.sqrt(2)
    ok_a = ch["largest_classical_value"] == exp["chsh"]["classical"] and abs(ch["quantum_value"] - tb) < 1e-6 and ch["largest_eigenvalue_seen"] <= tb + 1e-9 and log["singlet_correlation_error"] < 1e-10
    ok_b = me["largest_classical_value"] == exp["mermin"]["classical"] and abs(me["quantum_value"] - 4) < 1e-10 and abs(me["largest_eigenvalue_seen"] - 4) < 1e-10 and me["assignments_matching_quantum_values"] == 0
    ok_c = pm["assignments_matching_quantum_values"] == exp["peres_mermin"]["assignments_satisfying_all"] and pm["largest_classical_value"] == exp["peres_mermin"]["most_satisfied"]
    judge("U3", ok_a and ok_b and ok_c,
          f"(a) CHSH: 16 assignments give at most {ch['largest_classical_value']:.0f}; singlet reaches {ch['quantum_value']:.9f}; largest eigenvalue over 1,000 random settings "
          f"{ch['largest_eigenvalue_seen']:.6f}: {ok_a}; (b) Mermin: classical {me['largest_classical_value']:.0f}, quantum {me['quantum_value']:.1f}, no assignment matches: {ok_b}; "
          f"(c) magic square: {pm['assignments_matching_quantum_values']} of 512 assignments satisfy all six rules, at most {pm['largest_classical_value']:.0f}: {ok_c}", 3)

    # U4
    G = {g["qubits"]: g for g in load("pauli_geometry")}
    e2, e3 = exp["pauli_2"], exp["pauli_3"]
    g2, g3 = G[2], G[3]
    ok_a = g2["operators"] == e2["operators"] and g2["triples_a_b_ab"] == e2["triples"] and g2["triples_are_stop5_lines_of_PG_3_2"] and g2["commuting_triples"] == e2["commuting_triples"] \
        and g2["commuting_triples_through_each"] == [e2["through_each"]]
    ok_b = g2["magic_squares"] == e2["squares"] == g2["squares_with_an_odd_number_of_minus_signs"] and g2["splits_into_commuting_triples"] == e2["spreads"] and g2["unbiasedness_error"] < 1e-10
    ok_c = g2["maps_preserving_commutation"] == e2["symplectic_maps"] == g2["the_same_by_trying_all_matrices"] == g2["stop1_order"] \
        and g3["maps_preserving_commutation"] == e3["symplectic_maps"] and 2 * g3["maps_preserving_commutation"] == g3["stop1_order"]
    ok_d = g3["operators"] == e3["operators"] and g3["commuting_triples"] == e3["commuting_triples"] and g3["largest_commuting_sets"] == e3["largest_commuting_sets"] \
        and g3["commuting_triples_through_each"] == [e3["triples_through_each"]] and g3["sets_through_each"] == [e3["sets_through_each"]]
    ok_e = [log["stabiliser_states"][k] for k in ("1", "2", "3")] == exp["stabiliser_states"]
    judge("U4", ok_a and ok_b and ok_c and ok_d and ok_e,
          f"(a) 2 qubits: 35 triples = the lines of stop 5's PG(3,2), 15 of them commuting, 3 through each operator: {ok_a}; (b) {g2['magic_squares']} magic squares, all with an odd "
          f"number of minus signs, {g2['splits_into_commuting_triples']} splits giving unbiased bases: {ok_b}; (c) {g2['maps_preserving_commutation']} and "
          f"{g3['maps_preserving_commutation']} maps = stop 1's A5 order and half its E7 order: {ok_c}; (d) 3 qubits: {g3['commuting_triples']} triples, "
          f"{g3['largest_commuting_sets']} largest sets, 15 and 15 through each: {ok_d}; (e) stabiliser states {list(log['stabiliser_states'].values())}: {ok_e}", 2 + 35)

    # U5
    K = {k["qubits"]: k for k in load("codes")}
    bad = []
    for nq, key in ((5, "5 qubits"), (7, "7 qubits")):
        k, e = K[nq], exp["codes"][key]
        if not (k["generators_commute"] and k["code_space_dimension"] == e["dimension"] and json.loads(k["group_weights"]) == e["group"]
                and json.loads(k["commuting_weights"]) == e["commuting"] and k["distance"] == e["distance"] and k["projector_error"] < 1e-10):
            bad.append(key)
    if not (K[5]["different_syndromes"] == 15 and K[5]["zero_syndromes"] == 0 and K[5]["one_qubit_errors"] == 15):
        bad.append("5 qubits: syndromes")
    if not (K[7]["weight_3_operators_of_X_alone"] == 7 and K[7]["these_are_the_fano_lines"]):
        bad.append("7 qubits: Fano lines")
    e4 = exp["codes"]["4 qubits"]
    if not (K[4]["generators_commute"] and K[4]["code_space_dimension"] == e4["dimension"] and K[4]["distance"] == e4["distance"] and json.loads(K[4]["commuting_weights"])["2"] == e4["commuting_weight_2"]):
        bad.append("4 qubits")
    judge("U5", not bad and len(K) == 3,
          f"5 qubits: dimension {K[5]['code_space_dimension']}, distance {K[5]['distance']}, weights {K[5]['commuting_weights']}, 15 different syndromes; "
          f"7 qubits (Fano plane): dimension {K[7]['code_space_dimension']}, distance {K[7]['distance']}, weights {K[7]['commuting_weights']}, the 7 X-operators of weight 3 are the lines; "
          f"4 qubits: dimension {K[4]['code_space_dimension']}, distance {K[4]['distance']}, {json.loads(K[4]['commuting_weights'])['2']} of weight 2 (failures {bad})", len(K))

    # U6
    D = load("designs")
    bh = log["bloch_and_hopf"]
    ok_a = bh["orthogonality_error"] < 1e-10 and bh["largest_residual"] < 1e-10
    by = {d["states"]: d for d in D}
    tet = json.loads(by["corners of the tetrahedron (stop 1)"]["extra"])
    octa = json.loads(by["corners of the octahedron (stop 1)"]["extra"])
    ok_b = tet["pairwise_overlaps"] == [round(1 / 3, 12)] and tet["projector_sum_error"] < 1e-12 and octa["stabiliser_states_have_these_bloch_vectors"]
    bad_c = [name for name, t in exp["design_strength"].items() if by[f"corners of the {name} (stop 1)"]["strength"] != t]
    s2, s3 = by["stabiliser states of 2 qubits"], by["stabiliser states of 3 qubits"]
    x2, x3 = json.loads(s2["extra"]), json.loads(s3["extra"])
    ok_d = s2["strength"] == s3["strength"] == exp["stabiliser_design_strength"] and x2["excess_at_the_next_t"] > 1e-6 and x3["excess_at_the_next_t"] > 1e-6 \
        and x2["overlaps_from_the_first_state"] == exp["overlaps_from_one_of_the_60"] and s2["number"] == 60 and s3["number"] == 1080
    judge("U6", ok_a and ok_b and not bad_c and ok_d and len(D) == 7,
          f"(a) Bloch vector = a fixed orthogonal matrix {bh['matrix']} applied to the Hopf map (residual {bh['largest_residual']:.0e}): {ok_a}; (b) tetrahedron overlaps 1/3, projectors sum to 2; "
          f"one-qubit stabiliser states = octahedron: {ok_b}; (c) strengths {[(d['states'].split(' the ')[1].split(' ')[0], d['strength']) for d in D[:5]]} (failures {bad_c}); "
          f"(d) stabiliser states of 2 and 3 qubits: strength {s2['strength']} and {s3['strength']}, overlaps from one state {x2['overlaps_from_the_first_state']}: {ok_d}", len(D))

    (OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
    print(f"{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
