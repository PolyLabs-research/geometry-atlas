"""Stop 15 judge: compare data/noncommutative with data/expected/stop-15.json. A check on no rows fails.

  uv run python -m atlas.stop15.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/noncommutative")
exp = json.loads(Path("data/expected/stop-15.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
GA, GB, RG, QO, E8, CL, HE, KL, K4, QA = (load(x) for x in ("group_algebras", "group_algebra_blocks", "reflection_group_algebras", "quaternion_orders",
                                                           "e8_from_icosians", "clifford_algebras", "hecke_algebras", "kazhdan_lusztig",
                                                           "kazhdan_lusztig_s4", "quaternion_algebras"))
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


bad = [g["group_order"] for g in GA if [g["real"], g["complex"], g["quaternionic"]] != exp["real_complex_quaternionic"][str(g["group_order"])]
       or g["idempotents_orthogonal_error"] > 1e-9 or g["idempotents_sum_error"] > 1e-9 or not g["block_dimensions_are_squares"]
       or g["indicators_times_degrees"] != g["elements_with_square_one"] or g["indicator_rounding_error"] > 1e-9 or not g["sum_of_squared_degrees_is_order"]]
big = next(g for g in GA if g["group_order"] == 120)
q8 = next(g for g in GA if g["group_order"] == 8)
refl_bad = [r["group"] for r in RG if not r["all_indicators_plus_one"] or r["sum_of_squares"] != r["order"]]
judge("N1", not bad and big["quaternionic_degrees"] == exp["quaternionic_degrees_order_120"] and q8["quaternion_relations_in_block"] and not refl_bad and len(RG) == 29,
      f"12 group algebras: idempotents orthogonal and summing to 1, blocks of dimension d^2, real/complex/quaternionic counts as predicted, indicator sum = elements of "
      f"square 1 (failures {bad}); order 120: quaternionic degrees {big['quaternionic_degrees']}, algebra {big['real_group_algebra']}; order 8: the block is the quaternions: "
      f"{q8['quaternion_relations_in_block']}; 29 reflection groups all real (failures {refl_bad})", len(GA) + len(RG))
ic, hu = (next(o for o in QO if o["ring"] == n) for n in ("icosians", "Hurwitz quaternions"))
ei, eh = exp["icosians"], exp["hurwitz"]
ic_ok = ic["rank"] == ei["rank"] and ic["closed_under_multiplication"] and ic["elements_of_norm_one"] == ei["norm_one"] and ic["contains_golden_ratio_and_inverse"] \
    and ic["trace_form_determinant"] == str(ei["trace_form_determinant"]) and ic["lattice_even"] and ic["lattice_determinant"] == str(ei["twisted_determinant"]) \
    and ic["shortest_vectors"] == ei["shortest"] == ic["stop7_shortest"] and ic["next_shell"] == ei["next"] == ic["stop7_next_shell"] and ic["shortest_are_the_units_and_multiples"] \
    and ic["cartan_equals_stop2"] and ic["simple_roots"] == 8 and len(E8) == 240 == ic["stop2_roots"] and sum(r["is_one_of_the_120"] for r in E8) == 120
hu_ok = hu["rank"] == eh["rank"] and hu["closed_under_multiplication"] and hu["elements_of_norm_one"] == eh["norm_one"] and hu["trace_form_determinant"] == str(eh["trace_form_determinant"]) \
    and hu["lattice_determinant"] == str(eh["lattice_determinant"]) and hu["cartan_equals_stop2"] and hu["shortest_vectors"] == 24 == hu["stop7_shortest"] == hu["stop2_roots"]
judge("N2", ic_ok and hu_ok, f"icosians: rank {ic['rank']}, closed {ic['closed_under_multiplication']}, {ic['elements_of_norm_one']} of norm 1, golden ratio and inverse inside "
      f"{ic['contains_golden_ratio_and_inverse']}, trace form {ic['trace_form_determinant']}, lattice det {ic['lattice_determinant']}, shells {ic['shortest_vectors']}, {ic['next_shell']}, "
      f"Cartan = stop 2's E8 {ic['cartan_equals_stop2']}: {ic_ok}; Hurwitz: rank {hu['rank']}, {hu['elements_of_norm_one']} of norm 1, trace form {hu['trace_form_determinant']}, "
      f"lattice det {hu['lattice_determinant']}, D4 {hu['cartan_equals_stop2']}: {hu_ok}", len(QO) + len(E8))
bad = []
for c in CL:
    want = exp["clifford_commutant"][str(c["square"])][c["generators"]]
    half = c["generators"] % 4 == (3 if c["square"] == -1 else 1)
    ok = c["commuting_algebra_dimension"] == want and c["relations_hold"] and c["trace_sum_exact"] and c["span_is_module_squared_over_commutant"] \
        and c["span_dimension"] == (c["two_to_n"] // 2 if half else c["two_to_n"]) and (c["commuting_dimension_by_nullspace"] in (None, want))
    if not ok:
        bad.append((c["generators"], c["square"]))
judge("N3", not bad and len(CL) == 22, f"22 Clifford algebras: commuting algebra {[c['commuting_algebra_dimension'] for c in CL if c['square'] == -1]} (squares -1), "
      f"{[c['commuting_algebra_dimension'] for c in CL if c['square'] == 1]} (squares +1); span = 2^n or 2^(n-1) as predicted; checked by a direct nullspace on "
      f"{sum(1 for c in CL if c['commuting_dimension_by_nullspace'] is not None)} (failures {bad})", len(CL))
bad_h = [h["group"] for h in HE if not (h["quadratic_relation_holds"] and h["braid_relations_hold"] and h["at_q_1_group_permutations"])]
kl = {k["group"]: k for k in KL}
dihedral_ok = all(kl[g]["pairs_with_polynomial_not_1"] == 0 for g in ("S3", "B2", "I2(5)", "I2(6)"))
s4_ok = kl["S4"]["pairs_with_polynomial_not_1"] == exp["kl"]["S4_pairs_not_1"] == len(K4) and all(r["polynomial"] == exp["kl"]["S4_value"] for r in K4)
smooth_ok = all(kl[f"S{n}"]["elements_with_P_e_w_equal_1"] == v == kl[f"S{n}"]["avoiders_of_3412_and_4231"] and kl[f"S{n}"]["same_elements"] for n, v in exp["kl"]["smooth_counts"].items())
neg = [k["group"] for k in KL if not (k["all_coefficients_non_negative"] and k["constant_terms_all_1"] and k["degree_bound_holds"])]
judge("N4", not bad_h and len(HE) == 10 and dihedral_ok and s4_ok and smooth_ok and not neg, f"Hecke relations in 10 regular representations at q = 2, 3, 5, 7 and group permutations at q = 1 "
      f"(failures {bad_h}); dihedral groups all 1: {dihedral_ok}; S4: {len(K4)} pairs {[(r['x'], r['w']) for r in K4]} all 1 + q: {s4_ok}; P(e, w) = 1 for "
      f"{[kl['S%d' % n]['elements_with_P_e_w_equal_1'] for n in (3, 4, 5)]} elements = pattern avoiders: {smooth_ok}; non-negative everywhere (failures {neg})", len(HE) + len(KL))
odd = [(r["a"], r["b"]) for r in QA if r["number_ramified"] % 2]
mismatch = [(r["a"], r["b"]) for r in QA if r["splits"] != r["solution_found"]]
get = lambda a, b: next(r["ramified_places"] for r in QA if (r["a"], r["b"]) in ((a, b), (b, a)))
named = sorted(get(-1, -1)) == ["2", "infinity"] and sorted(get(-1, -3)) == ["3", "infinity"]
judge("N5", not odd and not mismatch and named, f"{len(QA)} pairs: always an even number of places (exceptions {odd}); (-1,-1): {get(-1, -1)}, (-1,-3): {get(-3, -1)}; "
      f"a solution exists exactly when nothing is ramified: {sum(r['splits'] for r in QA)} split, {sum(not r['splits'] for r in QA)} not (mismatches {mismatch})", len(QA))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
