"""Stop 14 judge: compare data/rings with data/expected/stop-14.json. A check on no rows fails.

  uv run python -m atlas.stop14.judge
"""
import json
from math import comb
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/rings")
exp = json.loads(Path("data/expected/stop-14.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
IR, FR, OF, GS, GP, GE, BN = (load(x) for x in ("invariant_rings", "face_rings", "orbit_functions", "groebner_symmetric", "groebner_points",
                                                 "groebner_elimination", "betti_numbers"))
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


bad = []
for r in IR:
    n = r["group_order"]
    ok = r["generator_degrees"] == exp["generator_degrees"][str(n)] and r["both_primes_agree"] and r["invariants_equal_molien"] and r["molien_equals_stop13"] \
        and r["products_are_invariant"] and r["products_span_all_invariants"] and r["relations_are_multiples_of_one"]
    if n == 1:
        ok &= r["first_relation_degree"] is None
    else:
        ok &= r["first_relation_degree"] == r["predicted_relation_degree"] == sum(r["generator_degrees"]) - 2 and r["relations_at_first_degree"] == 1
    if not ok:
        bad.append(n)
judge("R1", not bad and len(IR) == 12, f"generators {[(r['group_order'], r['generator_degrees']) for r in IR]}; first relation in degree "
      f"{[r['first_relation_degree'] for r in IR]}, exactly one there, all others its multiples; invariants per degree = Molien's count; two primes agree (failures {bad})", len(IR))
bad, bad5, bad_l = [], [], []
for r in FR:
    if not r["equals_h_vector"]:
        bad.append(r["shape"])
    if r["stop5_h_vector"] is not None and r["stop5_h_vector"] != r["h_vector"]:
        bad5.append(r["shape"])
    if r["lefschetz_full"] is False:
        bad_l.append(r["shape"])
named = {r["name"]: r for r in FR}
shape_ok = named["icosahedron"]["quotient_dimensions"] == exp["h_vectors"]["icosahedron"] and named["5-orthoplex"]["quotient_dimensions"] == [comb(5, i) for i in range(6)] \
    and named["5-simplex"]["quotient_dimensions"] == [1] * 6 and all(r["quotient_dimensions"] == [1, r["vertices"] - 2, 1] for r in FR if r["dim"] == 2)
full = [r for r in FR if r["lefschetz_full"] is not None]
judge("R2", not (bad or bad5 or bad_l) and shape_ok and len(full) >= 20, f"{len(FR)} shapes (dimensions {sorted({r['dim'] for r in FR})}): quotient dimensions = h-vector (failures {bad}); "
      f"equal to stop 5's on {sum(1 for r in FR if r['stop5_h_vector'] is not None)} shapes (failures {bad5}); Lefschetz maps of full rank on {len(full)} shapes (failures {bad_l}); "
      f"singular values: smallest kept {min(r['smallest_kept_singular_ratio'] for r in FR):.1e}, largest dropped {max(r['largest_dropped_singular_ratio'] for r in FR):.1e}", len(FR))
bad = [r["algebra"] for r in OF if not (r["equal"] and r["both_primes_agree"] and r["points"] == r["weyl_order"] and r["new_in_each_degree"] == r["stop10_flag_manifold_betti"])]
judge("R3", not bad and [r["algebra"] for r in OF] == exp["orbit_groups"], f"{len(OF)} groups up to {max(r['points'] for r in OF):,} points: new functions per degree = stop 5's "
      f"elements by length = stop 10's Betti numbers of the flag manifold (failures {bad})", len(OF))
bad_a = [r["variables"] for r in GS if not (r["leading_terms_as_predicted"] and r["standard_monomials_by_degree"] == r["stop5_length_counts"]) or r["power_sums_give_same_basis"] is False]
bad_b = [(r["curve"], r["p"]) for r in GP if r["quotient_dimension"] != r["stop13_points_not_at_infinity"]]
bad_c = [r["n"] for r in GE if not r["is_X_to_n_minus_YZ"]]
judge("R4", not (bad_a or bad_b or bad_c) and len(GS) == 4 and len(GE) == 5 and sum(1 for r in GS if r["power_sums_give_same_basis"]) == 3,
      f"(a) leading terms x1, x2^2, .., xn^n and standard monomials = stop 5's counts for n = {[r['variables'] for r in GS]}; power sums give the same basis for n = 2, 3, 4 (failures {bad_a}); "
      f"(b) {len(GP)} point counts = stop 13 (failures {bad_b}); (c) X^n - YZ for n = {[r['n'] for r in GE]} (failures {bad_c})", len(GS) + len(GP) + len(GE))
bad = [r["complex"] for r in BN if (r["expected"] is not None and r["betti_numbers"] != r["expected"]) or not r["alternating_sum_matches_hilbert_series"]
       or r["resolution_length"] != r["vertices_minus_dimension"] or not r["symmetric"]]
ico = next(r for r in BN if r["complex"] == "icosahedron")
poly = {r["vertices"]: r["betti_numbers"] for r in BN if r["family"] == "polygon"}
poly_ok = all(poly[int(k)] == v for k, v in exp["betti"]["polygon"].items())
judge("R5", not bad and poly_ok and ico["betti_numbers"][:2] == exp["betti"]["icosahedron_start"] and len(ico["betti_numbers"]) == exp["betti"]["icosahedron_length"],
      f"{len(BN)} complexes: simplex surfaces 1, 1; orthoplexes binomial; polygons by the formula ({poly_ok}); icosahedron {ico['betti_numbers']}; "
      f"alternating sums = Hilbert series, length = vertices - dimension, symmetric (failures {bad})", len(BN))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
