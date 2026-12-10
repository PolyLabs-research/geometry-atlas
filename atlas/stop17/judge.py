"""Stop 17 judge: compare data/fields with data/expected/stop-17.json. A check on no rows fails.

  uv run python -m atlas.stop17.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/fields")
exp = json.loads(Path("data/expected/stop-17.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
GG, FT, PP, CY, FF, FS, PG = (load(x) for x in ("galois_groups", "factor_types", "period_polynomials", "cyclotomic_polynomials", "finite_fields",
                                                 "finite_field_subfields", "polygons"))
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


want = {p["polynomial"]: p for p in exp["polynomials"]}
bad = []
for g in GG:
    w = want[g["polynomial"]]
    if not (g["group"] == w["group"] and g["every_type_seen_is_in_group"] and g["types_of_share_1_percent_all_seen"] and g["largest_deviation"] <= exp["frequency_tolerance"]
            and g["discriminant_is_square"] == w["discriminant_is_square"] == g["group_has_only_even_permutations"]):
        bad.append(g["polynomial"])
judge("F1", not bad and len(GG) == 19, f"19 polynomials, {GG[0]['primes_used']:,} primes each: every factor type is a cycle type of the stated group, every common type is seen, "
      f"largest frequency deviation {max(g['largest_deviation'] for g in GG):.3f} (allowed {exp['frequency_tolerance']}); discriminant square exactly for "
      f"{[g['group'] for g in GG if g['discriminant_is_square']]} (failures {bad}); irreducibility shown by the degrees alone for {sum(g['irreducible_by_factor_degrees'] for g in GG)}", len(GG))
bad_a = [(r["p"], r["degree"]) for r in PP if not r["factor_degrees_as_predicted"] or r["primes_tested"] < 100]
bad_b = [c["n"] for c in CY if c["primes_where_factor_degrees_differ"]]
small = [c["n"] for c in CY if c["n"] < 105 and (c["smallest_coefficient"] < -1 or c["largest_coefficient"] > 1)]
c105 = next(c for c in CY if c["n"] == 105)
judge("F2", not bad_a and not bad_b and not small and c105["smallest_coefficient"] == -2 and all(c["degree"] == c["euler_phi"] for c in CY),
      f"(a) {len(PP)} period polynomials (p up to 43), {sum(r['primes_tested'] for r in PP):,} factorisations: all of one degree as predicted (failures {bad_a}); "
      f"(b) cyclotomic polynomials to n = 60 at primes below 200 (failures {bad_b}); (c) coefficients -1, 0, 1 below 105 (exceptions {small}), the 105th reaches {c105['smallest_coefficient']}",
      len(PP) + len(CY))
bad = [(s["p"], s["n"], s["d"]) for s in FS if s["fixed_by_d_th_power_of_frobenius"] != s["expected"] or not s["closed_under_plus_and_times"]
       or s["elements_of_degree_d"] != s["d_times_irreducibles_of_degree_d"]]
bad_f = [(f["p"], f["n"]) for f in FF if f["frobenius_order"] != f["n"] or f["subfields"] != f["divisors_of_n"]]
judge("F3", not bad and not bad_f and len(FF) == 14, f"14 fields up to {max(f['elements'] for f in FF)} elements: fixed sets of size p^gcd(d, n), all subfields; one subfield per "
      f"divisor; Frobenius of order n; elements by degree = d times the number of irreducible polynomials (failures {bad} {bad_f})", len(FS))
cons = [r["n"] for r in PG if r["constructible"]]
bad = [r["n"] for r in PG if r["degree"] * 2 != r["euler_phi"] or not r["identity_with_cyclotomic_exact"]]
joined = [r for r in PG if r["stop1_group"] is not None]
bad_j = [r["n"] for r in joined if r["stop1_crystallographic"] != (r["degree"] == 1)]
s17 = log["seventeen"]
judge("F4", cons == exp["constructible_3_to_100"] and not bad and not bad_j and len(joined) >= 8 and s17["difference"] < 1e-12,
      f"degree of the polynomial of 2 cos(2 pi / n) = phi(n)/2 and exact identity with the cyclotomic polynomial for n = 3 to 100 (failures {bad}); constructible: {len(cons)} values, as listed: {cons == exp['constructible_3_to_100']}; "
      f"17-gon formula off by {s17['difference']:.1e}; stop 1's {len(joined)} polygon groups crystallographic exactly when the degree is 1 (failures {bad_j}); "
      f"irreducibility shown by factor degrees for {sum(r['irreducible_by_factor_degrees'] for r in PG)} of {len(PG)}", len(PG))
orders = [g["group_order"] for g in GG]
not_solvable = sorted(g["group"] for g in GG if not g["solvable"])
a5 = json.loads(next(g for g in GG if g["group"] == "A5")["elements_by_order"])
judge("F5", orders == [p["order"] for p in exp["polynomials"]] and not_solvable == sorted(exp["not_solvable"]) and a5 == {k: v for k, v in exp["a5_elements_by_order"].items()}
      and log["a5_join"]["after_identifying_q_and_minus_q"] == exp["a5_elements_by_order"],
      f"orders {orders}; not solvable: {not_solvable}; A5 by order {a5} = stop 10's quaternions with q and -q identified {log['a5_join']['after_identifying_q_and_minus_q']}", len(GG))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
