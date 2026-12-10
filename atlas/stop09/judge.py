"""Stop 9 judge: compare data/ktheory with data/expected/stop-09.json. A check on no rows fails.

  uv run python -m atlas.stop09.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/ktheory")
exp = json.loads(Path("data/expected/stop-09.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
W, KF, RR, CM, BT, CG = (load(x) for x in ("witt_groups", "k_of_finite_fields", "representation_rings", "clifford_modules", "bott", "class_groups"))
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


bad = [w["q"] for w in W if w["structure"] != exp["witt_groups"][str(w["q"])] or not (w["three_variable_forms_all_have_zero"]
       and w["binary_anisotropic_all_equivalent"] and w["representatives_anisotropic"] and w["sum_well_defined"])
       or (w["structure"] == "Z2xZ2") != w["minus_one_is_square"]]
judge("W1", not bad and len(W) == 6, f"Witt groups {[(w['q'], w['structure']) for w in W]}; mismatches {bad}", len(W))
bad = [k["q"] for k in KF if not k["k1_is_cyclic"] or k["k2_order"] != 1]
judge("W2", not bad and len(KF) == 53, f"K1 cyclic of order q - 1 and K2 trivial for {len(KF)} finite fields; mismatches {bad}", len(KF))
bad = [r["group"] for r in RR if not (r["all_non_negative"] and r["commutative"] and r["associative"] and r["trivial_is_unit"]) or r["max_rounding_error"] > 1e-6]
judge("R1", not bad and len(RR) == 24, f"{len(RR)} representation rings ({sum(r['nonzero_products'] for r in RR):,} non-zero products; largest multiplicity "
      f"{max(r['largest_multiplicity'] for r in RR)}); failures {bad}", len(RR))
withv = [r for r in RR if r["reflection_adams_values_ok"] is not None]
bad = [r["group"] for r in RR if r["adams_rounding_error"] > 1e-6] + [r["group"] for r in withv if not (r["reflection_adams_values_ok"] and r["reflection_adams_ring_ok"])]
judge("R2", not bad and len(withv) >= 20, f"chi(g^2) is a whole-number combination in all {len(RR)} rings (most negative coefficient {min(r['adams_most_negative'] for r in RR)}); "
      f"reflection representation identity on {len(withv)} groups; failures {bad}", len(RR))
real = [b["cokernel"] for b in sorted(BT, key=lambda b: b["k"]) if b["kind"] == "real"]
rel = all(c["relations_hold"] for c in CM)
judge("B1", real == exp["real_bott"] and rel and len(CM) == 11, f"real modules of dimensions {[c['module_dimension'] for c in CM]} satisfy the relations: {rel}; cokernels {real}", len(real))
cplx = [b["cokernel"] for b in sorted(BT, key=lambda b: b["k"]) if b["kind"] == "complex"]
judge("B2", cplx == exp["complex_bott"] and log["complex_gamma_relations_hold"], f"complex cokernels {cplx}", len(cplx))
bad = [c["minus_discriminant"] for c in CG if not (c["closed"] and c["associative"] and c["identity"] and c["inverses"] and c["commutative"])]
bad2 = [c["minus_discriminant"] for c in CG if c["two_rank"] != c["primes_dividing_D"] - 1]
judge("C1", not bad and not bad2 and len(CG) == 305, f"group axioms for {len(CG)} discriminants (failures {bad}); 2-rank = primes - 1 (failures {bad2})", len(CG))
cg = {c["minus_discriminant"]: c for c in CG}
bad = {D: cg[int(D)]["invariant_factors"] for D, v in exp["class_groups"].items() if cg[int(D)]["invariant_factors"] != v}
first = min(c["minus_discriminant"] for c in CG if not c["cyclic"])
n_non = sum(1 for c in CG if not c["cyclic"])
judge("C2", not bad and first == exp["first_non_cyclic_class_group"], f"named class groups (mismatches {bad}); first non-cyclic at {first}; {n_non} of {len(CG)} are not cyclic", len(exp["class_groups"]))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
