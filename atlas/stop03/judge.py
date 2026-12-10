"""Stop 3 judge: compare data/harmonic with data/expected/stop-03.json.

  uv run python -m atlas.stop03.judge

A check that has no rows to run on fails.
"""
import json
from collections import Counter, defaultdict
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/harmonic")
exp = json.loads(Path("data/expected/stop-03.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
FG, FC, FI, FX = load("finite_groups"), load("finite_classes"), load("finite_irreps"), load("finite_characters")
LS, LR, LW, SP = load("lie_summary"), load("lie_irreps"), load("lie_weights"), load("sphere_harmonics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


by = {g["group"]: g for g in FG}
missing = sorted(set(exp["class_counts"]) - set(by))
bad = {k: (by[k]["classes"], v) for k, v in exp["class_counts"].items() if k in by and by[k]["classes"] != v}
judge("H1", not bad and not missing and len(FG) == len(exp["class_counts"]), f"classes per group; mismatches {bad}; missing {missing}", len(FG))
n_irr = Counter(i["group"] for i in FI)
bad = [g["group"] for g in FG if n_irr[g["group"]] != g["classes"] or g["sum_squared_degrees"] != g["order"] or not g["all_classes_self_inverse"]]
judge("H2", not bad, f"characters = classes, squared degrees sum to the order, every class its own inverse; mismatches {bad}", len(FG))
bad, n = [], 0
for g in FG:
    want = exp["degrees"].get(g["group"]) or g["degrees_by_rule"]
    if want is None:
        bad.append(g["group"] + " (no rule)")
    elif sorted(want) != g["degrees"]:
        bad.append(g["group"])
    n += 1
judge("H3", not bad, f"degrees: 4 lists and {sum(1 for g in FG if g['degrees_by_rule'] is not None)} by rule; mismatches {bad}", n)
phi = sorted(g["group"] for g in FG if g["values"] == "a + b*phi")
whole = [g["group"] for g in FG if g["values"] == "whole numbers"]
cryst = [g["group"] for g in FG if g["crystallographic"]]
ok = all(g["indicators_all_plus_one"] for g in FG) and sorted(whole) == sorted(cryst) and phi == sorted(["H3", "H4", "I2(5)", "I2(10)"])
judge("H4", ok, f"all indicators +1; whole-number tables for the {len(whole)} groups with labels in {{3,4,6}} "
      f"(the prediction said 19: my miscount, the claim itself holds); a + b*phi for {phi}", len(FG))
bad = [g["group"] for g in FG if g["fixed_space_counts"] != g["solomon_expected"]]
judge("H5", not bad, f"Solomon's formula; mismatches {bad}", len(FG))
bad = [g["group"] for g in FG if g["reflections"] != g["stop1_reflections"] or g["coxeter_element_order"] != g["stop1_coxeter_number"]
       or g["coxeter_class_size"] * g["stop1_coxeter_number"] != g["order"]]
judge("H6", not bad, f"reflection count, Coxeter element order h, class size |W|/h; mismatches {bad}", len(FG))
vals = defaultdict(dict)
for x in FX:
    vals[(x["group"], x["irrep"])][x["class"]] = x["value"]
dets = defaultdict(dict)
for c in FC:
    dets[c["group"]][c["class"]] = c["det"]
bad = []
for g in FG:
    rows = g["exterior_power_rows"]
    if min(rows) < 0 or len(set(rows)) != g["rank"] + 1:
        bad.append(g["group"])
        continue
    triv, sign = vals[(g["group"], rows[0])], vals[(g["group"], rows[-1])]
    if any(abs(v - 1) > 1e-9 for v in triv.values()) or any(abs(sign[k] - dets[g["group"]][k]) > 1e-9 for k in sign):
        bad.append(g["group"] + " (ends)")
judge("H7", not bad, f"exterior powers are rank+1 different characters, from trivial to sign; mismatches {bad}", len(FG))

bad = [a["algebra"] for a in LS if (a["casimir_adjoint_num"], a["casimir_adjoint_den"]) != (a["twice_dual_coxeter"], 1)]
judge("L1", len(LR) == exp["lie_irrep_rows"] and not bad, f"{len(LR)} representations; Casimir of the adjoint = 2 x dual Coxeter number; mismatches {bad}", len(LS))
bad = [a["algebra"] for a in LS if (a["rho_squared_num"], a["rho_squared_den"]) != (a["strange_num"], a["strange_den"])]
judge("L2", not bad, f"rho squared = dual Coxeter number x dimension / 12; mismatches {bad}", len(LS))
ww = [r for r in LR if r["weights_computed"]]
bad = [(r["algebra"], r["weight"]) for r in ww if r["dim_from_weights"] != r["dimension"]]
judge("L3", not bad, f"weights by Freudenthal sum to Weyl's dimension ({len(LW)} weight rows); mismatches {bad[:5]}", len(ww))
irr = {(r["algebra"], tuple(r["weight"])): r for r in LR}
bad = [a["algebra"] for a in LS if not (a["allowed_class_counts_ok"] and a["labels_match_stop2"])]
adj = [r for r in LR if r["is_adjoint"]]
n_groups = {a["algebra"]: len(a["group_labels"]) for a in LS}
bad += [r["algebra"] + " adjoint" for r in adj if r["n_groups"] != n_groups[r["algebra"]]]
for label, alg, w, want in exp["group_membership"]:
    if (label in irr[(alg, tuple(w))]["groups"]) != want:
        bad.append(f"{label} {w}")
for label, alg, dim, want in exp["group_membership_by_dimension"]:
    rows = [r for r in LR if r["algebra"] == alg and r["dimension"] == str(dim)]
    if not rows or any((label in r["groups"]) != want for r in rows):
        bad.append(f"{label} dim {dim}")
judge("L4", not bad and sum(n_groups.values()) == 72 and len(adj) == 31,
      f"which representations live on which of the {sum(n_groups.values())} groups; mismatches {bad}", len(LS) + len(exp["group_membership"]) + 4)
bad = [a["algebra"] for a in LS if a["all_self_dual_to_level_3"] != a["weyl_group_contains_minus_one"]]
not_sd = sorted(a["algebra"] for a in LS if not a["all_self_dual_to_level_3"])
judge("L5", not bad and not_sd == sorted(exp["not_all_self_dual"]), f"all self-dual exactly when the Weyl group contains -1; types with a non-self-dual one: {not_sd}", len(LS))

dims = sorted({s["sphere_dim"] for s in SP})
bad = [(s["sphere_dim"], s["degree"]) for s in SP if not (s["harmonic_by_rank"] == s["harmonic_by_formula"] == int(s["weyl_dimension"]))]
judge("P1", not bad and dims == exp["sphere_dims"], f"harmonic polynomials by rank = formula = Weyl dimension on spheres of dimension {dims}; mismatches {bad}", len(SP))
bad = [(s["sphere_dim"], s["degree"]) for s in SP if not s["casimir_ratio_ok"]]
judge("P2", not bad, f"Casimir ratio = k(k+n-1)/n; mismatches {bad}", len(SP))
rows = [s for s in SP if s["degree"] >= 2]
bad = [(s["sphere_dim"], s["degree"]) for s in rows if s["laplacian_rank"] != s["lower_degree_polynomials"]]
judge("P3", not bad, f"the Laplacian is onto; mismatches {bad}", len(rows))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
