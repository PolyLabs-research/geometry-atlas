"""Stop 12 judge: compare data/manifolds with data/expected/stop-12.json. A check on no rows fails.

  uv run python -m atlas.stop12.judge
"""
import json
from collections import Counter
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/manifolds")
exp = json.loads(Path("data/expected/stop-12.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
C, S, P = load("census"), load("surfaces"), load("products")
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


bad = [c["class"] for c in C if c["order_by_coset_enumeration"] != c["group_order"] or not c["relators_hold_in_group"] or not c["generators_reach_whole_group"]]
big = [c for c in C if c["group_order"] == 120 and c["H1"] == "0"]
judge("M1", not bad and len(big) == 2 and all(c["order_by_coset_enumeration"] == 120 for c in big),
      f"{len(C)} spaces: the group presented by the cells has the subgroup's order and maps onto it (failures {bad}); generators from cells {sum(c['generators_from_cells'] for c in C)} "
      f"in all; the two mirror copies of the space with H1 = 0 have a fundamental group of order {[c['order_by_coset_enumeration'] for c in big]}", len(C))
cen = log["census"]
kinds = {}
for c in C:
    kinds.setdefault(c["kind"], c)
non_cyclic = Counter((k["group_order"], tuple(k["h1_invariant_factors"])) for k in kinds.values() if not k["group_cyclic"])
want = Counter((k["order"], tuple(k["h1"])) for k in exp["non_cyclic_kinds"])
bad_h = [c["class"] for c in C if c["H3"] != "Z" or c["H0"] != "Z" or c["H2"] != "0" or c["h1_invariant_factors"] != c["group_made_abelian"]]
self_mirror = sorted((k["group_order"], k["label"]) for k in kinds.values() if k["equals_its_mirror"])
judge("M2", cen["classes_under_rotations"] == exp["census_classes_under_rotations"] == len(C) and len(kinds) == exp["census_kinds_up_to_mirror"]
      and cen["self_mirror"] == exp["self_mirror_kinds"] and non_cyclic == want and not bad_h,
      f"{len(C)} classes under the {cen['rotations']:,} rotations, {len(kinds)} kinds up to mirror image, {cen['self_mirror']} equal to their mirror {self_mirror}; "
      f"non-cyclic kinds as predicted: {non_cyclic == want}; H0 = Z, H2 = 0, H3 = Z and H1 = group made abelian everywhere (failures {bad_h})", len(C))
lens = sorted([k["lens_n"], k["lens_q_up_to_mirror"]] for k in kinds.values() if k["group_cyclic"])
bad = [c["class"] for c in C if c["group_cyclic"] and c["h1_invariant_factors"] != ([c["lens_n"]] if c["lens_n"] > 1 else [])]
judge("M3", lens == sorted(exp["lens_spaces"]) and not bad, f"cyclic kinds are the lens spaces {['L(%d,%d)' % tuple(x) for x in lens]} (H1 failures {bad})", len(lens))
got = {f"{c['lens_n']},{c['lens_q_up_to_mirror']}": {x["linking_class"] for x in C if x["kind"] == c["kind"]} for c in C if c["group_cyclic"] and c["lens_n"] > 1}
bad = {k: sorted(map(str, v)) for k, v in got.items() if v != {exp["linking_class_smallest_member"][k]}}
judge("M4", not bad and set(got) == set(exp["linking_class_smallest_member"]), f"linking classes {dict((k, min(v)) for k, v in sorted(got.items()) if None not in v)} (mismatches {bad}); "
      f"L(5,1) vs L(5,2): {min(got['5,1'])} vs {min(got['5,2'])}; L(10,1) vs L(10,3): {min(got['10,1'])} vs {min(got['10,3'])}", len(got))
surf = {s["surface"]: s for s in S}
bad = [p for p, v in exp["surfaces_psl2"].items() if surf[f"X({p})"]["cells"] != v["cells"] or surf[f"X({p})"]["genus"] != v["genus"] or not surf[f"X({p})"]["orientable"]]
torus = surf["7-point torus"]
torus_ok = torus["cells"] == exp["fano_torus"]["cells"] and torus["orientable"] and torus["genus"] == 1 and "False" not in torus["note"]
joins = surf["X(3)"]["cells"] == surf["tetrahedron surface"]["cells"] and surf["X(5)"]["cells"] == surf["icosahedron surface"]["cells"] and "168 symmetries" in surf["X(7)"]["note"] \
    and log["psl2"]["7"]["group_order"] == 168
unclass = [s["surface"] for s in S if not s["matches_classification"]]
judge("M5", not bad and torus_ok and joins and not unclass, f"PSL(2,p) surfaces of genus {[surf['X(%s)' % p]['genus'] for p in exp['surfaces_psl2']]} (mismatches {bad}); 7-point torus {torus['cells']}, "
      f"genus {torus['genus']}: {torus_ok}; joins to stops 1 and 5: {joins}; all {len(S)} surfaces fit the classification (exceptions {unclass})", len(S))
prod = {p["product"]: p for p in P}
bad = [k for k, v in exp["products"].items() if prod[k]["betti"] != v or not prod[k]["torsion_free"]]
form = json.loads(prod["S2xS2"]["intersection_form"])
form_ok = form in ([[0, 1], [1, 0]], [[0, -1], [-1, 0]])
judge("M6", not bad and form_ok and len(P) == len(exp["products"]), f"{len(P)} products with Kuenneth's Betti numbers, no torsion (mismatches {bad}); intersection form of S2 x S2: {form}", len(P))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
