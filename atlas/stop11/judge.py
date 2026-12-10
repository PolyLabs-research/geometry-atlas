"""Stop 11 judge: compare data/category with data/expected/stop-11.json. A check on no rows fails.

  uv run python -m atlas.stop11.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/category")
exp = json.loads(Path("data/expected/stop-11.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
OB, MK, AR, BU, HU, GH, SA, ST = (load(x) for x in ("orbit_objects", "table_of_marks", "arrows", "burnside_products", "hurewicz", "group_homology",
                                                     "schema_arrows", "schema_triangles"))
log = json.loads((OUT / "build_log.json").read_text())
orders = exp["subgroup_orders"]
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


name = lambda factors: " + ".join(f"Z{t}" for t in factors) if factors else "0"
cat = log["category"]
table = {(m["source_order"], m["target_order"]): m["arrows"] for m in MK}
bad = [(h, k) for i, h in enumerate(orders) for j, k in enumerate(orders) if table[h, k] != exp["table_of_marks"]["rows"][i][j]]
judge("C1", not bad and cat["arrows"] == exp["arrows"] and cat["isomorphisms"] == exp["isomorphisms"] and cat["composition_well_defined"] and cat["identities"]
      and cat["associative_on_sampled_triples"] and [o["subgroup_order"] for o in OB] == orders,
      f"table of marks equals the hand calculation (mismatches {bad}); {cat['arrows']} arrows, {cat['isomorphisms']} isomorphisms; composition well defined on "
      f"{cat['composable_pairs']:,} pairs, identities, associative on {cat['triples_sampled']:,} sampled triples", len(MK))
bad = [(b["order_1"], b["order_2"]) for b in BU if not b["marks_multiply"] or b["points"] != b["points_expected"]]
named = {f"{b['order_1']}x{b['order_2']}": json.loads(b["decomposition"]) for b in BU}
bad_named = {k: named.get(k) for k, v in exp["burnside_named"].items() if named.get(k) != v}
judge("C2", not bad and not bad_named and len(BU) == 78, f"{len(BU)} products split into {sum(b['double_cosets'] for b in BU)} orbits, marks multiply (failures {bad}); "
      f"named cases {['%s = %s' % (k, named[k]) for k in exp['burnside_named']]} (mismatches {bad_named})", len(BU))
fn = log["functor"]
bad = [(a["source_order"], a["target_order"], a["coset"]) for a in AR if not a["chain_map"] or a["degree_in_dimension_3"] != a["index"] or not a["degree_is_exact_multiple"]]
judge("C3", not bad and fn["all_chain_maps"] and fn["identities_to_identities"] and fn["composition_respected"] and len(AR) == exp["arrows"],
      f"{len(AR)} cell maps commute with the boundaries; composition respected on {fn['pairs_checked']:,} pairs; identities to identities; "
      f"degree in dimension 3 = |K|/|H| for every arrow (failures {bad})", len(AR))
ek = exp["kernel_cokernel_of_abelianised_map"]
bad = [(a["source_order"], a["target_order"], a["coset"]) for a in AR if not a["cone_as_expected"]]
bad_kc = sorted({f"{a['source_order']}->{a['target_order']}" for a in AR if not a["isomorphism"]
                 and (a["kernel_on_h1"] != ek[f"{a['source_order']}->{a['target_order']}"]["kernel"] or a["cokernel_on_h1"] != ek[f"{a['source_order']}->{a['target_order']}"]["cokernel"])})
bad_iso = [a["coset"] for a in AR if a["cone_has_no_homology"] != a["isomorphism"] or (a["isomorphism"] and (a["kernel_on_h1"] or a["cokernel_on_h1"]))]
pairs = {(a["source_order"], a["target_order"]) for a in AR if not a["isomorphism"]}
judge("C4", not bad and not bad_kc and not bad_iso and len(pairs) == 41, f"cone homology = 0, cokernel, kernel, Z/index, 0 for all {len(AR)} arrows (failures {bad}); kernel and cokernel as listed "
      f"for all {len(pairs)} pairs of kinds (mismatches {bad_kc}); no homology exactly for the {sum(a['isomorphism'] for a in AR)} isomorphisms (exceptions {bad_iso})", len(AR))
bad = [h["subgroup_order"] for h in HU if not (h["loops_are_cycles"] and h["homomorphism"] and h["kernel_is_commutator_subgroup"] and h["onto"])]
bad_nat = [(a["source_order"], a["target_order"], a["coset"]) for a in AR if not a["natural"]]
judge("C5", not bad and not bad_nat and len(HU) == 12, f"path rule: homomorphism onto H1 with kernel the commutator subgroup on {len(HU)} spaces ({sum(h['pairs_checked'] for h in HU):,} "
      f"pairs; failures {bad}); commutes with all {len(AR)} arrows ({sum(a['loops_checked'] for a in AR):,} loops; failures {bad_nat})", len(HU) + len(AR))
bad, bad_bar, with_bar = [], [], []
for g in GH:
    o = g["subgroup_order"]
    zo = "0" if o == 1 else f"Z{o}"
    if g["group_homology_degrees_0_to_8"] != ["Z", g["made_abelian"], "0", zo, "0", g["made_abelian"], "0", zo, "0"]:
        bad.append(o)
    if g["bar_resolution_degrees_0_to_3"] is not None:
        with_bar.append(o)
        if g["bar_resolution_degrees_0_to_3"] != ["Z", g["made_abelian"], "0", zo]:
            bad_bar.append(o)
judge("C6", not bad and not bad_bar and set(exp["bar_resolution_orders"]) <= set(with_bar), f"spliced resolution: Z, H made abelian, 0, Z/|H|, 0, ... for all {len(GH)} groups (failures {bad}); "
      f"bar resolution agrees in degrees 1 to 3 for orders {with_bar} (failures {bad_bar}); predicted for {exp['bar_resolution_orders']}", len(GH))
bad = [g["subgroup_order"] for g in GH if g["space_cohomology"] != ["Z", "0", g["made_abelian"], "Z"]]
judge("C7", not bad, f"cohomology of the 12 spaces: Z, 0, H made abelian, Z (failures {bad})", len(GH))
sc = log["schema"]
not_total = [f"{a['table']}.{a['column']} ({a['missing']} missing, {a['dangling_values']} dangling)" for a in SA if not a["total_function"]]
tri_bad = [t["table"] for t in ST if t["mismatches"]]
flag = any(t["table"] == "topology/flag_manifolds" and t["rows"] > 0 for t in ST)
judge("C8", all(sc["keys_unique"].values()) and not not_total and not tri_bad and flag, f"{sc['tables']} tables, {len(SA)} declared join columns: 4 keys without repeats {all(sc['keys_unique'].values())}; "
      f"not total: {not_total}; {len(ST)} triangles on {sum(t['rows'] for t in ST)} rows, mismatches {tri_bad}", len(SA))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
