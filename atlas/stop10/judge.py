"""Stop 10 judge: compare data/topology with data/expected/stop-10.json. A check on no rows fails.

  uv run python -m atlas.stop10.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/topology")
exp = json.loads(Path("data/expected/stop-10.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
SP, PS, LG, FM, GR = (load(x) for x in ("spherical_spaces", "polytope_surfaces", "lie_group_betti", "flag_manifolds", "grassmannians"))
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def projective(m):
    return ["Z"] + [("Z" if m % 2 else "0") if k == m else ("Z2" if k % 2 else "0") for k in range(1, m + 1)]


q = log["quaternions"]
judge("T1", q["closed"] and q["hull_faces"] == exp["cell_600_faces"] == q["stop1_f_vector"],
      f"{q['count']} quaternions closed under multiplication: {q['closed']}; hull faces {q['hull_faces']}, stop 1's 600-cell {q['stop1_f_vector']}; "
      f"same mutual angles as stop 1's vertices: {q['same_mutual_angles_as_stop1_vertices']}", q["count"])
orders = [s["subgroup_order"] for s in SP]
judge("T2", orders == exp["subgroup_class_orders"], f"{len(SP)} kinds of subgroup, orders {orders} ({sum(s['conjugate_subgroups'] for s in SP)} subgroups in all)", len(SP))
o = exp["other_homology"]
bad = [s["subgroup_order"] for s in SP if not (s["H0"] == o["H0"] and s["H2"] == o["H2"] and s["H3"] == o["H3"] and s["h1_free_rank"] == 0
       and s["h1_invariant_factors"] == exp["first_homology_by_order"][str(s["subgroup_order"])] == s["subgroup_made_abelian"])]
fake = [s["subgroup_order"] for s in SP if s["homology_of_the_3_sphere"]]
judge("T3", not bad and fake == [1, 120], f"H1 of the 12 quotients {[s['H1'] for s in SP]} = subgroup made abelian; H0 = Z, H2 = 0, H3 = Z throughout "
      f"(mismatches {bad}); homology of the 3-sphere for orders {fake}", len(SP))
ico = [p for p in PS if p["name"] == "icosahedron"]
e4 = exp["projective_plane_from_icosahedron"]
judge("T4", len(ico) == 1 and ico[0]["quotient_cells"] == e4["cells"] and ico[0]["quotient_homology"] == ["Z", "Z2", "0"],
      f"icosahedron with opposite points identified: cells {ico[0]['quotient_cells']}, homology {ico[0]['quotient_homology']}", len(ico))
simp = [p for p in PS if p["quotient_homology"] is not None]
bad = [p["shape"] for p in simp if p["quotient_homology"] != projective(p["surface_dim"])]
named = {"octahedron", "icosahedron", "16-cell", "600-cell", "5-orthoplex", "6-orthoplex", "7-orthoplex", "8-orthoplex"}
missing = sorted(named - {p["name"] for p in simp})
judge("T4b", not bad and not missing, f"{len(simp)} simplicial centrally symmetric shapes (dimensions {sorted({p['dim'] for p in simp})}) give the homology of projective space; "
      f"mismatches {bad}; named shapes missing {missing}; e.g. 8-orthoplex {next(p['quotient_homology'] for p in simp if p['name'] == '8-orthoplex')}", len(simp))
bad = [p["shape"] for p in PS if p["betti_mod_2"] != [1] + [0] * (p["surface_dim"] - 1) + [1] or not p["f_vector_matches_stop1"]]
sym = [p for p in PS if p["centrally_symmetric"]]
bad2 = [p["shape"] for p in sym if p["quotient_betti_mod_2"] != [1] * p["dim"]]
judge("T5", not bad and not bad2 and len(sym) > 0, f"{len(PS)} surfaces (dimensions 2 to 8, up to {log['surfaces']['largest_face_count']:,} faces) have mod-2 Betti numbers 1, 0, ..., 0, 1 "
      f"and stop 1's face counts (mismatches {bad}); {len(sym)} antipodal quotients all ones (mismatches {bad2})", len(PS))
el = exp["lie_groups"]
bad = [g["algebra"] for g in LG if not (g["total"] == 2 ** g["rank"] and g["symmetric"] and g["top_degree"] == g["dimension"] and g["b1"] == el["b1"]
       and g["b2"] == el["b2"] and g["b3"] == el["b3"] and g["matches_stop2_cohomology_degrees"])]
a1 = log["a1_join"]
a1_ok = a1["betti_from_degrees"] == [1, 0, 0, 1] and a1["computed_3_sphere"] == ["Z", "0", "0", "Z"] and a1["h1_of_quotient_by_order_2"] == a1["stop2_fundamental_group"] == "Z2"
judge("T6", not bad and a1_ok and len(LG) == 31, f"{len(LG)} Lie types: total 2^rank, symmetric, top degree = dimension, b1 = b2 = 0, b3 = 1 (failures {bad}); "
      f"A1 = computed 3-sphere and H1 of the quotient by order 2 = fundamental group of {a1['stop2_group']} ({a1['stop2_fundamental_group']}): {a1_ok}", len(LG))
direct = [f for f in FM if f["in_stop5"]]
bad = [f["algebra"] for f in FM if not (f["symmetric"] and f["total_is_weyl_order"] and f["top_is_positive_roots"])] + [f["algebra"] for f in direct if not f["equals_stop5_direct_count"]]
bad2 = [(g["n"], g["k"]) for g in GR if not (g["symmetric"] and g["euler_characteristic"] == g["binomial"] and g["equals_gaussian_coefficients"])]
judge("T7", not bad and not bad2 and len(direct) > 0, f"{len(FM)} flag manifolds ({len(direct)} checked against stop 5's direct count by length; failures {bad}); "
      f"{len(GR)} Grassmannians (failures {bad2}); odd degrees vanish by the cell structure (borrowed)", len(FM) + len(GR))
fl = log["real_flags_join"]
lines = [g for g in GR if g["computed_mod_2_of_orthoplex_quotient"] is not None]
bad_b = [g["n"] for g in lines if g["computed_mod_2_of_orthoplex_quotient"] != g["betti_even_degrees"]]
bad_c = [s["subgroup_order"] for s in SP if any(s[f"betti_mod_{p}"] != s[f"implied_mod_{p}"] for p in (2, 3, 5))]
a_ok = fl["computed_mod_2"] == exp["amendment_1"]["flags_in_real_3_space_mod2"] == fl["stop5_A2_length_counts"]
judge("T8", a_ok and not bad_b and len(lines) == 6 and not bad_c, f"(a) quotient by order 8 mod 2: {fl['computed_mod_2']} = stop 5's A2 by length {fl['stop5_A2_length_counts']}; "
      f"(b) orthoplex quotients in dimensions {[g['n'] for g in lines]} = stop 6's Gaussian binomial (n, 1) (mismatches {bad_b}); "
      f"(c) Betti numbers mod 2, 3, 5 of the 12 quotients as implied (mismatches {bad_c})", 1 + len(lines) + len(SP))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
