"""Stop 18 judge: compare data/analytic with data/expected/stop-18.json. A check on no rows fails.

  uv run python -m atlas.stop18.judge
"""
import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/analytic")
exp = json.loads(Path("data/expected/stop-18.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
SG, BG, BN, TH, CP, HN, CV = (load(x) for x in ("singularities", "bergman", "bergman_norms", "lattice_theta", "class_polynomials", "hodge_numbers", "convergence"))
log = json.loads((OUT / "build_log.json").read_text())
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


simple = [s for s in SG if s["kind"] == "simple"]
bad = [s["singularity"] for s in simple if not (s["milnor_number"] == s["tjurina_number"] == s["milnor_at_origin"] == s["tjurina_at_origin"] == s["nodes_of_diagram"]
       and s["degrees_match_exponents"])]
other = {s["singularity"]: [s["milnor_at_origin"], s["tjurina_at_origin"]] for s in SG if s["kind"] == "other"}
stable = all(s["degrees_match_exponents"] for s in SG if s["kind"] == "other")
judge("Z1", not bad and [s["singularity"] for s in simple] == exp["simple_singularities"] and other == exp["other_singularities"] and stable,
      f"16 simple singularities: Milnor = Tjurina = nodes of the diagram, weighted degrees times h = stop 1's exponents minus 1 (failures {bad}); others {other}", len(SG))
ball_J, bidisc_J = 9 * math.pi ** 2 / 2, 4 * math.pi ** 2
kern_bad = [(b["domain"], b["abs_z"], b["abs_w"]) for b in BG if b["closed_form"] is not None and b["relative_error"] > 1e-8]
J_bad = [(b["domain"], b["abs_z"], b["abs_w"]) for b in BG if (b["domain"] == "ball" and abs(b["J"] / ball_J - 1) > 1e-6) or (b["domain"] == "bidisc" and abs(b["J"] / bidisc_J - 1) > 1e-6)]
norm_bad = [(n["domain"], n["a"], n["b"]) for n in BN if n["relative_difference"] > 1e-8]
egg = {(b["abs_z"], b["abs_w"]): b["J"] for b in BG if b["domain"].startswith("egg")}
egg_change = [abs(egg[p] / egg[(0.0, 0.0)] - 1) for p in ((0.5, 0.0), (0.0, 0.5))]
judge("Z2", not kern_bad and not J_bad and not norm_bad and all(c > 0.01 for c in egg_change),
      f"kernels equal the closed forms on {sum(1 for b in BG if b['closed_form'] is not None)} points (failures {kern_bad}); J = 9 pi^2/2 on the ball and 4 pi^2 on the bidisc "
      f"(failures {J_bad}); norms agree with quadrature (failures {norm_bad}); egg: J changes by {egg_change[0]:.2%} to (0.5, 0) and {egg_change[1]:.2%} to (0, 0.5), "
      f"predicted more than 1% for both", len(BG))
am = exp["amendment_1"]
same = [abs(egg[(r, 0.0)] / egg[(0.0, 0.0)] - 1) for r in am["egg_same_along_w_0"]["radii"]]
along = [egg[(0.0, s)] for s in am["egg_along_z_0"]["radii"]]
judge("Z2b", max(same) < am["egg_same_along_w_0"]["relative_tolerance"] and all(a < b for a, b in zip(along, along[1:]))
      and abs(along[-1] / ball_J - 1) < am["egg_along_z_0"]["last_within_of_ball_value"],
      f"(amendment) egg: J along w = 0 differs from the origin by at most {max(same):.1e}; along z = 0 it runs {[round(a, 4) for a in along]}, "
      f"ending {abs(along[-1] / ball_J - 1):.1e} from the ball's {ball_J:.4f}", len(egg))
bad_t = [(t["lattice"], t["norm"]) for t in TH if t["vectors_stop7"] != t["formula"]]
one = {str(c["minus_discriminant"]): int(c["j_if_class_number_1"]) for c in CP if c["class_number"] == 1}
bad_c = [c["minus_discriminant"] for c in CP if not c["whole_number_coefficients"] or c["forms"] != c["class_number"]]
ram = log["ramanujan"]
judge("Z3", not bad_t and one == exp["class_number_one"] and not bad_c and int(ram["nearest_whole_number"]) == exp["ramanujan"]["integer"]
      and float(ram["distance_from_whole_number"]) < exp["ramanujan"]["within"] and len({t["lattice"] for t in TH}) == 2,
      f"(a) {len(TH)} shells of E8 and D4 equal the divisor sums (failures {bad_t}); (b) class number 1 at {sorted(map(int, one))} with j = {[one[k] for k in sorted(one, key=int)]}; "
      f"(c) {len(CP)} class polynomials with whole-number coefficients (failures {bad_c}; largest class number {max(c['class_number'] for c in CP)}); "
      f"(d) e^(pi sqrt 163) is {ram['distance_from_whole_number']} from {ram['nearest_whole_number']}", len(TH) + len(CP))
curves = {str(h["degree"]): h["genus"] for h in HN if h["kind"].startswith("curve")}
surfaces = {str(h["degree"]): [h["h20"], h["h11"], h["euler_characteristic"]] for h in HN if h["kind"].startswith("surface")}
second = [h for h in HN if h["second_equation"]]
bad_s = [h["second_equation"] for h in second if h["second_hilbert_function"] != h["hilbert_function"][:len(h["second_hilbert_function"])]]
judge("Z4", curves == exp["plane_curve_genus"] and surfaces == exp["surfaces"] and not bad_s and len(second) == 3,
      f"genus of plane curves {list(curves.values())}; surfaces (h20, h11, Euler) {list(surfaces.values())}; the same Hilbert function for {[h['second_equation'] for h in second]} (failures {bad_s})", len(HN))
worst = max(v["error"] for v in CV)
judge("Z5", worst < exp["convergence_tolerance"] and len({v["series"] for v in CV}) == 4,
      f"4 series, {len(CV)} radii: largest error of the boundary estimated at degree 400 is {worst:.4f} (allowed {exp['convergence_tolerance']})", len(CV))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
