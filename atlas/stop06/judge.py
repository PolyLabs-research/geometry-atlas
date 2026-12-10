"""Stop 6 judge: compare data/special with data/expected/stop-06.json. A check on no rows fails.

  uv run python -m atlas.stop06.judge
"""
import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/special")
exp = json.loads(Path("data/expected/stop-06.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
GB, SUB, IDS, CS, MG, GJ, QF, GE, SC = (load(x) for x in ("gaussian_binomials", "subspace_counts", "q_identities", "cyclic_sieving",
                                                           "matrix_groups", "geometry_join", "q_factorials", "gegenbauer", "sphere_constants"))
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


gb = {(g["n"], g["k"]): g for g in GB}
bad = [(s["q"], s["n"], s["k"]) for s in SUB if s["counted"] != s["gaussian_at_q"]]
badj = [g["geometry"] for g in GJ if g["points_stop5"] != g["points_gaussian"] or g["lines_stop5"] != g["lines_gaussian"]]
ex = (gb[(4, 2)]["coefficients"] == exp["gaussian_examples"]["4,2"] and gb[(3, 1)]["coefficients"] == exp["gaussian_examples"]["3,1"]
      and sum(c * 2 ** i for i, c in enumerate(gb[(5, 2)]["coefficients"])) == 155 and sum(c * 3 ** i for i, c in enumerate(gb[(4, 2)]["coefficients"])) == 130)
judge("Q1", not bad and not badj and ex, f"subspaces counted by brute force = Gaussian binomial at q ({len(SUB)} cases); stop 5's point and line counts agree; mismatches {bad} {badj}", len(SUB) + len(GJ))
bad = [(g["n"], g["k"]) for g in GB if g["coefficients"] != g["box_partition_counts"] or not g["symmetric"] or not g["unimodal"] or g["value_at_1"] != g["binomial"]]
judge("Q2", not bad, f"coefficients = partitions in a box; symmetric, unimodal; value at q = 1 is the binomial; mismatches {bad}", len(GB))
bad = [q["n"] for q in QF if q["stop5_length_counts"] is None or q["q_factorial"] != q["stop5_length_counts"]]
judge("Q3", not bad, f"q-factorial of n = stop 5's permutations by length, n = 2..9; mismatches {bad}", len(QF))
bad = [(i["identity"], i["m"], i["n"], i["k"]) for i in IDS if not i["ok"]]
judge("Q4", not bad, f"q-binomial theorem and q-Vandermonde identity; failures {bad[:5]}", len(IDS))
bad = [(c["n"], c["k"], c["d"]) for c in CS if abs(c["value_real"] - c["fixed_subsets"]) > 1e-6 or abs(c["value_imag"]) > 1e-6]
e = exp["cyclic_sieving_example"]
exok = next(c for c in CS if (c["n"], c["k"], c["d"]) == (e["n"], e["k"], e["d"]))["fixed_subsets"] == e["value"]
judge("Q5", not bad and exok, f"cyclic sieving: value at a root of unity = subsets fixed by the rotation; failures {bad[:5]}", len(CS))
bad = [(m["q"], m["n"]) for m in MG if m["order_from_q_factorial"] != m["order_by_product"] or m["order_by_counting"] not in (None, m["order_by_product"])]
badg = [g["geometry"] for g in GJ if g["symmetries_stop5"] != g["symmetries_from_q_factorial"]]
mg = {(m["q"], m["n"]): m["order_from_q_factorial"] for m in MG}
exok = mg[(3, 2)] == 48 and mg[(2, 3)] == 168 and mg[(2, 4)] == 20160
n_counted = sum(1 for m in MG if m["order_by_counting"] is not None)
judge("Q6", not bad and not badg and exok, f"matrix group sizes from the q-factorial = product formula = direct count ({n_counted} counted); "
      f"stop 5's 16 symmetry sizes reproduced; mismatches {bad} {badg}", len(MG) + len(GJ))

bad = [(g["sphere_dim"], g["degree"]) for g in GE if not g["hypergeometric_ok"]]
judge("P1", not bad, f"recurrence = hypergeometric series, exactly; mismatches {bad}", len(GE))
bad = [(g["sphere_dim"], g["degree"]) for g in GE if not g["equation_ok"]]
judge("P2", not bad, f"differential equation with eigenvalue k(k+n-1), exactly; mismatches {bad}", len(GE))
bad = [(g["sphere_dim"], g["degree"]) for g in GE if not (g["norm_is_one_over_harmonics"] and g["orthogonal_to_lower"])
       or (g["harmonics_stop4"] is not None and g["harmonics_stop4"] != g["harmonics"]) or (g["harmonics_stop3"] is not None and g["harmonics_stop3"] != g["harmonics"])]
n3 = sum(1 for g in GE if g["harmonics_stop3"] is not None)
n4 = sum(1 for g in GE if g["harmonics_stop4"] is not None)
judge("P3", not bad and n3 > 0 and n4 > 0, f"orthogonal; square integrates to 1 / harmonics (joined to stop 3 on {n3} rows, stop 4 on {n4}); mismatches {bad}", len(GE))
cl = [g for g in GE if g["classical_form_ok"] is not None]
bad = [(g["sphere_dim"], g["degree"]) for g in cl if not g["classical_form_ok"]]
judge("P4", not bad and {g["sphere_dim"] for g in cl} == {1, 2, 3}, f"Chebyshev on the circle, Rodrigues on the 2-sphere, U_k/(k+1) on the 3-sphere; mismatches {bad}", len(cl))

sc = {s["n"]: s for s in SC}
close = lambda a, b: abs(a - b) < 1e-9 * max(1.0, abs(b))
vals = close(sc[1]["area_of_unit_n_sphere"], 2 * math.pi) and close(sc[2]["area_of_unit_n_sphere"], 4 * math.pi) and \
    close(sc[3]["area_of_unit_n_sphere"], 2 * math.pi ** 2) and close(sc[6]["area_of_unit_n_sphere"], 16 * math.pi ** 3 / 15)
ratio = all(close(s["area_ratio_to_previous"], s["one_over_stop4_constant"]) for s in SC if s["n"] >= 1)
vpeak = max(SC, key=lambda s: s["volume_of_unit_ball_in_dimension_n"])["n"]
apeak = max(SC, key=lambda s: s["area_of_unit_n_sphere"])["n"] + 1
judge("C1", vals and ratio and vpeak == exp["ball_volume_peak_dimension"] and apeak == exp["sphere_area_peak_ambient_dimension"],
      f"areas 2pi, 4pi, 2pi^2, 16pi^3/15: {vals}; ratio = stop 4's constant: {ratio}; ball volume peaks in dimension {vpeak}; sphere area peaks in {apeak}-dimensional space", len(SC))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
