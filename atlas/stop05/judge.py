"""Stop 5 judge: compare data/combinatorics with data/expected/stop-05.json. A check on no rows fails.

  uv run python -m atlas.stop05.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/combinatorics")
exp = json.loads(Path("data/expected/stop-05.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
GEO, STS, PL, ARR, HV, CS = load("geometries"), load("steiner_triple_systems"), load("plane_orders"), load("arrangements"), load("shape_h_vectors"), load("coxeter_statistics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


bad = []
for g in GEO:
    q = g["q"]
    if g["kind"] == "projective plane":
        want = (q * q + q + 1, q * q + q + 1, q + 1, q + 1, 1)
        extra = g["blocks_meet_in"] == [1]
    elif g["kind"] == "affine plane":
        want, extra = (q * q, q * q + q, q, q + 1, 1), True
    else:
        want, extra = (q ** 3 + q * q + q + 1, (q * q + 1) * (q * q + q + 1), q + 1, q * q + q + 1, 1), True
    if (g["v"], g["b"], g["k"], g["r"], g["lambda"]) != want or not g["is_2_design"] or not extra:
        bad.append(g["geometry"])
judge("D1", not bad and len(GEO) == 16, f"16 geometries are 2-designs with the predicted parameters; mismatches {bad}", len(GEO))
got = {g["geometry"]: g["symmetries"] for g in GEO}
bad = {k: (got.get(k), v) for k, v in exp["plane_automorphisms"].items() if got.get(k) != v}
bad_formula = [g["geometry"] for g in GEO if g["symmetries"] != g["symmetries_by_formula"]]
judge("D2", not bad and not bad_formula, f"symmetry group sizes by search = predicted = formula; mismatches {bad} {bad_formula}", len(GEO))
bad = [s["points"] for s in STS if s["labelled_systems"] != exp["steiner_triple_systems"][str(s["points"])]["labelled"] or not s["unique"]]
judge("D3", not bad, f"triple systems: {[(s['points'], s['labelled_systems'], s['symmetries_of_one']) for s in STS]} (points, labelled, symmetries); "
      f"labelled = v!/symmetries; mismatches {bad}", len(STS))
pp = [p["order"] for p in PL if p["prime_power"]]
br = [p["order"] for p in PL if p["bruck_ryser_excludes"]]
judge("D4", pp == exp["prime_powers_up_to_30"] and br == exp["bruck_ryser_excluded_up_to_30"], f"prime powers {pp}; ruled out by Bruck-Ryser {br}", len(PL))

built = [a for a in ARR if a["built"]]
bad = [a["group"] for a in built if a["characteristic_polynomial"] != a["expected_polynomial"] or a["regions"] != a["group_order"]]
judge("M1", not bad and len(built) >= 20, f"{len(built)} of {len(ARR)} arrangements built; characteristic polynomial = product of (t - exponent), regions = group order; mismatches {bad}", len(built))
bad = [a["group"] for a in built if a["moebius_abs_per_rank"] != a["stop3_fixed_space_counts"][::-1]]
judge("M2", not bad, f"sums of |Moebius| per rank = stop 3's fixed-space counts; mismatches {bad}", len(built))
rk2 = [a for a in built if a["rank"] >= 2]
bad = [a["group"] for a in rk2 if a["pairs_covered_by_rank2_flats"] != a["pairs_of_mirrors"]]
judge("M3", not bad, f"every pair of mirrors in exactly one rank-2 flat; mismatches {bad}", len(rk2))


def stirling2(n, k):
    S = [[0] * (k + 1) for _ in range(n + 1)]
    S[0][0] = 1
    for i in range(1, n + 1):
        for j in range(1, k + 1):
            S[i][j] = j * S[i - 1][j] + S[i - 1][j - 1]
    return S[n][k]


by = {a["group"]: a for a in built}
bad, n = [], 0
for name, bell in exp["bell_numbers_type_A"].items():
    a, m = by.get(name), int(name[1:])
    n += 1
    if a is None or a["flats"] != bell or a["flats_per_rank"] != [stirling2(m + 1, m + 1 - k) for k in range(m + 1)]:
        bad.append(name)
for name, bases in exp["bases_type_A"].items():
    n += 1
    if by[name]["bases"] != bases:
        bad.append(name + " bases")
for name, total in exp["dowling_numbers_type_B"].items():
    n += 1
    if by[name]["flats"] != total:
        bad.append(name + " total")
for name, per in exp["flats_per_rank"].items():
    n += 1
    if by[name]["flats_per_rank"] != per:
        bad.append(name + " per rank")
judge("M4", not bad, f"type A: Stirling and Bell numbers, Cayley's count of bases; type B totals; H3 and B3 by rank; mismatches {bad}", n)

bad = [h["shape"] for h in HV if not h["dehn_sommerville_ok"]]
judge("F1", not bad, f"h-vector symmetric for {sum(h['simple'] for h in HV)} simple and {sum(h['simplicial'] for h in HV)} simplicial shapes; mismatches {bad[:5]}", len(HV))
bad = [h["shape"] for h in HV if not (h["g_nonnegative"] and h["m_sequence_ok"])]
judge("F2", not bad, f"g-theorem conditions; mismatches {bad[:5]}", len(HV))
bad = [c["group"] for c in CS if c["descent_counts"] != c["h_of_fully_ringed_polytope"]]
bad += [k for k, v in exp["eulerian"].items() if next(c for c in CS if c["group"] == k)["descent_counts"] != v]
judge("F3", not bad and len(CS) == 29, f"h-vector of the fully ringed polytope = descent counts for {len(CS)} groups; Eulerian numbers for {len(exp['eulerian'])} of them; mismatches {bad}", len(CS))
bad = [c["group"] for c in CS if c["length_counts"] != c["length_counts_from_degrees"] or c["longest_elements"] != 1 or c["longest_length"] != c["stop1_reflections"]]
judge("F4", not bad, f"length counts = product over degrees; one longest element, of length = number of mirrors; mismatches {bad}", len(CS))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
