"""Stop 8 judge: compare data/linear with data/expected/stop-08.json. A check on no rows fails.

  uv run python -m atlas.stop08.judge
"""
import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/linear")
exp = json.loads(Path("data/expected/stop-08.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
SM, PL, CH, SP, SG, CL, VF, SJ = (load(x) for x in ("smith_normal_forms", "plane_matrices", "character_determinants", "cartan_spectra",
                                                     "signatures", "clifford", "vector_fields_on_spheres", "spin_join"))
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def cartan_factors(name):
    fam, n = name[0], int(name[1:])
    if fam == "A":
        return [n + 1]
    if fam in "BC":
        return [2]
    if fam == "D":
        return [4] if n % 2 else [2, 2]
    return {"E6": [3], "E7": [2], "E8": [], "F4": [], "G2": []}[name]


def gram_factors(name):
    fam, n = name[0], int(name[1:])
    if fam in "ADE":
        return cartan_factors(name)
    if fam == "B":
        return [2] * n
    if fam == "C":
        return [4] if n % 2 else [2, 2]
    return {"F4": [2, 2], "G2": [3]}[name]


centre_name = lambda f: "1" if not f else ("x".join(f"Z{x}" for x in f))
cart = [s for s in SM if s["matrix"] == "Cartan matrix"]
bad = [s["algebra"] for s in cart if s["invariant_factors"] != cartan_factors(s["algebra"]) or centre_name(s["invariant_factors"]) != s["stop2_centre"]
       or s["product_of_diagonal"] != abs(s["determinant"])]
judge("M1", not bad, f"Smith normal form of each Cartan matrix = stop 2's centre; mismatches {bad}", len(cart))
gram = [s for s in SM if s["matrix"] != "Cartan matrix"]
bad = [(s["algebra"], s["invariant_factors"]) for s in gram if s["invariant_factors"] != gram_factors(s["algebra"]) or s["product_of_diagonal"] != abs(s["determinant"])]
judge("M2", not bad, f"Smith normal form of each root-lattice Gram matrix; mismatches {bad}", len(gram))
bad = [p["plane"] for p in PL if p["rank_over_rationals"] != p["points"] or p["det_N_Nt"] != p["det_formula"]
       or p["rank_mod_p"] != exp["plane_rank_mod_p"][str(p["q"])] or p["rank_mod_p"] != p["hamada_formula"]]
judge("M3", not bad and len(PL) == 7, f"planes: full rank, det(N N^T) = (q+1)^2 q^(v-1), rank mod p {[p['rank_mod_p'] for p in PL]}; mismatches {bad}", len(PL))
bad = [c["group"] for c in CH if c["det_squared"] != c["product_of_centraliser_orders"]]
judge("M4", not bad, f"det(character table)^2 = product of centraliser orders, {len(CH)} whole-number tables; mismatches {bad}", len(CH))
bad = [s["algebra"] for s in SP if s["max_difference"] > 1e-9 or s["largest_imaginary_part"] > 1e-9]
judge("S1", not bad, f"Cartan eigenvalues = 2 - 2cos(pi m / h) from stop 1 (largest difference {max(s['max_difference'] for s in SP):.1e}); mismatches {bad}", len(SP))
want = {"finite": lambda g: (g["rank"], 0, 0), "flat": lambda g: (g["rank"] - 1, 1, 0), "hyperbolic compact": lambda g: (g["rank"] - 1, 0, 1)}
bad = [g["group"] for g in SG if (g["positive"], g["zero"], g["negative"]) != want[g["kind"]](g)]
simply = [g for g in SG if g["all_labels_3"] and g["rank"] >= 2]
cmp = {"finite": lambda x: x < 2 - 1e-9, "flat": lambda x: abs(x - 2) <= 1e-9, "hyperbolic compact": lambda x: x > 2 + 1e-9}
bad += [g["group"] + " (adjacency)" for g in simply if not cmp[g["kind"]](g["adjacency_largest_eigenvalue"])]
judge("S2", not bad, f"signatures of {len(SG)} Gram matrices match their kind; adjacency eigenvalue below, at, above 2 for {len(simply)} diagrams with all labels 3; mismatches {bad}", len(SG))
neg = [c["smallest_real_module"] for c in CL if c["squares"] == "negative"]
pos = [c["smallest_real_module"] for c in CL if c["squares"] == "positive"]
same = all(len(c["sizes_seen_in_61_greedy_runs"]) == 1 for c in CL)
exh = all(c["exhaustive_family_size"] in (None, c["family_size"]) for c in CL)
period = all(neg[n + 8] == 16 * neg[n] and pos[n + 8] == 16 * pos[n] for n in range(3))
judge("K1", neg == exp["clifford_module_dim_negative"] and pos == exp["clifford_module_dim_positive"] and same and exh and period,
      f"negative squares {neg}; positive squares {pos}; every greedy run the same size: {same}; exhaustive search agrees for n <= 6: {exh}; period 8: {period}", len(CL))
bad = [j["n"] for j in SJ if j["sum"] != j["complex_spinor_dimension"]]
judge("K2", not bad, f"complex spinor dimension = stop 2's spin representations for so(5) to so(17); mismatches {bad}", len(SJ))
bad = [v["N"] for v in VF if v["largest_k_with_module_dividing_N"] != v["radon_hurwitz_minus_1"]]
vf = {v["N"]: v["largest_k_with_module_dividing_N"] for v in VF}
ex = all(vf[int(k)] == v for k, v in exp["vector_fields_on_spheres"].items() if k != "odd") and all(vf[N] == 0 for N in range(1, 33, 2))
judge("K3", not bad and ex, f"vector fields on spheres from the module sizes = Radon-Hurwitz, N = 1..32 (N = 2, 4, 8, 16, 32 give {[vf[N] for N in (2, 4, 8, 16, 32)]}); mismatches {bad}", len(VF))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
