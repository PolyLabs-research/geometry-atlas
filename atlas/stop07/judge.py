"""Stop 7 judge: compare data/numbers with data/expected/stop-07.json. A check on no rows fails.

  uv run python -m atlas.stop07.judge
"""
import json
from fractions import Fraction
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/numbers")
exp = json.loads(Path("data/expected/stop-07.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
LAT, SH, CN, FG, IR, RC, PAL, SI = (load(x) for x in ("lattices", "lattice_shells", "class_numbers", "field_generators",
                                                       "irreducible_polynomials", "reciprocity", "paley_difference_sets", "singer_difference_sets"))
PT, PI, PJ, PF, PR = (load(x) for x in ("partitions", "partition_identities", "partition_joins", "prime_forms", "prime_races"))
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


roots = [l for l in LAT if l["kind"] == "root lattice"]
bad = [l["lattice"] for l in roots if (l["min_norm_num"], l["min_norm_den"]) != (2, 1)
       or l["kissing"] != (l["stop2_short_roots"] if l["stop2_short_roots"] is not None else l["stop2_roots"])]
judge("L1", not bad, f"shortest vectors of every root lattice = stop 2's (short) roots; mismatches {bad}", len(roots))
bad, rows = [], []
for d, (name, dens) in exp["densest_by_dimension"].items():
    cand = [l for l in LAT if l["dim"] == int(d)]
    top = max(l["density"] for l in cand)
    me = next(l for l in cand if l["lattice"] == name)
    rows.append(f"{d}: {name} {me['density']:.7f}")
    if abs(top - dens) > 5e-7 or abs(me["density"] - top) > 1e-9 or me["kissing"] != exp["kissing_of_densest"][d]:
        bad.append(d)
judge("L2", not bad, "densest root lattice or dual per dimension: " + "; ".join(rows) + f"; mismatches {bad}", len(LAT))
shell = {(s["lattice"], Fraction(s["norm_num"], s["norm_den"])): s["points"] for s in SH}
sigma = lambda m, k, cond=lambda d: True: sum(d ** k for d in range(1, m + 1) if m % d == 0 and cond(d))
chi4 = lambda d: {1: 1, 3: -1}.get(d % 4, 0)
chi3 = lambda d: {1: 1, 2: -1}.get(d % 3, 0)
formulas = {"E8": lambda m: 240 * sigma(m, 3), "D4": lambda m: 24 * sigma(m, 1, lambda d: d % 2 == 1),
            "A2": lambda m: 6 * sum(chi3(d) for d in range(1, m + 1) if m % d == 0),
            "B2": lambda m: 4 * sum(chi4(d) for d in range(1, m + 1) if m % d == 0),
            "B4": lambda m: 8 * sigma(m, 1, lambda d: d % 4 != 0),
            "B8": lambda m: 16 * sum((-1) ** (m + d) * d ** 3 for d in range(1, m + 1) if m % d == 0)}
bad = []
for name, want in exp["vectors_of_norm_2m"].items():
    got = [shell.get((name, Fraction(2 * m)), 0) for m in range(1, 7)]
    if got != want or got != [formulas[name](m) for m in range(1, 7)]:
        bad.append((name, got))
judge("L3", not bad, f"points by distance for E8, D4, A2 and the square, 4-cube, 8-cube grids = predicted = divisor-sum formulas; mismatches {bad}", 36)
by = {l["lattice"]: l for l in LAT}
mn = lambda l: (Fraction(l["min_norm_num"], l["min_norm_den"]), l["kissing"])
bad = []
for name, want in (("E6*", (Fraction(4, 3), 54)), ("E7*", (Fraction(3, 2), 56)), ("E8*", (Fraction(2), 240)), ("D4*", (Fraction(1), 24))):
    if mn(by[name]) != want:
        bad.append(name)
for n in range(1, 9):
    if mn(by[f"A{n}*"]) != (Fraction(n, n + 1), 2 * (n + 1)):
        bad.append(f"A{n}*")
for n in range(5, 9):
    if mn(by[f"D{n}*"]) != (Fraction(1), 2 * n):
        bad.append(f"D{n}*")
e8_same = all(shell.get(("E8*", Fraction(k)), 0) == shell.get(("E8", Fraction(k)), 0) for k in (2, 4)) and (by["E8"]["det_num"], by["E8"]["det_den"]) == (1, 1)
judge("L4", not bad and e8_same, f"shortest vectors of the dual lattices; E8 equal to its dual: {e8_same}; mismatches {bad}", 17)
h = {c["minus_discriminant"]: c["class_number"] for c in CN}
one = sorted(D for D, v in h.items() if v == 1)
bad = {D: h.get(int(D)) for D, v in exp["class_numbers"].items() if h.get(int(D)) != v}
judge("L5", one == exp["class_number_one"] and not bad, f"class number 1 for {one}; other mismatches {bad}", len(CN))

bad = [g["q"] for g in FG if g["generators"] != g["euler_phi_of_q_minus_1"]]
judge("F1", not bad, f"generators = phi(q - 1) in {len(FG)} fields; mismatches {bad}", len(FG))
bad = [(i["q"], i["degree"]) for i in IR if i["counted"] != i["necklace_formula"]]
judge("F2", not bad, f"irreducible polynomials counted = necklace formula; mismatches {bad}", len(IR))
bad = [(r["p"], r["q"]) for r in RC if not r["ok"]]
judge("F3", not bad, f"quadratic reciprocity ({sum(r['kind'] == 'reciprocity' for r in RC)} pairs) and supplements ({sum(r['kind'] == 'supplements' for r in RC)} primes); failures {bad[:5]}", len(RC))
bad = [p["p"] for p in PAL if not p["ok"]]
judge("F4", not bad, f"squares mod p form a difference set for {len(PAL)} primes p = 3 mod 4; failures {bad}", len(PAL))
bad = [s["q"] for s in SI if not (s["size"] == s["q"] + 1 and s["every_difference_once"] and s["shifts_form_projective_plane"] and s["symmetries"] == s["stop5_symmetries"])]
judge("F5", not bad and len(SI) == 7, f"Singer difference sets for q = {[s['q'] for s in SI]}: perfect, shifts form a plane with stop 5's symmetry count; failures {bad}", len(SI))

p = {r["n"]: int(r["partitions"]) for r in PT}
bad = [n for n, v in exp["partitions"].items() if p[int(n)] != int(v)]
badj = [j["n"] for j in PJ if (j["stop3_classes_of_symmetric_group"] is not None and j["stop3_classes_of_symmetric_group"] != j["partitions"])
        or (j["stop6_gaussian_coefficient"] is not None and j["stop6_gaussian_coefficient"] != j["partitions"])]
n3 = sum(1 for j in PJ if j["stop3_classes_of_symmetric_group"] is not None)
n6 = sum(1 for j in PJ if j["stop6_gaussian_coefficient"] is not None)
judge("P1", not bad and not badj and n3 >= 8 and n6 >= 6, f"p(100), p(200), p(1000); joined to stop 3 on {n3} values and stop 6 on {n6}; mismatches {bad} {badj}", 3 + len(PJ))
prog = [r for r in PT if r["ramanujan_progression"]]
bad = [r["n"] for r in prog if not r["divisible_as_ramanujan_says"]]
judge("P2", not bad, f"Ramanujan's congruences on {len(prog)} values of n; failures {bad[:5]}", len(prog))
bad = [r["n"] for r in PI if r["odd_parts"] != r["distinct_parts"] or r["gaps_of_2"] != r["parts_1_4_mod_5"] or r["gaps_of_2_no_ones"] != r["parts_2_3_mod_5"]]
judge("P3", not bad, f"Euler and both Rogers-Ramanujan identities, n up to {len(PI) - 1}; failures {bad[:5]}", len(PI))
hr = {r["n"]: r["hardy_ramanujan_ratio"] for r in PT}
ok = all(lo <= hr[int(n)] <= hi for n, (lo, hi) in exp["hardy_ramanujan_ratio"].items())
judge("P4", ok, f"p(n) over the Hardy-Ramanujan formula: {hr[100]:.4f} at 100, {hr[1000]:.4f} at 1000", 2)

bad = [f["form"] for f in PF if f["disagreements"] != 0 or f["primes_tested"] != 78498]
judge("N1", not bad and len(PF) == 6, f"six quadratic forms, each tested on all {PF[0]['primes_tested']:,} primes below one million; disagreements {[(f['form'], f['disagreements']) for f in PF if f['disagreements']]}", len(PF))
bad = [r["x"] for r in PR if not (r["class_3_mod_4"] > r["class_1_mod_4"] and r["class_2_mod_3"] > r["class_1_mod_3"])]
last = PR[-1]
bal4 = (last["class_3_mod_4"] - last["class_1_mod_4"]) / last["class_1_mod_4"]
bal3 = (last["class_2_mod_3"] - last["class_1_mod_3"]) / last["class_1_mod_3"]
judge("N2", not bad and last["x"] == 10 ** 10 and last["primes_below_x"] == 455052511 and max(bal4, bal3) < exp["prime_races"]["balance_at_1e10"],
      f"3 mod 4 and 2 mod 3 ahead at every power of ten to 10^10 (leads at 10^10: {last['class_3_mod_4'] - last['class_1_mod_4']:,} and "
      f"{last['class_2_mod_3'] - last['class_1_mod_3']:,}; relative {bal4:.2e}, {bal3:.2e}); behind at {bad}", len(PR))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
