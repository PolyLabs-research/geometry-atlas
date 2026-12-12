"""Stop 50 judge: every prediction of docs/stop-50-predictions.md against data/compsci/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/compsci")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-50.json"))
    log = json.load(open(OUT / "build_log.json"))

    h = {r["shape"]: r for r in load("hulls")}
    e = exp["C1"]
    okA = len(h) == 16 and all([h[s]["corners_on_faces"], h[s]["edges"], h[s]["faces"]] == e["f_vectors"][s] and json.loads(h[s]["face_sizes"]) == e["face_sizes"][s]
                               and h[s]["euler"] == 2 for s in e["f_vectors"])
    sq, tr, dk = log["square_slope_against_ln_n"], log["triangle_slope_against_ln_n"], log["disk_slope_log_log"]
    okB = abs(sq - e["square_slope"]) < 0.05 * e["square_slope"] and abs(tr - e["triangle_slope"]) < 0.05 * e["triangle_slope"] and abs(dk - e["disk_loglog_slope"]) < 0.02
    judge("C1", okA and okB, f"16 hulls = stop 1's f-vectors and face sizes; slopes: square {sq:.4f} (8/3 = 2.6667), triangle {tr:.4f} (2), disk log-log {dk:.4f} (1/3)", 16 + 12)

    L = {r["shape"]: r for r in load("permutohedron_layers")}
    s = load("sorting")
    e = exp["C2"]
    okA = len(L) == 4 and all(L[k]["layers"] == v for k, v in e["layers_from_stop6"].items()) \
        and all(abs(L[k]["mean_distance"] - n * (n - 1) / 4) < 1e-9 for k, n in e["permutohedra"].items())
    key = {"binary insertion": "binary_insertion", "merge sort": "merge_sort", "Ford-Johnson": "ford_johnson"}
    okB = len(s) == 27 and all(r["worst_case"] == e[key[r["method"]]][str(r["n"])] for r in s) and all(r["information_bound"] == e["information_bound"][str(r["n"])] for r in s)
    fj = [r["worst_case"] for r in s if r["method"] == "Ford-Johnson"]
    judge("C2", okA and okB, f"layers = stop 6's q-factorials on 4 permutohedra (mean distance n(n-1)/4); worst cases: Ford-Johnson {fj} = ceil(log2 n!), insertion and merge as predicted", len(L) + len(s))

    g = load("gray_codes")
    c = {r["name"]: r["hamiltonian_cycles"] for r in load("hamiltonian_counts")}
    ok = len(g) == 7 and all(r["coordinates_are_plus_minus_1"] and r["all_corners_once"] and r["every_step_one_edge"] for r in g) \
        and all(c[k] == v for k, v in exp["C3"]["hamiltonian_cycles_recalled"].items())
    judge("C3", ok, f"Gray codes walk stop 1's d-cubes, d = 2 to 8; Hamiltonian cycles {dict((k, c[k]) for k in exp['C3']['hamiltonian_cycles_recalled'])}", len(g) + 6)

    a = load("automorphisms")
    ok = len(a) == 22 and all(r["automorphisms"] == exp["C4"]["automorphisms"][r["shape"]] == r["stop1_group_order"] and r["colour_refinement_classes"] == 1 for r in a)
    judge("C4", ok, f"22 graphs: automorphism counts = stop 1's group orders (up to {max(r['automorphisms'] for r in a)}); colour refinement one class on all", len(a))

    nw = load("sorting_networks")
    e = exp["C5"]
    sel = lambda name: {r["n"]: r for r in nw if r["network"].startswith(name)}
    b, bt = sel("Batcher"), sel("bitonic")
    ok = len(nw) == 8 and all(b[n]["comparators"] == e["batcher"][str(n)]["size"] and b[n]["depth"] == e["batcher"][str(n)]["depth"]
                              and bt[n]["comparators"] == e["bitonic"][str(n)]["size"] and bt[n]["depth"] == e["bitonic"][str(n)]["depth"] for n in (2, 4, 8, 16)) \
        and all(r["sorts_all_01_inputs"] and (r["sorts_all_permutations"] is None or r["sorts_all_permutations"]) for r in nw) and all(r["sorts_all_permutations"] for r in nw if r["n"] <= 8)
    judge("C5", ok, f"Batcher {[b[n]['comparators'] for n in (2, 4, 8, 16)]}, bitonic {[bt[n]['comparators'] for n in (2, 4, 8, 16)]}, depths {[b[n]['depth'] for n in (2, 4, 8, 16)]}; all 0-1 inputs and permutations sorted", len(nw))

    dd = load("dedekind")
    se = load("sensitivity")
    ok = [r["monotone_functions"] for r in dd] == exp["C6"]["dedekind_recalled"] and all(r["by_brute_force"] in (None, r["monotone_functions"]) for r in dd) \
        and all(r["smallest_largest_degree"] == exp["C6"]["sensitivity_min_max_degree"][str(r["n"])] for r in se) and len(se) == 3
    judge("C6", ok, f"Dedekind {[r['monotone_functions'] for r in dd]} (brute force agrees to n = 4); smallest largest degree {[r['smallest_largest_degree'] for r in se]}", len(dd) + len(se))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
