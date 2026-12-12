"""Stop 51 judge: every prediction of docs/stop-51-predictions.md against data/coding/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/coding")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-51.json"))
    log = json.load(open(OUT / "build_log.json"))

    h = {str(r["n"]): r for r in load("hamming")}
    e = exp["I1"]
    ok = len(h) == 3 and all(h[n]["words"] == 2 ** (int(n) - k) and h[n]["minimum_distance"] == 3 and h[n]["perfect"] and json.loads(h[n]["weights"]) == e["hamming_weights"][n]
                             for n, k in (("3", 2), ("7", 3), ("15", 4))) \
        and log["extended_hamming_weights"] == e["extended_8"] and log["hamming7_triple_system"] and log["hamming7_relabelling_to_stop5_pg22"] is not None \
        and log["hamming7_code_automorphisms"] == e["fano_symmetries_stop5"] and log["hamming15_weight3_words"] == e["pg32_lines_stop5"] and log["hamming15_pairs_once"]
    judge("I1", ok, f"Hamming n = 3, 7, 15 perfect with the MacWilliams weights; extended {log['extended_hamming_weights']}; Fano plane = stop 5's PG(2,2) "
                    f"(relabelling {log['hamming7_relabelling_to_stop5_pg22']}), {log['hamming7_code_automorphisms']} symmetries; 35 triples cover each pair once", len(h) + 5)

    g = {r["code"]: r for r in load("golay")}
    e = exp["I2"]
    ok = log["golay_g_divides_x23_minus_1"] and g["[23,12,7]"]["words"] == 4096 and json.loads(g["[23,12,7]"]["weights"]) == e["golay23"] \
        and json.loads(g["[24,12,8]"]["weights"]) == e["golay24"] and log["golay_error_patterns"] == 2048 and log["golay_distinct_syndromes"] == 2048 \
        and log["octads"] == e["octads"] and log["octads_S5_8_24"] and log["heptads"] == e["heptads"] and log["heptads_S4_7_23"]
    judge("I2", ok, f"g divides x^23 - 1; weights as predicted; 2048 patterns, 2048 syndromes; {log['octads']} octads = S(5,8,24); {log['heptads']} heptads = S(4,7,23)", len(g) + 4)

    e = exp["I3"]
    sh = log["construction_a_shells"]
    ok = all(sh[k] == v for k, v in e["stop7_shells"].items()) and sh.get("0") == 1 and min(int(k) for k in sh if k != "0") == 2 and abs(log["construction_a_covolume"] - 1) < 1e-12 \
        and log["construction_a_inner_products_per_vector"] == e["inner_products"] \
        and {str(int(float(k))): v for k, v in log["stop1_8d0011_inner_products_per_vector"].items()} == e["inner_products"]
    judge("I3", ok, f"shells {sh}, covolume {log['construction_a_covolume']}; inner products {log['construction_a_inner_products_per_vector']} = stop 1's 8d-0011", 4)

    pp = load("perfect_parameters")
    ok = sorted([r["n"], r["t"]] for r in pp) == sorted(exp["I4"]["perfect_parameters"]) and log["t1_lengths_to_1000"] == [2 ** r - 1 for r in range(2, 10)]
    judge("I4", ok, f"power-of-two balls only at {[(r['n'], r['t'], r['ball_volume']) for r in pp]}; t = 1 at n = {log['t1_lengths_to_1000']}", len(pp))

    c = load("channels")
    b = {str(r["p"]): r["block_error"] for r in load("hamming_block_error")}
    e = exp["I5"]
    pick = lambda ch, p: next(r for r in c if r["channel"] == ch and abs(r["parameter"] - float(p)) < 1e-12)
    ok = all(abs(pick("symmetric", p)["capacity"] - v) < 1e-9 for p, v in e["bsc"].items()) and all(abs(pick("erasure", p)["capacity"] - v) < 1e-9 for p, v in e["bec"].items()) \
        and all(abs(pick("Z", p)["capacity"] - v["capacity"]) < 1e-9 and abs(pick("Z", p)["p_input_1"] - v["p_input_1"]) < 1e-6 for p, v in e["z"].items()) \
        and all(abs(b[p] - v) < 1e-12 for p, v in e["hamming_block_error"].items())
    judge("I5", ok, f"largest capacity error {max(abs(pick('symmetric', p)['capacity'] - v) for p, v in e['bsc'].items()):.1e} (symmetric), Z inputs "
                    f"{[round(pick('Z', p)['p_input_1'], 6) for p in e['z']]}; block errors {b}", len(c) + len(b))

    t = {r["graph"]: r for r in load("lovasz_theta")}
    e = exp["I6"]
    ok = all(abs(t[f"cycle {n}"]["theta"] - v) < 1e-9 for n, v in e["odd_cycles"].items()) and log["pentagon_strong_square_independence"] == e["c5_square_independence"] \
        and all(abs(t[k]["theta"] - v) < 1e-9 and t[k]["independence"] == e["stop49_independence"][k] and t[k]["theta"] >= t[k]["independence"] - 1e-9 for k, v in e["platonic_theta"].items())
    judge("I6", ok, f"theta: " + ", ".join(f"{k} {r['theta']:.9f}" for k, r in t.items()) + f"; alpha(C5 x C5) = {log['pentagon_strong_square_independence']}", len(t) + 1)

    # amendment 1 (docs/stop-51-amendment-1.md): ternary search
    ok = all(abs(t[f"cycle {n}"]["theta_ternary"] - v) < 1e-9 for n, v in e["odd_cycles"].items()) \
        and all(abs(t[k]["theta_ternary"] - v) < 1e-9 and t[k]["theta_ternary"] >= t[k]["independence"] - 1e-9 for k, v in e["platonic_theta"].items())
    judge("I6b", ok, "theta by ternary search: " + ", ".join(f"{k} {r['theta_ternary']:.12f}" for k, r in t.items())
          + f"; largest error {max([abs(t[f'cycle {n}']['theta_ternary'] - v) for n, v in e['odd_cycles'].items()] + [abs(t[k]['theta_ternary'] - v) for k, v in e['platonic_theta'].items()]):.1e}", len(t))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
