"""Stop 57 judge: every prediction of docs/stop-57-predictions.md against data/order/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/order")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-57.json"))
    log = json.load(open(OUT / "build_log.json"))

    f = load("face_lattices")
    ok = len(f) == len(exp["O1"]["shapes"]) and all(json.loads(r["faces_by_rank"]) == exp["O1"]["f_vectors"][r["shape"]] and r["intervals_not_eulerian"] == 0 for r in f)
    judge("O1", ok, f"{len(f)} face lattices = stop 1's f-vectors; {sum(r['intervals_checked'] for r in f)} intervals, all with mu = (-1)^(rank difference)", len(f))

    w = {str(r["n"]): r for r in load("weak_order")}
    e = exp["O2"]["weak"]
    ok = all(w[n]["elements"] == v["elements"] and w[n]["covers"] == v["covers"] and w[n]["lattice"] and w[n]["mobius_is_parabolic_rule"]
             and w[n]["nonzero_mobius_from_identity"] == v["nonzero_mobius_from_identity"] for n, v in e.items())
    judge("O2", ok, f"covers {[w[n]['covers'] for n in ('3', '4', '5')]}; lattices; Moebius by the parabolic rule, nonzero {[w[n]['nonzero_mobius_from_identity'] for n in ('3', '4', '5')]}", 3)

    b = load("boolean_width")
    ok = len(b) == 7 and all(r["width"] == exp["O3"]["width"][str(r["n"])] for r in b)
    judge("O3", ok, f"widths {[r['width'] for r in b]}", len(b))

    y = load("young")
    ok = len(y) == 10 and all(r["partitions"] == exp["O4"]["young"][str(r["n"])]["rank_size_stop7"] and r["chains_equal_hooks"] and r["sum_of_squares"] == math.factorial(r["n"]) for r in y)
    judge("O4", ok, f"p(n) = stop 7's to 10; chain counts = hook lengths; squares sum to n! (largest count {y[-1]['largest_chain_count']} at n = 10)", len(y))

    t = load("tamari")
    ok = len(t) == 6 and all(r["elements"] == exp["O5"]["tamari"][str(r["n"])]["elements"] and r["intervals"] == exp["O5"]["tamari"][str(r["n"])]["intervals"] and r["lattice"] for r in t)
    judge("O5", ok, f"elements {[r['elements'] for r in t]}, intervals {[r['intervals'] for r in t]}, all lattices", len(t))

    ok = log["farey_10_length"] == exp["O6"]["farey"]["10"] and log["farey_1000_length"] == exp["O6"]["farey"]["1000_recalled"] == log["farey_1000_listed"] \
        and log["neighbour_pairs_failing"] == 0 and log["ford_pairs_tangent"] == log["ford_pairs_checked"]
    judge("O6", ok, f"|F_10| = {log['farey_10_length']}, |F_1000| = {log['farey_1000_length']}; {log['neighbour_pairs_checked']} neighbour pairs with bc - ad = 1; {log['ford_pairs_tangent']} Ford circle pairs tangent", 4)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
