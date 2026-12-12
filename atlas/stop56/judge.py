"""Stop 56 judge: every prediction of docs/stop-56-predictions.md against data/logic/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/logic")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-56.json"))
    log = json.load(open(OUT / "build_log.json"))

    s = load("sturm")
    ok = len(s) == len(exp["L1"]["graphs_stop41"]) and all(r["distinct_real_roots"] == r["stop41_distinct"] == r["squarefree_degree"] for r in s)
    judge("L1", ok, f"{len(s)} graphs: Sturm counts {[r['distinct_real_roots'] for r in s]} = stop 41's", len(s))

    c = {r["graph"]: r for r in load("colourings")}
    e = exp["L2"]
    ok = all(c[k]["chromatic"] == v for k, v in e["chromatic"].items()) and all(c[k]["colourings_at_chi"] == v for k, v in e["colourings_at_chi"].items())
    judge("L2", ok, f"{len(e['chromatic'])} chromatic numbers as predicted; {len(e['colourings_at_chi'])} model counts (up to {max(e['colourings_at_chi'].values())})", len(e["chromatic"]) + len(e["colourings_at_chi"]))

    b = {str(r["states"]): r for r in load("busy_beavers")}
    ok = all(b[k]["longest_run"] == v for k, v in exp["L3"]["S"].items()) and all(b[k]["most_ones"] == v for k, v in exp["L3"]["Sigma"].items())
    judge("L3", ok, f"S = {[b[k]['longest_run'] for k in ('2', '3')]}, Sigma = {[b[k]['most_ones'] for k in ('2', '3')]} (capped runs {[b[k]['capped_runs'] for k in ('2', '3')]})", 2)

    g = load("ef_games")
    th = exp["L4"]["threshold_size"]
    ok = len(g) == 108 and all(r["duplicator_wins"] == (r["m"] == r["n"] or min(r["m"], r["n"]) >= th[str(r["rounds"])]) for r in g)
    judge("L4", ok, f"108 games: Duplicator wins exactly when m = n or both >= 2^k - 1", len(g))

    r = load("random_3sat")
    lo, hi = exp["L5"]["half_point_range"]
    ok = log["sat_half_point"] is not None and lo <= log["sat_half_point"] <= hi
    judge("L5", ok, f"half point {log['sat_half_point']:.3f}; shares {[x['share_satisfiable'] for x in r]}", len(r))

    x = {str(v["n"]): v for v in load("extension_axiom")}
    ok = all(x[n]["share"] <= v + 4 * x[n]["standard_error"] for n, v in exp["L6"]["union_bound"].items()) and x["60"]["failures"] <= 2
    judge("L6", ok, f"failures {[(n, x[n]['failures']) for n in ('30', '40', '60')]} of {exp['L6']['samples']}; bounds {[round(v, 4) for v in exp['L6']['union_bound'].values()]}", len(x))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
