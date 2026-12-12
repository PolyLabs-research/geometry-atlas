"""Stop 46 judge: every prediction of docs/stop-46-predictions.md against data/biology/."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/biology")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-46.json"))
    log = json.load(open(OUT / "build_log.json"))

    c = load("capsids")
    lo = exp["B1"]["loeschian_up_to_100"]
    loesch = sorted({h * h + h * k + k * k for h in range(0, 11) for k in range(0, 11) if 0 < h * h + h * k + k * k <= 100})
    ok = len(c) == 14 and all(r["corners"] == 10 * r["T"] + 2 and r["edges"] == 30 * r["T"] and r["triangles"] == 20 * r["T"] and r["corners_with_five"] == 12
                              and r["other_degrees"] == 0 and (r["stop38_corners"] is None or r["stop38_corners"] == r["corners"]) for r in c) and loesch == lo and len(lo) == 36
    judge("B1", ok, f"T = {[r['T'] for r in c]}: corners, edges, triangles and degrees as predicted; k = 0 equal to stop 38; 36 Loeschian numbers to 100", len(c))

    s = {r["angle"]: r for r in load("sunflower")}
    g = s["golden angle"]
    fib = [1, 2]
    while fib[-1] < 10000:
        fib.append(fib[-1] + fib[-2])
    seen = json.loads(g["differences_seen"])
    start = fib.index(seen[0])
    ok = g["share_fibonacci"] == 1.0 and seen == fib[start:start + len(seen)]
    judge("B2", ok, f"all {g['seeds_checked']} nearest-neighbour differences Fibonacci: {seen}", g["seeds_checked"])

    lv = {r["start_x"]: r for r in load("lotka_volterra")}
    sir = log["sir"]
    e = exp["B3"]["sir"]
    periods = [lv[x]["period"] for x in sorted(lv)]
    ok = all(r["largest_relative_change_of_the_invariant"] < 1e-10 for r in lv.values()) and abs(lv[1.01]["period"] - 2 * math.pi) < 1e-3 \
        and all(a < b for a, b in zip(periods, periods[1:])) and abs(sir["S_at_peak"] - 0.5) < 1e-5 and abs(sir["I_at_peak"] - e["peak_I"]) < 1e-5 and abs(sir["final_size"] - e["final_size"]) < 1e-5
    judge("B3", ok, f"(a) periods {[round(p, 6) for p in periods]}, invariant within {max(r['largest_relative_change_of_the_invariant'] for r in lv.values()):.0e}; (b) S at peak {sir['S_at_peak']:.6f}, "
          f"I at peak {sir['I_at_peak']:.6f}, final size {sir['final_size']:.6f}", len(lv) + 1)

    f = log["fixation"]
    ok = f["moran_exact"] == f["moran_formula"] == exp["B4"]["moran"] and abs(f["wright_fisher_neutral"] - 0.01) < 1e-12 and abs(f["ratio"] - 1) < 0.03
    judge("B4", ok, f"(a) Moran {f['moran_exact']}; (b) neutral {f['wright_fisher_neutral']:.12f}, with selection {f['wright_fisher_s_0_01']:.6f} against Kimura's {f['kimura']:.6f}", 3)

    m = log["murray"]
    e = exp["B5"]
    ok = abs(m["daughter_over_parent"] - e["radius_ratio"]) < 1e-6 and abs(m["half_angle_degrees"] - e["half_angle_degrees"]) < 1e-4 and abs(m["angle_between_daughters"] - e["angle_between_daughters"]) < 1e-4 \
        and abs(m["junction"][1] - e["junction_height"]) < 1e-6
    judge("B5", ok, f"daughter over parent {m['daughter_over_parent']:.9f}, half angle {m['half_angle_degrees']:.6f}, between {m['angle_between_daughters']:.6f}, junction at {m['junction'][1]:.7f}", 1)

    t = load("trees")
    ok = len(t) == 6 and all(r["trees_built"] == r["distinct_by_splits"] == r["stop40_topologies"] == r["double_factorial"] for r in t)
    judge("B6", ok, f"{[(r['leaves'], r['distinct_by_splits']) for r in t]} equal to stop 40's topologies", len(t))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
