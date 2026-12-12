"""Stop 43 judge: every prediction of docs/stop-43-predictions.md against data/statistics/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/statistics")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-43.json"))
    log = json.load(open(OUT / "build_log.json"))

    d = {r["polytope"]: r for r in load("designs")}
    ok = len(d) == 23 and all(d[k]["strength"] == v for k, v in exp["T1"]["strength"].items()) \
        and all(d[k]["strength_by_monomials"] == d[k]["strength"] == v for k, v in exp["T1"]["stop35_exponent_less_one"].items())
    judge("T1", ok, f"strengths {[(k, d[k]['strength']) for k in d]}; the five solids by monomials too, and equal to stop 35's exponents less one", len(d))

    c = {r["quantity"]: r for r in load("cramer_rao")}
    ok = all(abs(r["value"] / r["expected"] - 1) < (0.05 if "Cauchy" in q else 0.02) for q, r in c.items())
    judge("T2", ok, f"{[(q[:34], round(r['value'], 5), round(r['expected'], 5)) for q, r in c.items()]}", len(c))

    b = log["bootstrap"]
    ok = abs(b["ratio"] - 1) < 0.01 and b["coverage"] < exp["T3"]["coverage_below"]
    judge("T3", ok, f"(a) resampled over ideal standard deviation {b['ratio']:.4f}; (b) coverage of the 95% percentile interval {b['coverage']:.3f}", 2)

    q = load("dice")
    ok = len(q) == 5 and all(abs(r["mean"] - r["expected_mean"]) < 4 * r["standard_error_of_the_mean"] and abs(r["variance"] / r["expected_variance"] - 1) < 0.03 for r in q)
    judge("T4", ok, f"means {[round(r['mean'], 4) for r in q]}, variances {[round(r['variance'], 3) for r in q]} against {[round(r['expected_variance'], 3) for r in q]}", len(q))

    t = log["tank"]
    ok = abs(t["mean"] - 1000) < 4 * t["standard_error"] and abs(t["variance"] / t["expected_variance"] - 1) < 0.02
    judge("T5", ok, f"mean {t['mean']:.3f} (standard error {t['standard_error']:.3f}), variance {t['variance']:.1f} against {t['expected_variance']:.1f}", 1)

    m = log["marchenko_pastur"]
    lo, hi = exp["T6"]["allowed"]
    ok = lo <= m["smallest"] and m["largest"] <= hi and abs(m["mean"] - 1) < 0.01 and abs(m["mean_square"] - exp["T6"]["second_moment"]) < 0.01 and m["largest_cdf_difference"] < 0.02
    judge("T6", ok, f"eigenvalues from {m['smallest']:.4f} to {m['largest']:.4f}; mean {m['mean']:.5f}, mean square {m['mean_square']:.5f}; distance {m['largest_cdf_difference']:.4f}", 1)

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
