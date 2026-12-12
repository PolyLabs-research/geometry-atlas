"""Stop 53 judge: every prediction of docs/stop-53-predictions.md against data/approx/."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/approx")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-53.json"))
    log = json.load(open(OUT / "build_log.json"))

    c = load("chebyshev_remez")
    ok = len(c) == 12 and all(abs(r["levelled_error"] - 2.0 ** (1 - r["n"])) < 1e-10 * 2.0 ** (1 - r["n"]) and r["largest_extreme_offset"] < 1e-6 for r in c)
    judge("A1", ok, f"errors 2^(1-n) for n = 1..12 (worst relative {max(abs(r['levelled_error'] / 2.0 ** (1 - r['n']) - 1) for r in c):.1e}); extremes at cos(k pi/n) to {max(r['largest_extreme_offset'] for r in c):.1e}", len(c))

    b = {r["n"]: r for r in load("bernstein")}
    beta = exp["A2"]["beta_recalled"]
    ok = abs(b[2]["n_E_n"] - 0.25) < 1e-10 and abs(b[64]["n_E_n"] - beta) < 0.005 * beta and all((r["largest_error"] - r["E_n"]) <= 1e-9 * r["E_n"] for r in b.values())
    judge("A2", ok, f"2 E_2 = {b[2]['n_E_n']:.12f}; 64 E_64 = {b[64]['n_E_n']:.8f} against {beta} ({(b[64]['n_E_n'] / beta - 1) * 100:+.3f}%)", len(b))

    ok = abs(log["gibbs_peak"] - exp["A3"]["limit"]) < 1e-4 and log["fejer_max"] <= 1
    judge("A3", ok, f"peak {log['gibbs_peak']:.9f} against (2/pi) Si(pi) = {exp['A3']['limit']:.9f}; Fejer mean max {log['fejer_max']:.6f}", 2)

    q = {r["lattice"]: r for r in load("quantizers")}
    G = exp["A4"]["G"]
    okA = all(abs(q[k]["G_exact_from_cell"] - G[k]) < (1e-6 if k.startswith("A3 ") else 1e-9) for k in exp["A4"]["exact_from"])
    okB = all(abs(q[k]["G_monte_carlo"] - G[k]) < 4 * q[k]["standard_error"] for k in G)
    okC = q["A3* (truncated octahedron)"]["G_exact_from_cell"] < q["A3 (rhombic dodecahedron)"]["G_exact_from_cell"]
    judge("A4", okA and okB and okC, "exact: " + ", ".join(f"{k.split()[0]} {q[k]['G_exact_from_cell']:.9f}" for k in exp["A4"]["exact_from"])
          + "; Monte Carlo within " + f"{max(abs(q[k]['G_monte_carlo'] - G[k]) / q[k]['standard_error'] for k in G):.2f} standard errors (E8 {q['E8']['G_monte_carlo']:.7f} +- {q['E8']['standard_error']:.1e})", len(q))

    p = load("pade")
    ok = len(p) == 49 and all(json.loads(r["numerator"]) == exp["A5"]["pade"][f"{r['m']},{r['n']}"][0] and json.loads(r["denominator"]) == exp["A5"]["pade"][f"{r['m']},{r['n']}"][1]
                              and r["leading_error"] == exp["A5"]["pade"][f"{r['m']},{r['n']}"][2] for r in p)
    judge("A5", ok, f"49 Pade approximants equal the closed forms exactly; [6/6] at x = 1 misses e by {next(r['error_at_1'] for r in p if r['m'] == 6 and r['n'] == 6):.1e}", len(p))

    a = load("polygons")
    ok = len(a) == 15 and all(r["p"] < math.pi < r["q"] and 1 <= r["ratio_to_leading"] <= 1 + 5 / r["n"] ** 2 for r in a)
    r96 = next(r for r in a if r["n"] == 96)
    ok = ok and 223 / 71 < r96["p"] and r96["q"] < 22 / 7 and abs(r96["p"] - exp["A6"]["p96"]) < 1e-12
    judge("A6", ok, f"15 polygons bracket pi; Huygens ratio to pi^5/(20 n^4) from {min(r['ratio_to_leading'] for r in a):.5f} to {max(r['ratio_to_leading'] for r in a):.5f} "
                    f"(n = 6: {a[0]['ratio_to_leading']:.5f}, bound {1 + 5 / 36:.5f}); 223/71 < {r96['p']:.8f} < pi < {r96['q']:.8f} < 22/7", len(a))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
