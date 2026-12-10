"""Stop 4 judge: compare data/summability with data/expected/stop-04.json. Tolerances were fixed in the predictions.

  uv run python -m atlas.stop04.judge
"""
import json
from math import log, pi
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/summability")
exp = json.loads(Path("data/expected/stop-04.json").read_text())
load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
K, F, S, H, U = load("kernels"), load("fits"), load("cap_summary"), load("heat"), load("harmonic_dimensions_used")
S3 = pq.read_table("data/harmonic/sphere_harmonics.parquet").to_pylist()
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


used = {(u["sphere_dim"], u["degree"]): u["harmonics"] for u in U}
pairs = [(s["sphere_dim"], s["degree"], s["harmonic_by_rank"]) for s in S3 if (s["sphere_dim"], s["degree"]) in used]
bad = [(n, k) for n, k, v in pairs if used[(n, k)] != v]
judge("S0", not bad, f"harmonic dimensions equal stop 3's on spheres {sorted({n for n, _, _ in pairs})}; mismatches {bad}", len(pairs))

fit = {(f["sphere_dim"], f["delta"]): f for f in F}
rows, bad = [], []
for n in exp["scope"]["spheres"]:
    f = fit[(n, 0.0)]
    if n == 1:
        inc = f["doubling_increments"]
        ok = all(abs(x - exp["circle_partial_sums"]["L_2N_minus_L_N"]) <= exp["circle_partial_sums"]["tolerance"] for x in inc)
        rows.append(f"circle: doubling adds {[round(x, 4) for x in inc]}")
    else:
        ok = abs(f["fitted_exponent"] - (n - 1) / 2) <= 0.07
        rows.append(f"{n}: {f['fitted_exponent']:.3f} vs {(n - 1) / 2}")
    if not ok:
        bad.append(n)
judge("S1", not bad, "partial sums, fitted exponent vs (n-1)/2: " + "; ".join(rows) + f"; outside tolerance {bad}", len(rows))

bad, n_rows, worst = [], 0, 0.0
for f in F:
    n, dv = f["sphere_dim"], f["delta"]
    if dv == 0.0 and n == 1:
        continue                                   # the circle's partial sums are S1
    n_rows += 1
    if f["side"] == "at":
        inc = f["doubling_increments"]
        ok = min(inc) > 0 and max(inc) / min(inc) < 1.25
    else:
        err = abs(f["fitted_exponent"] - f["predicted_exponent"])
        worst = max(worst, err)
        ok = err <= 0.07
    if not ok:
        bad.append((n, dv, round(f["fitted_exponent"], 3), f["predicted_exponent"]))
judge("S2", not bad, f"Cesaro norms: exponent max((n-1)/2 - delta, 0) (largest miss {worst:.3f}); logarithmic at the critical index; "
      f"outside tolerance (sphere, delta, fitted, predicted) {bad}", n_rows)

neg_tol = -1e-11
bad_pos = [(k["sphere_dim"], k["N"]) for k in K if k["delta"] == float(k["sphere_dim"]) and k["min_over_max"] < neg_tol]
has_neg = {n: any(k["min_over_max"] < neg_tol for k in K if k["sphere_dim"] == n and k["delta"] == float(n - 1)) for n in exp["scope"]["spheres"]}
judge("S3", not bad_pos and all(has_neg.values()),
      f"order n: non-negative for every N (violations {bad_pos}); order n-1 takes negative values: {has_neg}", len(K))

summ = {s["sphere_dim"]: s for s in S}
rows, bad = [], []
for n in exp["gibbs"]["spheres"]:
    v = summ[n]["gibbs_max"][-1]
    rows.append(f"{n}: {v:.5f}")
    if abs(v - exp["gibbs"]["limit_of_maximum"]) > exp["gibbs"]["tolerance_at_N_512"][str(n)]:
        bad.append(n)
judge("S4", not bad, f"largest partial-sum value near the jump at N = 512 (limit 1.08949): {'; '.join(rows)}; outside tolerance {bad}", len(rows))

rows, bad = [], []
for n in exp["scope"]["spheres"]:
    e = summ[n]["centre_exponent"]
    rows.append(f"{n}: {e:+.3f} vs {(n - 3) / 2:+.1f}")
    if abs(e - (n - 3) / 2) > exp["centre_exponent"]["tolerance"]:
        bad.append(n)
judge("S5", not bad, f"error at the centre of the cap, fitted exponent vs (n-3)/2: {'; '.join(rows)}; outside tolerance {bad}", len(rows))

bad = [(h["sphere_dim"], h["t"]) for h in H if h["min_over_max"] < neg_tol or abs(h["mass"] - 1) > 1e-6]
judge("S6", not bad, f"heat kernel non-negative with mass 1; violations {bad}", len(H))
(OUT / "judge.json").write_text(json.dumps(verdicts, indent=1))
print(f"\n{sum(v['held'] for v in verdicts)} of {len(verdicts)} held")
