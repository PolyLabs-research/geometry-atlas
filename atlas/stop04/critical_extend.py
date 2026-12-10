"""Amendment 1 to stop 4: kernel norms at the critical index for N = 1024 and 2048.

  uv run python -m atlas.stop04.critical_extend
"""
import json
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

from atlas.stop04.build import cesaro_weights, dims, gegenbauer, measure, write

OUT = Path("data/summability")
rows = []
for n in [1, 2, 3, 4, 5, 6]:
    crit = (n - 1) / 2
    d = dims(n, 2048)
    for N in (1024, 2048):
        M = 80 * N + 400
        theta = (np.arange(M) + 0.5) * np.pi / M
        w = cesaro_weights(N, crit)
        K = np.zeros(M)
        for k, g in enumerate(gegenbauer(n, N, np.cos(theta))):
            K += (w[k] * d[k]) * g
        l1 = float((np.abs(K) * measure(n, theta) * (np.pi / M)).sum())
        rows.append({"sphere_dim": n, "delta": crit, "N": N, "l1_norm": l1})
        print(n, N, round(l1, 4), flush=True)
write(rows, OUT / "kernels_critical_extended.parquet")
old = {(k["sphere_dim"], k["N"]): k["l1_norm"] for k in pq.read_table(OUT / "kernels.parquet").to_pylist()
       if k["delta"] == (k["sphere_dim"] - 1) / 2}
new = {(r["sphere_dim"], r["N"]): r["l1_norm"] for r in rows}
verdict, ok_all = [], True
for n in [1, 2, 3, 4, 5, 6]:
    L = [old[(n, N)] for N in (64, 128, 256, 512)] + [new[(n, 1024)], new[(n, 2048)]]
    inc = [L[i + 1] - L[i] for i in range(5)]
    ratio = inc[4] / inc[3]
    steps = [inc[i + 1] - inc[i] for i in range(4)]
    ok = abs(ratio - 1) <= 0.10 and all(x > 0 for x in steps[1:]) and steps[1] > steps[2] > steps[3]
    ok_all &= ok
    verdict.append({"sphere_dim": n, "increments": inc, "ratio_of_last_two": ratio, "rises": steps, "held": bool(ok)})
    print(f"sphere {n}: adds {[round(x, 4) for x in inc]}  last two ratio {ratio:.3f}  rises {[round(x, 4) for x in steps]}  {'ok' if ok else 'NOT ok'}")
(OUT / "judge_amendment1.json").write_text(json.dumps({"prediction": "S2b", "held": bool(ok_all), "rows": verdict}, indent=1))
print("S2b", "HELD" if ok_all else "FAILED")
