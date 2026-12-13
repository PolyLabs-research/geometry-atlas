"""Amendment 2 of docs/symmetry/convexity-predictions.md: KB1 (the grand antiprism's convex range is the arc between its two
directional kinds), KB2 (exact hulls on amendment 1's log-scale weight map), KB3 (the single-kind drawings, read).
Writes data/symmetry/convexity_amendment2.json and adds exact-hull results to convexity_logmap.parquet. Single process.
Run: OMP_NUM_THREADS=1 uv run python scripts/convexity_amendment2.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
import beyond_data as b  # noqa: E402
import open_data as o  # noqa: E402

OUT = ROOT / "data/symmetry"
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.0f}s]", *a, flush=True)


def main() -> None:
    ga = o.Shape("grand antiprism", b.grand_antiprism()[0])
    F1 = ga.Qo[:, 0].reshape(ga.V, ga.d)
    F2 = ga.Qo[:, 1].reshape(ga.V, ga.d)

    def drawing(deg):
        t = math.radians(deg)
        D = math.cos(t) * F1 + math.sin(t) * F2
        return D / np.linalg.norm(D, axis=1).max()

    # directional kinds and their single-kind drawings
    ends, kb3 = [], []
    for k, Qk in enumerate(ga.Qk):
        a_, b_ = (Qk[0, 0] - Qk[1, 1]) / 2, Qk[0, 1]
        if math.hypot(a_, b_) < 1e-9 * max(abs(Qk).max(), 1):
            kb3.append({"kind": k, "isotropic": True, "block": Qk.tolist()})
            continue
        mu, Z = np.linalg.eigh(Qk)
        ang = math.degrees(math.atan2(Z[1, 0], Z[0, 0])) % 180.0
        ends.append(ang)
        D = drawing(ang)
        distinct = len(np.unique(np.round(D, 7), axis=0))
        syms = len(b.find_symmetries(D)[0]) if np.linalg.matrix_rank(D, tol=1e-8) == ga.d and distinct == ga.V else None
        lens = np.linalg.norm(D[ga.E[:, 0]] - D[ga.E[:, 1]], axis=1)
        kb3.append({"kind": k, "isotropic": False, "angle_deg": ang, "distinct_points": int(distinct), "symmetries": syms,
                    "shortest_edge_by_kind": [float(lens[ga.ek == kk].min()) for kk in range(ga.kinds)],
                    "convex_copy": ga.convex_copy(D)})
    ends.sort()
    log(f"directional kinds' drawing angles: {ends}; single-kind drawings: {kb3}")

    # KB1: exact hulls every 0.02 degrees within 0.5 degrees of each end
    f_kb1, scan = [], []
    for e, inward in ((ends[0], +1), (ends[1], -1)):
        for step in range(-25, 26):
            deg = e + 0.02 * step
            inside = (deg - e) * inward > 0          # strictly inside the arc
            cv = ga.convex_copy(drawing(deg))
            scan.append({"end": e, "deg": deg, "inside_arc": inside, "convex_copy": cv})
            if cv != inside and abs(deg - e) > 0.02 + 1e-9:
                f_kb1.append([round(e, 4), round(deg, 4), inside, cv])
    log(f"KB1: {len(scan)} directions near the ends, disagreements beyond one step: {len(f_kb1)}")

    # KB2: exact hulls on the log map
    lm = pq.read_table(OUT / "convexity_logmap.parquet").to_pylist()
    keys = [k for k in lm[0] if k.startswith("log_w_")]
    end_kind = json.loads((OUT / "convexity_amendment.json").read_text())["end_kind"]
    nonconv, P_nonconv = 0, 0
    for i, row in enumerate(lm):
        w = np.ones(ga.kinds)
        for k in keys:
            w[int(k.split("_")[-1])] = 10 ** row[k]
        r = ga.evaluate(w)
        cv = ga.convex_copy(r["R"])
        row["convex_exact"] = cv
        nonconv += int(not cv)
        P_nonconv += int(r["P"] and not cv)
        if i % 400 == 0:
            log(f"KB2 {i}/{len(lm)}")
    log(f"KB2: non-convex drawings {nonconv}/{len(lm)}; P with a non-convex drawing {P_nonconv}")
    pq.write_table(pa.Table.from_pylist(lm), OUT / "convexity_logmap.parquet")
    checks = [{"check": "KB1", "statement": "grand antiprism: convex range = arc between the two directional kinds' drawings",
               "cases_checked": len(scan), "held": not f_kb1, "failures": f_kb1[:12]},
              {"check": "KB2", "statement": "log-scale weight map: every drawing a convex copy (exact hulls)", "cases_checked": len(lm),
               "held": nonconv == 0, "failures": [nonconv, P_nonconv] if nonconv else []}]
    (OUT / "convexity_amendment2.json").write_text(json.dumps({"checks": checks, "arc_ends_deg": ends, "single_kind": kb3, "scan": scan},
                                                              indent=1, default=float))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:4])
    log("done")


if __name__ == "__main__":
    main()
