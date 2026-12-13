"""Which shapes make three fields agree? Checks D1-D3 of docs/symmetry/spectral-predictions.md.

For every shape of dimension 3 to 8 in stop 1's catalogue with stored coordinates: lambda_2 of the corner graph's Laplace matrix
(control, stop 41), the breathing quotient of unit springs on the edges (elasticity, stop 48), and, where small enough, the
smallest nonzero eigenvalue of the spring stiffness matrix (mechanics, stop 28). Writes data/symmetry/spectral_*. Single process.
Run: uv run python scripts/spectral_data.py
"""

from __future__ import annotations

import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
MECH_MAX = 3000          # dense stiffness matrices up to this size (dimension x corners)
DENSE_CHECK = 400        # dense cross-check of lambda_2 up to this many corners


def main() -> None:
    t0 = time.time()
    OUT.mkdir(parents=True, exist_ok=True)
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    cols = ["shape", "i"] + [f"x{k}" for k in range(1, 9)]
    table = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for idx in range(len(table["shape"])):
        coords[table["shape"][idx]].append([table[f"x{k}"][idx] for k in range(1, 9)])
    rows = []
    dense_gap = 0.0
    for sid in sorted(coords, key=lambda s: (shapes[s]["dim"], shapes[s]["vertices"], s)):
        s = shapes[sid]
        d = s["dim"]
        if not 3 <= d <= 8:
            continue
        X = np.array(coords[sid], dtype=float)[:, :d]
        X -= X.mean(axis=0)
        V = len(X)
        tree = cKDTree(X)
        dist, _ = tree.query(X, k=2)
        a = float(dist[:, 1].min())
        pairs = tree.query_pairs(a * (1 + 1e-6), output_type="ndarray")
        deg = np.bincount(pairs.ravel(), minlength=V)
        Rn = np.linalg.norm(X, axis=1)
        uniform = bool(deg.min() == deg.max() and np.ptp(Rn) < 1e-9 * Rn.mean())
        dd, Rm = int(deg[0]), float(Rn.mean())
        A = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(V, V))
        A = (A + A.T).tocsr()
        L = (sp.diags(np.asarray(A.sum(axis=1)).ravel()) - A).tocsc()
        mu = dd * a * a / (2 * Rm * Rm)
        resid = float(np.linalg.norm(L @ X - mu * X) / (mu * np.linalg.norm(X)))
        if V <= 60:
            ev = np.linalg.eigvalsh(L.toarray())
        else:
            ev = sla.eigsh(L, k=4, sigma=-1e-3, which="LM", tol=1e-13, return_eigenvectors=False)
        ev = np.sort(ev)
        lam2 = float(ev[ev > 1e-8 * max(1.0, float(ev.max()))].min())
        if V <= DENSE_CHECK:
            evd = np.linalg.eigvalsh(L.toarray())
            dense_gap = max(dense_gap, abs(float(evd[evd > 1e-8].min()) - lam2) / lam2)
        # breathing: every corner outward by the same amount
        b = X / Rn[:, None]
        U = (X[pairs[:, 1]] - X[pairs[:, 0]]) / a
        w = np.einsum("ij,ij->i", U, b[pairs[:, 0]] - b[pairs[:, 1]])
        breath = float((w ** 2).sum() / V)
        Kb = np.zeros_like(X)
        np.add.at(Kb, pairs[:, 0], U * w[:, None])
        np.add.at(Kb, pairs[:, 1], -U * w[:, None])
        breath_resid = float(np.linalg.norm(Kb - breath * b) / np.sqrt(V))
        # mechanics where the stiffness matrix is small enough to diagonalise densely
        mech = None
        if d * V <= MECH_MAX:
            K = np.zeros((V * d, V * d))
            for (i, j), u in zip(pairs, U):
                B = np.outer(u, u)
                si, sj = slice(i * d, i * d + d), slice(j * d, j * d + d)
                K[si, si] += B
                K[sj, sj] += B
                K[si, sj] -= B
                K[sj, si] -= B
            lam = np.linalg.eigvalsh(K)
            mech = float(lam[np.abs(lam) >= 1e-8].min())
        single = any(c.split(":")[1].count("1") == 1 for c in s["constructions"])
        rows.append({"shape": sid, "name": s["name"], "dim": d, "corners": V, "edges": int(len(pairs)), "degree": dd, "regular": bool(s["regular"]),
                     "single_ring": single, "uniform": uniform, "lambda_2": lam2, "coordinate_eigenvalue": mu, "coordinate_residual": resid,
                     "breathing": breath, "breathing_residual": breath_resid, "mechanics": mech,
                     "control_elasticity_agree": abs(breath - lam2) <= 1e-6 * lam2,
                     "mechanics_agrees": None if mech is None else abs(mech - lam2) <= 1e-6 * lam2})
        if len(rows) % 50 == 0:
            print(f"  {len(rows)} shapes [{time.time() - t0:.0f}s]", flush=True)

    single = [r for r in rows if r["single_ring"]]
    multi = [r for r in rows if not r["single_ring"]]
    f1 = [r["shape"] for r in single if r["coordinate_residual"] >= 1e-9] + [r["shape"] for r in multi if r["coordinate_residual"] < 1e-9]
    f2 = [r["shape"] for r in single if abs(r["coordinate_eigenvalue"] - r["lambda_2"]) > 1e-6 * r["lambda_2"]]
    f3 = [r["shape"] for r in single if not r["control_elasticity_agree"]] + [r["shape"] for r in multi if r["control_elasticity_agree"]]
    nonuni = [r["shape"] for r in rows if not r["uniform"]]
    checks = [
        {"check": "D1", "statement": "coordinates are Laplace eigenvectors for every single-ring shape and for no multi-ring shape",
         "cases_checked": len(rows), "held": bool(rows) and not f1, "failures": f1[:20], "failure_count": len(f1)},
        {"check": "D2", "statement": "for single-ring shapes the coordinates' eigenvalue d a^2/(2R^2) is lambda_2",
         "cases_checked": len(single), "held": bool(single) and not f2, "failures": f2[:20], "failure_count": len(f2)},
        {"check": "D3", "statement": "control and elasticity agree (breathing = lambda_2) for every single-ring shape and no multi-ring shape",
         "cases_checked": len(rows), "held": bool(rows) and not f3, "failures": f3[:20], "failure_count": len(f3)},
    ]
    ratios = sorted(r["breathing"] / r["lambda_2"] for r in multi)
    mech_rows = [r for r in rows if r["mechanics"] is not None]
    read = {"shapes": len(rows), "single_ring": len(single), "single_ring_regular": sum(r["regular"] for r in single),
            "multi_ring": len(multi), "not_uniform": nonuni, "dense_check_max_relative_gap": dense_gap,
            "multi_ring_breathing_over_lambda2": {"min": ratios[0] if ratios else None, "median": ratios[len(ratios) // 2] if ratios else None,
                                                  "max": ratios[-1] if ratios else None},
            "mechanics": {kind: {"computed": sum(1 for r in mech_rows if key(r)), "agrees_with_lambda2": sum(1 for r in mech_rows if key(r) and r["mechanics_agrees"])}
                          for kind, key in (("single-ring regular", lambda r: r["single_ring"] and r["regular"]),
                                            ("single-ring not regular", lambda r: r["single_ring"] and not r["regular"]),
                                            ("multi-ring", lambda r: not r["single_ring"]))},
            "agree_counts": {"single-ring regular": sum(r["control_elasticity_agree"] for r in single if r["regular"]),
                             "single-ring not regular": sum(r["control_elasticity_agree"] for r in single if not r["regular"]),
                             "multi-ring": sum(r["control_elasticity_agree"] for r in multi)}}
    pq.write_table(pa.Table.from_pylist(rows), OUT / "spectral_shapes.parquet")
    (OUT / "spectral_checks.json").write_text(json.dumps({"checks": checks, "read_not_predicted": read}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failure_count"], c["failures"][:8])
    print(json.dumps(read, indent=1))
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
