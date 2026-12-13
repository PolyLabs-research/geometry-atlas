"""Amendment 1 of docs/symmetry/spectral-predictions.md: checks A1 (diagram-orbit rule) and A2 (mechanics on simple shapes).

Reads data/symmetry/spectral_shapes.parquet (scripts/spectral_data.py) and stop 1's tables. Writes data/symmetry/spectral_amendment.json
and adds the rule's verdict per shape to data/symmetry/spectral_rule.parquet. Single process.
Run: uv run python scripts/spectral_amendment.py
"""

from __future__ import annotations

import itertools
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


def diagram_symmetries(M: np.ndarray) -> list[tuple[int, ...]]:
    n = len(M)
    out = []

    def extend(perm: list[int]):
        k = len(perm)
        if k == n:
            out.append(tuple(perm))
            return
        for c in range(n):
            if c in perm:
                continue
            if M[c, c] != M[k, k]:
                continue
            if all(M[perm[j], c] == M[j, k] for j in range(k)):
                extend(perm + [c])

    extend([])
    return out


def ring_orbits(perms: list[tuple[int, ...]], rings: set[int]) -> int:
    keep = [p for p in perms if {p[i] for i in rings} == rings]
    parent = {r: r for r in rings}

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for p in keep:
        for r in rings:
            a, b = find(r), find(p[r])
            if a != b:
                parent[a] = b
    return len({find(r) for r in rings})


def main() -> None:
    t0 = time.time()
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    rows = pq.read_table(OUT / "spectral_shapes.parquet").to_pylist()
    sym_cache = {}
    rule = {}
    for r in rows:
        best = 99
        for c in shapes[r["shape"]]["constructions"]:
            g, ring = c.split(":")
            if g not in sym_cache:
                M = groups[g]["matrix"]
                M = np.array(json.loads(M) if isinstance(M, str) else M)
                sym_cache[g] = diagram_symmetries(M)
            best = min(best, ring_orbits(sym_cache[g], {i for i, ch in enumerate(ring) if ch == "1"}))
        rule[r["shape"]] = best == 1
    print(f"rule for {len(rows)} shapes; diagram symmetries per group: "
          f"{ {g: len(v) for g, v in sorted(sym_cache.items()) if len(v) > 1} } [{time.time() - t0:.0f}s]")
    a1_fail = [r["shape"] for r in rows if not (rule[r["shape"]] == r["control_elasticity_agree"] == (r["coordinate_residual"] < 1e-9))]

    # A2: mechanics on the simple shapes too large for the dense computation
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    a2_rows, a2_fail = [], []
    for r in rows:
        simple = r["degree"] == r["dim"] and r["corners"] != r["dim"] + 1
        if not simple or r["mechanics"] is not None:
            continue
        d = r["dim"]
        X = np.array([row[:d] for row in coords[r["shape"]]], dtype=float)
        X -= X.mean(axis=0)
        tree = cKDTree(X)
        dist, _ = tree.query(X, k=2)
        a = float(dist[:, 1].min())
        pairs = tree.query_pairs(a * (1 + 1e-6), output_type="ndarray")
        U = (X[pairs[:, 1]] - X[pairs[:, 0]]) / a
        E, V = len(pairs), len(X)
        ri = np.repeat(np.arange(E), 2 * d)
        ci = np.concatenate([np.stack([pairs[:, 0] * d + k for k in range(d)] + [pairs[:, 1] * d + k for k in range(d)], axis=1)]).ravel()
        vals = np.concatenate([U, -U], axis=1).ravel()
        Rm = sp.csr_matrix((vals, (ri, ci)), shape=(E, V * d))
        G = (Rm @ Rm.T).tocsc()
        ev = np.sort(sla.eigsh(G, k=3, sigma=-1e-3, which="LM", tol=1e-12, return_eigenvectors=False))
        smallest = float(ev[0])
        ok = abs(smallest - r["lambda_2"]) <= 1e-6 * r["lambda_2"]
        a2_rows.append({"shape": r["shape"], "dim": d, "corners": V, "edges": E, "smallest_of_RRt": smallest, "lambda_2": r["lambda_2"], "agrees": ok})
        if not ok:
            a2_fail.append([r["shape"], smallest, r["lambda_2"]])
    print(f"A2: {len(a2_rows)} large simple shapes [{time.time() - t0:.0f}s]")

    checks = [{"check": "A1", "statement": "control = elasticity and eigen-coordinates exactly when the ringed nodes form one orbit under the ring-preserving diagram symmetries",
               "cases_checked": len(rows), "held": bool(rows) and not a1_fail, "failures": a1_fail[:20], "failure_count": len(a1_fail)},
              {"check": "A2", "statement": "large simple non-simplex shapes: smallest eigenvalue of R R^T = lambda_2 (less sure)",
               "cases_checked": len(a2_rows), "held": bool(a2_rows) and not a2_fail, "failures": a2_fail[:20], "failure_count": len(a2_fail)}]
    counts = defaultdict(int)
    for r in rows:
        counts[("one orbit" if rule[r["shape"]] else "several orbits", "regular" if r["regular"] else "not regular",
                "single ring" if r["single_ring"] else "several rings")] += 1
    (OUT / "spectral_amendment.json").write_text(json.dumps({"checks": checks, "read_not_predicted": {
        "rule_counts": {" | ".join(k): v for k, v in sorted(counts.items())}, "a2_shapes": a2_rows}}, indent=1))
    pq.write_table(pa.Table.from_pylist([{"shape": k, "one_orbit_rule": v} for k, v in sorted(rule.items())]), OUT / "spectral_rule.parquet")
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failures"][:6])
    print({" | ".join(k): v for k, v in sorted(counts.items())})
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
