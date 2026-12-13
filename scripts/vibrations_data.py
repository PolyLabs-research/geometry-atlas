"""Why simple shapes make the slowest spring vibration equal lambda_2: checks V1-V3 of docs/symmetry/vibrations-predictions.md.

For every shape of dimension 3 to 8 with stored coordinates: the symmetric movement fields (commuting with the reflection group of
the stored construction), K and the Laplace matrix on them, and for simple shapes the corner Gram matrix of edge directions.
Writes data/symmetry/vibrations_*. Single process.
Run: uv run python scripts/vibrations_data.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict, deque
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from atlas.coxeter import gram  # noqa: E402

OUT = ROOT / "data/symmetry"


def main() -> None:
    t0 = time.time()
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist()}
    groups = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    spec = {r["shape"]: r for r in pq.read_table(OUT / "spectral_shapes.parquet").to_pylist()}
    big = {x["shape"]: x["smallest_of_RRt"] for x in json.loads((OUT / "spectral_amendment.json").read_text())["read_not_predicted"]["a2_shapes"]}
    cols = ["shape"] + [f"x{k}" for k in range(1, 9)]
    vt = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for i in range(len(vt["shape"])):
        coords[vt["shape"][i]].append([vt[f"x{k}"][i] for k in range(1, 9)])
    rows, f1, f2, f3 = [], [], [], []
    for sid in sorted(spec, key=lambda s: (shapes[s]["dim"], shapes[s]["vertices"], s)):
        s, r = shapes[sid], spec[sid]
        d = s["dim"]
        g, ring = s["constructions"][0].split(":")
        Mx = groups[g]["matrix"]
        Mx = np.array(json.loads(Mx) if isinstance(Mx, str) else Mx)
        N = np.linalg.cholesky(gram(Mx))                          # rows: unit mirror normals, same frame as the stored corners
        ringed = [i for i, ch in enumerate(ring) if ch == "1"]
        free = [i for i, ch in enumerate(ring) if ch == "0"]
        X = np.array([row[:d] for row in coords[sid]], dtype=float)
        V = len(X)
        scale = float(np.linalg.norm(X, axis=1).max())
        tree = cKDTree(X)
        dist, _ = tree.query(X, k=2)
        a = float(dist[:, 1].min())
        P = tree.query_pairs(a * (1 + 1e-6), output_type="ndarray")
        U = (X[P[:, 1]] - X[P[:, 0]]) / a
        # the seed corner: on the unringed mirrors, on the positive side of the ringed ones
        dots = X @ N.T
        ok = np.all(np.abs(dots[:, free]) < 1e-8 * scale, axis=1) & np.all(dots[:, ringed] > 1e-8 * scale, axis=1) if free else np.all(dots[:, ringed] > 1e-8 * scale, axis=1)
        seeds = np.flatnonzero(ok)
        if len(seeds) != 1:
            f1.append([sid, "seed", int(len(seeds))])
            continue
        seed = int(seeds[0])
        perms = []
        for i in range(len(N)):
            img = X - 2 * np.outer(X @ N[i], N[i])
            dd, idx = tree.query(img)
            if dd.max() > 1e-7 * scale:
                raise RuntimeError(f"{sid}: reflection {i} does not map corners to corners")
            perms.append(idx)
        # symmetric movement fields: value at the seed fixed by the unringed reflections, carried around by the group
        if free:
            _, sv, vh = np.linalg.svd(N[free])
            basis0 = vh[len(free):]
        else:
            basis0 = np.eye(d)
        fields, consist = [], 0.0
        for b in basis0:
            delta = np.zeros((V, d))
            seen = np.zeros(V, bool)
            delta[seed], seen[seed] = b, True
            q = deque([seed])
            while q:
                v = q.popleft()
                for i, pm in enumerate(perms):
                    u = pm[v]
                    val = delta[v] - 2 * (delta[v] @ N[i]) * N[i]
                    if not seen[u]:
                        delta[u], seen[u] = val, True
                        q.append(u)
                    else:
                        consist = max(consist, float(np.linalg.norm(delta[u] - val)))
            fields.append(delta)
        k = len(fields)

        def apply(delta):
            diff = delta[P[:, 0]] - delta[P[:, 1]]
            proj = np.einsum("ij,ij->i", diff, U)[:, None] * U
            Kd, Ld = np.zeros_like(delta), np.zeros_like(delta)
            np.add.at(Kd, P[:, 0], proj)
            np.add.at(Kd, P[:, 1], -proj)
            np.add.at(Ld, P[:, 0], diff)
            np.add.at(Ld, P[:, 1], -diff)
            return Kd, Ld

        resid = 0.0
        for delta in fields:
            Kd, Ld = apply(delta)
            resid = max(resid, float(np.linalg.norm(Kd - Ld) / max(np.linalg.norm(Ld), 1e-30)))
        Bm = np.stack([f.ravel() for f in fields], axis=1)
        Qo, _ = np.linalg.qr(Bm)
        LQ = np.stack([apply(Qo[:, j].reshape(V, d))[1].ravel() for j in range(k)], axis=1)
        qvals = np.sort(np.linalg.eigvalsh(Qo.T @ LQ))
        # each symmetric eigenvalue must be an eigenvalue of L at least d times
        A = sp.coo_matrix((np.ones(len(P)), (P[:, 0], P[:, 1])), shape=(V, V))
        A = (A + A.T).tocsr()
        L = (sp.diags(np.asarray(A.sum(axis=1)).ravel()) - A).tocsc()
        mults = []
        if V <= 1500:
            ev = np.linalg.eigvalsh(L.toarray())
            for qv in qvals:
                mults.append(int(np.sum(np.abs(ev - qv) <= 1e-7 * max(1.0, qv))))
        else:
            for qv in qvals:
                near = sla.eigsh(L, k=min(V - 2, d + 4), sigma=qv - 1e-4 * max(qv, 1e-3), which="LM", tol=1e-12, return_eigenvectors=False)
                mults.append(int(np.sum(np.abs(near - qv) <= 1e-7 * max(1.0, qv))))
        v1_ok = (k == len(ringed) and resid < 1e-9 and consist < 1e-8 * max(1.0, scale) and all(m >= d for m in mults))
        if not v1_ok:
            f1.append([sid, k, len(ringed), resid, consist, mults])
        row = {"shape": sid, "name": s["name"], "dim": d, "corners": V, "degree": r["degree"], "rings": len(ringed), "regular": bool(s["regular"]),
               "symmetric_fields": k, "K_minus_L_residual": resid, "symmetric_eigenvalues": json.dumps([float(x) for x in qvals]),
               "symmetric_multiplicities_in_L": json.dumps(mults), "lambda_2": r["lambda_2"], "gamma_min": None, "mu": None}
        if r["degree"] == d:
            nb = [int(P[e, 1]) if P[e, 0] == seed else int(P[e, 0]) for e in np.flatnonzero((P[:, 0] == seed) | (P[:, 1] == seed))]
            W = (X[nb] - X[seed]) / a
            gmin = float(np.linalg.eigvalsh(W @ W.T).min())
            mu = r["mechanics"] if r["mechanics"] is not None else big.get(sid)
            row["gamma_min"], row["mu"] = gmin, mu
            if mu is None or abs(mu - 2 * gmin) > 1e-6 * mu:
                f2.append([sid, mu, 2 * gmin])
            simplex = V == d + 1
            if simplex:
                if not 2 * gmin < qvals.min() * (1 - 1e-9):
                    f3.append([sid, "simplex", 2 * gmin, float(qvals.min())])
            else:
                if abs(2 * gmin - qvals.min()) > 1e-6 * qvals.min() or abs(qvals.min() - r["lambda_2"]) > 1e-6 * r["lambda_2"]:
                    f3.append([sid, 2 * gmin, float(qvals.min()), r["lambda_2"]])
        rows.append(row)
        if len(rows) % 75 == 0:
            print(f"  {len(rows)} shapes [{time.time() - t0:.0f}s]", flush=True)
    simple = [x for x in rows if x["gamma_min"] is not None]
    checks = [{"check": "V1", "statement": "symmetric movement fields: dimension = rings, K = L x I on them, eigenvalues in L with multiplicity >= d",
               "cases_checked": len(spec), "held": not f1, "failures": f1[:12], "failure_count": len(f1)},
              {"check": "V2", "statement": "simple shapes: mu = 2 gamma_min (the floor is reached) (less sure)",
               "cases_checked": len(simple), "held": bool(simple) and not f2, "failures": f2[:12], "failure_count": len(f2)},
              {"check": "V3", "statement": "simple non-simplex: 2 gamma_min = smallest symmetric eigenvalue = lambda_2; simplices: 2 gamma_min below it",
               "cases_checked": len(simple), "held": bool(simple) and not f3, "failures": f3[:12], "failure_count": len(f3)}]
    pq.write_table(pa.Table.from_pylist(rows), OUT / "vibrations_shapes.parquet")
    (OUT / "vibrations_checks.json").write_text(json.dumps({"checks": checks}, indent=1))
    for c in checks:
        print(c["check"], "HELD" if c["held"] else "FAILED", c["cases_checked"], c["failure_count"], c["failures"][:4])
    print(f"[{time.time() - t0:.0f}s]")


if __name__ == "__main__":
    main()
