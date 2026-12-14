"""The ladder, stage 5: the purity puzzle, checks P1-P2 of docs/symmetry/ladder5-predictions.md.

For the 89 vibrations of stage 2 that were purer than predicted (N3 failures in shapes without ring symmetry, 49 shapes):
(a) move the corners (unequal ring values, same graph and unit-weight Laplacian) and profile the same eigenspaces against the new
    layers; (b) reweight the edge orbits at the uniform corners and profile every eigenspace carrying the same representation.
Seeds 1, 2, 3 for both. Machinery from scripts/ladder_data.py and scripts/ladder2_data.py.
Writes data/symmetry/ladder5_results.parquet and ladder5_checks.json. Single process.
Run: OMP_NUM_THREADS=2 uv run python scripts/ladder5_data.py
"""

from __future__ import annotations

import json
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.linalg as sl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder_data import CAP, ZERO, clusters, edges_of, layers  # noqa: E402
from ladder2_data import Group, perms  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
SEEDS = (1, 2, 3)


def unit(X: np.ndarray) -> np.ndarray:
    X = X - X.mean(axis=0)
    return X / np.linalg.norm(X, axis=1, keepdims=True)


def characters(P: list[np.ndarray], V: np.ndarray, cl: list[tuple[int, int]]) -> np.ndarray:
    per = np.array([(V * V[p]).sum(axis=0) for p in P])
    return np.array([per[:, a:b].sum(axis=1) for a, b in cl])


def layer_chars(P, H):
    return np.array([[float((h * h[p]).sum()) for p in P] for h in H])


def profile(H, V):
    return np.array([((h.T @ V) ** 2).sum(axis=0).mean() for h in H])


def copy_layers(G: Group, chiH: np.ndarray, chi: np.ndarray) -> list[int]:
    return [k for k in range(len(chiH)) for _ in range(int(round(G.inner(chiH[k], chi))))]


def analyse_shape(sid: str, construction: str, targets: list[dict], G: Group) -> list[dict]:
    ring = construction.split(":")[1]
    R = [i for i, ch in enumerate(ring) if ch == "1"]
    x0 = G.weights[R].sum(axis=0)
    pts = G.elems @ x0
    _, first = np.unique(np.round(pts, 7), axis=0, return_index=True)
    reps = np.sort(first)
    Xu = unit(pts[reps])
    n, d = Xu.shape
    E = edges_of(Xu)
    A = np.zeros((n, n))
    A[E[:, 0], E[:, 1]] = A[E[:, 1], E[:, 0]] = 1
    vals, vecs = sl.eigh(np.diag(A.sum(axis=1)) - A)
    cl = clusters(vals)
    Pu = perms(G, Xu)
    chiE = characters(Pu, vecs, cl)
    Hu, _, _ = layers(Xu, CAP[d])
    chiHu = layer_chars(Pu, Hu)
    out = []
    # the targets: stage-2 rungs, matched by frequency
    tgt = []
    for t in targets:
        idx = [i for i, (a, b) in enumerate(cl) if abs(vals[a:b].mean() - t["frequency"]) < 1e-8 * max(1, t["frequency"])]
        assert len(idx) == 1, (sid, t["rung"])
        tgt.append((t, idx[0]))
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        a = rng.uniform(0.6, 1.4, size=len(R))
        Xa = unit((G.elems[reps] @ (G.weights[R].T @ a)))
        # (a) same eigenspaces, new layers
        Pa = perms(G, Xa)
        Ha, _, _ = layers(Xa, CAP[d])
        chiHa = layer_chars(Pa, Ha)
        for t, i in tgt:
            a_, b_ = cl[i]
            prof = profile(Ha, vecs[:, a_:b_])
            cop = copy_layers(G, chiHa, chiE[i])
            sup = [k for k in range(len(prof)) if prof[k] >= ZERO]
            beyond = prof.sum() < 1 - ZERO
            blend = (not beyond) and set(sup) == set(cop) and len(set(cop)) >= 2
            out.append({"shape": sid, "construction": construction, "rung": t["rung"], "test": "a_ring_values", "seed": seed,
                        "frequency": t["frequency"], "multiplicity": int(b_ - a_), "uniform_copy_layers": t["copy_layers"],
                        "copy_layers": cop, "support": sup, "beyond_cap": bool(beyond), "blend": bool(blend),
                        "pure": bool(len(sup) == 1 and not beyond),
                        "minor_share": float(min(prof[k] for k in set(cop))) if cop and not beyond else None,
                        "ring_values": [float(x) for x in a]})
        # (b) uniform corners, weighted edge orbits (types told apart by length in the moved corners)
        lens = np.round(np.linalg.norm(Xa[E[:, 0]] - Xa[E[:, 1]], axis=1), 6)
        types = {v: j for j, v in enumerate(sorted(set(lens)))}
        assert len(types) == len(R), (sid, len(types), len(R))
        w = rng.uniform(0.5, 2.0, size=len(R))
        Aw = np.zeros((n, n))
        for (p, q), L in zip(E, lens):
            Aw[p, q] = Aw[q, p] = w[types[L]]
        vw, Vw = sl.eigh(np.diag(Aw.sum(axis=1)) - Aw)
        clw = clusters(vw)
        chiW = characters(Pu, Vw, clw)
        for t, i in tgt:
            rho = chiE[i]
            cop = copy_layers(G, chiHu, rho)
            carriers = [j for j in range(len(clw)) if int(round(G.inner(chiW[j], rho))) >= 1]
            for j in carriers:
                a_, b_ = clw[j]
                irreducible = int(round(G.inner(chiW[j], chiW[j]))) == 1
                prof = profile(Hu, Vw[:, a_:b_])
                sup = [k for k in range(len(prof)) if prof[k] >= ZERO]
                beyond = prof.sum() < 1 - ZERO
                blend = irreducible and (not beyond) and set(sup) == set(cop) and len(set(cop)) >= 2
                out.append({"shape": sid, "construction": construction, "rung": t["rung"], "test": "b_edge_weights",
                            "seed": seed, "frequency": float(vw[a_:b_].mean()), "multiplicity": int(b_ - a_),
                            "uniform_copy_layers": t["copy_layers"], "copy_layers": cop, "support": sup,
                            "beyond_cap": bool(beyond), "blend": bool(blend), "pure": bool(len(sup) == 1 and not beyond),
                            "irreducible": bool(irreducible),
                            "minor_share": float(min(prof[k] for k in set(cop))) if cop and not beyond else None,
                            "edge_weights": [float(x) for x in w]})
    return out


def main() -> None:
    e2 = pq.read_table(OUT / "ladder2_eigenspaces.parquet").to_pylist()
    s2 = {r["shape"]: r for r in pq.read_table(OUT / "ladder2_shapes.parquet").to_pylist()}
    targets = defaultdict(list)
    for r in e2:
        if r.get("n3") is False and not s2[r["shape"]]["ring_symmetry"]:
            targets[r["shape"]].append(r)
    groups_meta = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    cache: dict[str, Group] = {}
    rows = []
    t0 = time.time()
    for k, sid in enumerate(sorted(targets, key=lambda s: (s2[s]["dim"], s2[s]["corners"], s))):
        g = s2[sid]["group"]
        if g not in cache:
            cache[g] = Group(g, groups_meta[g])
        rows += analyse_shape(sid, s2[sid]["construction"], targets[sid], cache[g])
        print(f"[{k + 1}/{len(targets)}] {sid} {s2[sid]['construction']} targets={len(targets[sid])} total {time.time() - t0:.0f}s",
              flush=True)
    a = [r for r in rows if r["test"] == "a_ring_values"]
    b = [r for r in rows if r["test"] == "b_edge_weights"]
    checks = {
        "targets": sum(len(v) for v in targets.values()), "shapes": len(targets),
        "P1": {"profiles": len(a), "not_blended": [(r["shape"], r["rung"], r["seed"], r["support"], r["copy_layers"])
                                                   for r in a if not r["blend"]],
               "held": all(r["blend"] for r in a)},
        "P2": {"profiles": len(b), "not_blended": [(r["shape"], r["rung"], r["seed"], r["support"], r["copy_layers"],
                                                    r.get("irreducible")) for r in b if not r["blend"]],
               "held": all(r["blend"] for r in b)},
        "read_not_predicted": {
            "copy_layers_moved_under_a": sum(r["copy_layers"] != r["uniform_copy_layers"] for r in a),
            "smallest_minor_share_a": min((r["minor_share"] for r in a if r["minor_share"] is not None), default=None),
            "smallest_minor_share_b": min((r["minor_share"] for r in b if r["minor_share"] is not None), default=None),
        },
    }
    keys = sorted({k for r in rows for k in r})                      # every row gets every column (pyarrow reads row 1 only)
    rows = [{k: r.get(k) for k in keys} for r in rows]
    pq.write_table(pa.Table.from_pylist(rows), OUT / "ladder5_results.parquet")
    (OUT / "ladder5_checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps({k: (v if k != "P1" and k != "P2" else {kk: (vv if kk != "not_blended" else vv[:12]) for kk, vv in v.items()})
                      for k, v in checks.items()}, indent=1))


if __name__ == "__main__":
    main()
