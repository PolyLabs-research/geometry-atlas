"""The ladder, stage 1: checks L1-L4 of docs/symmetry/ladder-predictions.md and the read-only items.

For each of the 373 catalogue shapes with stored coordinates: the full Laplacian spectrum of the edge graph (unit weights), the
polynomial layers on the corners (layer k = restrictions of degree <= k minus those of degree <= k-1), the energy profile of
every eigenspace across the layers, the ladder metrics, and the design strength and number of distances.
Writes data/symmetry/ladder_shapes.parquet, ladder_eigenspaces.parquet and ladder_checks.json. Single process.
Run: OMP_NUM_THREADS=2 uv run python scripts/ladder_data.py            (all shapes)
     OMP_NUM_THREADS=2 uv run python scripts/ladder_data.py --only 3d-0003 4d-0044 --no-write
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.linalg as sl
from scipy.spatial import cKDTree
from scipy.special import eval_gegenbauer

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
CAP = {3: 14, 4: 13, 5: 10, 6: 9, 7: 8, 8: 7}      # highest layer computed, by dimension (registered)
ZERO = 1e-8                                         # energies below this count as zero (registered)
FREQ_TOL = 1e-7                                     # relative tolerance for equal frequencies (registered)
RANK_TOL = 1e-9                                     # new layer directions: singular value above this x largest column norm


def load() -> tuple[list[dict], dict]:
    pred = {r["shape"]: r for r in json.loads((OUT / "ladder_predicted.json").read_text())["shapes"]}
    shapes = {r["shape"]: r for r in pq.read_table(ROOT / "data/coxeter/shapes.parquet").to_pylist() if r["shape"] in pred}
    cols = ["shape", "i"] + [f"x{k}" for k in range(1, 9)]
    t = pq.read_table(ROOT / "data/coxeter/vertices.parquet", columns=cols).to_pydict()
    coords = defaultdict(list)
    for idx in range(len(t["shape"])):
        if t["shape"][idx] in pred:
            coords[t["shape"][idx]].append([t[f"x{k}"][idx] for k in range(1, 9)])
    out = []
    for sid, s in shapes.items():
        X = np.array(coords[sid], dtype=float)[:, : s["dim"]]
        out.append({**s, "X": X})
    out.sort(key=lambda r: (r["dim"], r["vertices"], r["shape"]))
    return out, pred


def edges_of(X: np.ndarray) -> np.ndarray:
    tree = cKDTree(X)
    dist, _ = tree.query(X, k=2)
    a = float(dist[:, 1].min())
    return tree.query_pairs(a * (1 + 1e-6), output_type="ndarray")


def layers(X: np.ndarray, cap: int) -> tuple[list[np.ndarray], list[dict], bool]:
    """Orthonormal bases of layers 0..K (K = saturation or cap), with rank diagnostics."""
    n, d = X.shape
    H0 = np.ones((n, 1)) / math.sqrt(n)
    out, diag, basis = [H0], [{"k": 0, "dim": 1}], H0
    for k in range(1, cap + 1):
        if basis.shape[1] == n:
            break
        M = np.column_stack([np.prod(X[:, list(m)], axis=1)
                             for m in itertools.combinations_with_replacement(range(d), k)])
        scale = float(np.linalg.norm(M, axis=0).max())
        for _ in range(2):
            M -= basis @ (basis.T @ M)
        U, s, _ = np.linalg.svd(M, full_matrices=False)
        r = int((s > RANK_TOL * scale).sum())
        H = U[:, :r]
        H -= basis @ (basis.T @ H)
        H, _ = np.linalg.qr(H)
        out.append(H)
        basis = np.hstack([basis, H])
        diag.append({"k": k, "dim": r, "smallest_kept": float(s[r - 1] / scale) if r else None,
                     "largest_dropped": float(s[r] / scale) if r < len(s) else None})
    return out, diag, basis.shape[1] == n


def clusters(vals: np.ndarray) -> list[tuple[int, int]]:
    out, i, n = [], 0, len(vals)
    while i < n:
        j = i
        while j + 1 < n and abs(vals[j + 1] - vals[i]) <= FREQ_TOL * max(1.0, abs(vals[i])):
            j += 1
        out.append((i, j + 1))
        i = j + 1
    return out


def harm_dim(k: int, d: int) -> int:
    return math.comb(k + d - 1, d - 1) - (math.comb(k + d - 3, d - 1) if k >= 2 else 0)


def gegen(k: int, d: int, t: np.ndarray) -> np.ndarray:
    lam = (d - 2) / 2
    return eval_gegenbauer(k, lam, t) / eval_gegenbauer(k, lam, 1.0)


def analyse(s: dict, pred: dict) -> tuple[dict, list[dict]]:
    t0 = time.time()
    X = s["X"] - s["X"].mean(axis=0)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    n, d = X.shape
    E = edges_of(X)
    deg = np.bincount(E.ravel(), minlength=n)
    A = np.zeros((n, n))
    A[E[:, 0], E[:, 1]] = 1
    A[E[:, 1], E[:, 0]] = 1
    L = np.diag(A.sum(axis=1)) - A
    vals, vecs = sl.eigh(L)
    H, ldiag, saturated = layers(X, CAP[d])
    energy = np.array([((h.T @ vecs) ** 2).sum(axis=0) for h in H])   # layers x eigenvectors
    rows = []
    for idx, (a, b) in enumerate(clusters(vals)):
        prof = energy[:, a:b].mean(axis=1)
        cover = float(prof.sum())
        support = [k for k in range(len(prof)) if prof[k] >= ZERO]
        beyond = cover < 1 - ZERO
        rows.append({"shape": s["shape"], "rung": idx, "frequency": float(vals[a:b].mean()), "multiplicity": b - a,
                     "lowest": support[0] if support else None, "degree": None if beyond else (support[-1] if support else None),
                     "beyond_cap": bool(beyond), "pure": bool(len(support) == 1 and not beyond), "support": support,
                     "profile": [float(x) for x in prof], "coverage": cover})
    # ladder metrics
    strict = 0
    for r in rows[1:]:
        if r["pure"] and r["degree"] == r["rung"]:
            strict = r["rung"]
        else:
            break
    ordered, last = 0, 0
    for r in rows[1:]:
        if r["pure"] and r["degree"] is not None and r["degree"] >= last:
            ordered, last = r["rung"], r["degree"]
        else:
            break
    # distances and design strength (vertex-transitive: one row suffices)
    g = np.clip(X @ X[0], -1, 1)
    distinct = np.unique(np.round(g[np.arange(n) != 0], 9))
    s_dist = len(distinct)
    nbr = E[(E[:, 0] == 0) | (E[:, 1] == 0)].ravel()
    alpha = float(np.mean(g[nbr[nbr != 0]]))
    jmax = min(max(2 * s_dist + 2, 6), 40)
    t_design = 0
    for j in range(1, jmax + 1):
        if abs(gegen(j, d, g).sum()) / n < 1e-9:
            t_design = j
        else:
            break
    dgs = t_design >= 2 * s_dist - 2
    l4 = None
    if dgs:
        dd = int(deg[0])
        theta = [dd * float(gegen(k, d, np.array(alpha))) for k in range(s_dist)]
        mult = [harm_dim(k, d) for k in range(s_dist)]
        mult.append(n - sum(mult))
        theta.append(-sum(t * m for t, m in zip(theta, mult[:-1])) / mult[-1])
        formula = np.sort(np.repeat(dd - np.array(theta), mult))
        spec_ok = bool(len(formula) == n and np.max(np.abs(formula - vals)) < 1e-8 * max(1.0, dd))
        union_ok = True
        for r in rows:
            ks = {k for k in range(s_dist + 1) if abs((dd - theta[k]) - r["frequency"]) < 1e-8 * max(1.0, dd)}
            if not set(r["support"]) <= ks or r["beyond_cap"]:
                union_ok = False
        l4 = {"s": s_dist, "t": t_design, "alpha": alpha, "spectrum_matches_formula": spec_ok,
              "eigenspaces_are_unions_of_layers": union_ok, "held": bool(spec_ok and union_ok)}
    p = pred[s["shape"]]
    r1 = rows[1]
    shape_row = {
        "shape": s["shape"], "name": s["name"], "dim": d, "corners": n, "edges": int(len(E)),
        "edges_match_f_vector": bool(len(E) == s["f_vector"][1]), "degree_uniform": bool(deg.min() == deg.max()),
        "construction": p["construction"], "r_prime": p["r_prime"], "predicted_degree": p["predicted_degree"],
        "predicted_support": p["predicted_support_first"],
        "rungs": len(rows), "layer_dims": [x["dim"] for x in ldiag], "harm_dims": [harm_dim(k, d) for k in range(len(ldiag))],
        "saturated": saturated, "worst_rank_gap": min((x["smallest_kept"] / max(x["largest_dropped"], 1e-300)
                                                       for x in ldiag[1:] if x.get("largest_dropped") is not None
                                                       and x.get("smallest_kept") is not None), default=None),
        "rung1_multiplicity": r1["multiplicity"], "rung1_degree": r1["degree"], "rung1_support": r1["support"],
        "rung1_profile": r1["profile"],
        "rung2_lowest": rows[2]["lowest"] if len(rows) > 2 else None,
        "rung2_degree": rows[2]["degree"] if len(rows) > 2 else None,
        "degree_sequence": [r["degree"] for r in rows], "lowest_sequence": [r["lowest"] for r in rows],
        "pure_count": sum(r["pure"] for r in rows), "strict_height": strict, "ordered_pure_prefix": ordered,
        "complete_ladder": ordered == len(rows) - 1,
        "distances": s_dist, "design_strength": t_design, "dgs": dgs, "l4": json.dumps(l4) if l4 else None,
        "seconds": round(time.time() - t0, 2),
    }
    return shape_row, rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args()
    shapes, pred = load()
    if args.only:
        shapes = [s for s in shapes if s["shape"] in set(args.only)]
    srows, erows = [], []
    t0 = time.time()
    for i, s in enumerate(shapes):
        sr, er = analyse(s, pred)
        srows.append(sr)
        erows.extend(er)
        print(f"[{i + 1}/{len(shapes)}] {s['shape']} n={sr['corners']} rungs={sr['rungs']} "
              f"rung1 deg {sr['rung1_degree']} (pred {sr['predicted_degree']}) {sr['seconds']}s "
              f"total {time.time() - t0:.0f}s", flush=True)
    if args.no_write:
        for sr in srows:
            print(json.dumps({k: sr[k] for k in ("shape", "name", "layer_dims", "degree_sequence", "lowest_sequence",
                                                  "rung1_support", "strict_height", "ordered_pure_prefix", "worst_rank_gap",
                                                  "distances", "design_strength", "dgs", "l4")}))
        return
    checks = judge(srows)
    pq.write_table(pa.Table.from_pylist(srows), OUT / "ladder_shapes.parquet")
    pq.write_table(pa.Table.from_pylist(erows), OUT / "ladder_eigenspaces.parquet")
    (OUT / "ladder_checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps({k: v for k, v in checks.items() if k != "read_not_predicted"}, indent=1))


def judge(srows: list[dict]) -> dict:
    ok_input = [r for r in srows if r["edges_match_f_vector"] and r["degree_uniform"]]
    l1_fail = [r["shape"] for r in srows if r["rung1_multiplicity"] != r["dim"]]
    predicted = [r for r in srows if r["predicted_degree"] is not None]
    l2a_fail = [r["shape"] for r in predicted if r["rung1_degree"] != r["predicted_degree"]]
    l2b_fail = [r["shape"] for r in predicted if r["rung1_support"] != sorted(set(r["predicted_support"]))]
    three = [r for r in srows if r["rungs"] >= 3]
    l3_fail = [r["shape"] for r in three if r["rung2_lowest"] != 2]
    dgs = [r for r in srows if r["dgs"]]
    l4_fail = [r["shape"] for r in dgs if not json.loads(r["l4"])["held"]]
    by = defaultdict(list)
    for r in srows:
        by[r["strict_height"]].append(r["shape"])
    return {
        "input": {"shapes": len(srows), "edges_and_degrees_ok": len(ok_input)},
        "L1": {"shapes": len(srows), "failures": l1_fail, "held": not l1_fail},
        "L2": {"predicted_shapes": len(predicted), "a_failures": l2a_fail, "b_failures": l2b_fail,
               "held": not l2a_fail and not l2b_fail},
        "L3": {"shapes_with_three_frequencies": len(three), "failures": l3_fail, "held": not l3_fail},
        "L4": {"dgs_shapes": [r["shape"] for r in dgs], "failures": l4_fail, "held": bool(dgs) and not l4_fail},
        "read_not_predicted": {
            "strict_height_counts": {str(k): len(v) for k, v in sorted(by.items())},
            "complete_ladders": [r["shape"] for r in srows if r["complete_ladder"]],
            "omnitruncated_24cell": [{k: r[k] for k in ("rung1_degree", "rung1_support", "rung1_profile")}
                                     for r in srows if r["shape"] == "4d-0033"],
            "not_saturated": [r["shape"] for r in srows if not r["saturated"]],
            "worst_rank_gap": min((r["worst_rank_gap"] for r in srows if r["worst_rank_gap"]), default=None),
        },
    }


if __name__ == "__main__":
    main()
