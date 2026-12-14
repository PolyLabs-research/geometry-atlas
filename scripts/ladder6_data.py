"""The ladder, stage 6: the order problem, checks O1-O3 of docs/symmetry/ladder6-predictions.md and the read-only items.

For the 266 shapes of stage 2: spectrum, layers, eigenspace and layer characters (stage 2's machinery); per group, the pool of
distinct irreducible characters found as eigenspaces; per shape and pooled representation present on the corners: lowest and mean
frequency, the trace-formula mean deg - <chi, N>/m (N(w) = corners moved to a neighbour), multiplicity, dimension, lowest copy
layer, full and edge reflection Casimirs. Kendall's tau between the frequency order and each yardstick.
Writes data/symmetry/ladder6_reps.parquet, ladder6_shapes.parquet and ladder6_checks.json. Single process, two passes.
Run: OMP_NUM_THREADS=2 uv run python scripts/ladder6_data.py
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
from ladder_data import CAP, clusters, edges_of, layers  # noqa: E402
from ladder2_data import Group, build_shape, perms  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
MAX_ORDER = 51840


def class_of(G: Group, M: np.ndarray) -> int:
    """Index of the conjugacy class (among G.reps) containing M: compare with every rep's conjugacy-invariant data cheaply by
    searching the class of M via the element index built in Group."""
    return G.class_index[G.index[G.key(M)]]


def prepare_group(G: Group) -> None:
    """Class index of every element (recomputed: Group keeps only the representatives), reflection and simple-reflection classes."""
    n = len(G.elems)
    cls = -np.ones(n, dtype=int)
    reps_idx = [G.index[G.key(r)] for r in G.reps]
    for c, i in enumerate(reps_idx):
        if cls[i] >= 0:
            continue
        cls[i] = c
        stack = [i]
        while stack:
            g = G.elems[stack.pop()]
            for s in G.gens:
                k = G.index[G.key(s @ g @ s)]
                if cls[k] < 0:
                    cls[k] = c
                    stack.append(k)
    G.class_index = cls
    d = G.rank
    G.reflection_classes = [c for c, w in enumerate(G.reps)
                            if abs(np.linalg.det(w) + 1) < 1e-9 and abs(np.trace(w) - (d - 2)) < 1e-9]
    G.simple_class = [class_of(G, s) for s in G.gens]


def kendall(a: list[float], b: list[float]) -> float | None:
    n = len(a)
    if n < 3:
        return None
    s, tot = 0, 0
    for i in range(n):
        for j in range(i + 1, n):
            x, y = np.sign(a[i] - a[j]), np.sign(b[i] - b[j])
            if x == 0 or y == 0:
                continue
            s += x * y
            tot += 1
    return float(s / tot) if tot else None


def shape_data(sid: str, construction: str, G: Group) -> dict:
    X = build_shape(G, construction)
    X = X - X.mean(axis=0)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    n, d = X.shape
    E = edges_of(X)
    A = np.zeros((n, n))
    A[E[:, 0], E[:, 1]] = A[E[:, 1], E[:, 0]] = 1
    deg = float(A.sum(axis=1)[0])
    vals, vecs = sl.eigh(np.diag(A.sum(axis=1)) - A)
    cl = clusters(vals)
    P = perms(G, X)
    per = np.array([(vecs * vecs[p]).sum(axis=0) for p in P])
    chiE = np.array([per[:, a:b].sum(axis=1) for a, b in cl])
    H, _, sat = layers(X, CAP[d])
    chiH = np.array([[float((h * h[p]).sum()) for p in P] for h in H])
    chi_perm = np.array([float((p == np.arange(n)).sum()) for p in P])
    Nw = np.array([float(A[np.arange(n), p].sum()) for p in P])          # corners moved to a neighbour by the class rep
    freqs = [float(vals[a:b].mean()) for a, b in cl]
    return {"sid": sid, "construction": construction, "n": n, "deg": deg, "chiE": chiE, "chiH": chiH, "chi_perm": chi_perm,
            "N": Nw, "freqs": freqs, "mults": [b - a for a, b in cl], "saturated": sat}


def main() -> None:
    t0 = time.time()
    pred = {r["shape"]: r for r in json.loads((OUT / "ladder_predicted.json").read_text())["shapes"]}
    s1 = {r["shape"]: r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist()}
    gm = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    only = set(sys.argv[1:])                                              # optional shape filter, for testing
    todo = [s for s in sorted(s1, key=lambda s: (s1[s]["dim"], s1[s]["corners"], s)) if pred[s]["group_order"] <= MAX_ORDER
            and (not only or s in only)]
    cache: dict[str, Group] = {}
    data = {}
    pools: dict[str, list[np.ndarray]] = defaultdict(list)
    for k, sid in enumerate(todo):                                       # pass 1: spectra, characters, pools
        g = pred[sid]["group"]
        if g not in cache:
            cache[g] = Group(g, gm[g])
            prepare_group(cache[g])
        G = cache[g]
        D = shape_data(sid, pred[sid]["construction"], G)
        data[sid] = D
        for chi in D["chiE"]:
            if abs(G.inner(chi, chi) - 1) < 1e-6 and not any(np.allclose(chi, q, atol=1e-6) for q in pools[g]):
                pools[g].append(chi)
        print(f"[{k + 1}/{len(todo)}] {sid} {g} n={D['n']} pool={len(pools[g])} total {time.time() - t0:.0f}s", flush=True)
    rep_rows, shape_rows = [], []
    o1 = {}
    for g, G in cache.items():                                         # O1: Casimirs of the pool
        h = int(gm[g]["coxeter_number"])
        cas = []
        for chi in pools[g]:
            dim = chi[G.class_index[G.index[G.key(np.eye(G.rank))]]]
            cas.append(sum(G.sizes[c] * (1 - chi[c] / dim) for c in G.reflection_classes))
        V = [c for chi, c in zip(pools[g], cas) if abs(chi[G.class_index[G.index[G.key(np.eye(G.rank))]]] - G.rank) < 1e-9
             and abs(c - h) < 1e-6]
        nontriv = [c for c in cas if c > 1e-9]
        o1[g] = {"h": h, "pool": len(pools[g]), "classes": len(G.reps), "coordinate_casimir_is_h": bool(V),
                 "min_nontrivial_casimir": float(min(nontriv)) if nontriv else None,
                 "held": bool(V) and min(nontriv) >= h - 1e-6}
    o2_fail, o3_fail, o3_tested = [], [], 0
    for sid, D in data.items():                                        # pass 2: per shape and pooled representation
        g = pred[sid]["group"]
        G = cache[g]
        e = G.class_index[G.index[G.key(np.eye(G.rank))]]
        ring = pred[sid]["construction"].split(":")[1]
        edge_classes = sorted({G.simple_class[i] for i, ch in enumerate(ring) if ch == "1"})
        reps = []
        for chi in pools[g]:
            m = int(round(G.inner(chi, D["chi_perm"])))
            if m == 0:
                continue
            dim = chi[e]
            carriers = [j for j in range(len(D["chiE"])) if G.inner(D["chiE"][j], chi) > 0.5]
            lam_min = min(D["freqs"][j] for j in carriers)
            # mean frequency over the m copies: from eigenspaces, weighting each by its multiplicity of chi
            eig_sum = sum(G.inner(D["chiE"][j], chi) * D["freqs"][j] for j in carriers)
            mean_eig = eig_sum / m
            mean_trace = D["deg"] - G.inner(chi, D["N"]) / m
            if abs(mean_eig - mean_trace) > 1e-8 * max(1, abs(mean_eig)):
                o2_fail.append((sid, int(dim), m, mean_eig, mean_trace))
            layer_mult = [int(round(G.inner(D["chiH"][k], chi))) for k in range(len(D["chiH"]))]
            bX = next((k for k, c in enumerate(layer_mult) if c > 0), None)
            cas = sum(G.sizes[c] * (1 - chi[c] / dim) for c in G.reflection_classes)
            ecas = sum(G.sizes[c] * (1 - chi[c] / dim) for c in edge_classes)
            reps.append({"shape": sid, "group": g, "construction": pred[sid]["construction"], "dim": int(round(dim)),
                         "copies": m, "lambda_min": lam_min, "mean_eig": mean_eig, "mean_trace": mean_trace,
                         "lowest_copy_layer": bX, "casimir": float(cas), "edge_casimir": float(ecas),
                         "is_trivial": bool(abs(dim - 1) < 1e-9 and np.allclose(chi, 1)),
                         "is_coordinate": bool(abs(dim - G.rank) < 1e-9 and abs(cas - int(gm[g]["coxeter_number"])) < 1e-6
                                               and m >= 1 and lam_min == min(r for r in D["freqs"] if r > 1e-9))})
        rest = sorted([r for r in reps if not r["is_trivial"] and not r["is_coordinate"]], key=lambda r: r["lambda_min"])
        if len(rest) >= 1:
            o3_tested += 1
            second = rest[0]
            emin = min(r["edge_casimir"] for r in rest)
            if second["edge_casimir"] > emin + 1e-6:
                o3_fail.append((sid, pred[sid]["construction"], second["dim"], second["edge_casimir"], emin))
        nt = [r for r in reps if not r["is_trivial"]]
        lam = [r["lambda_min"] for r in nt]
        shape_rows.append({"shape": sid, "group": g, "construction": pred[sid]["construction"], "corners": D["n"],
                           "representations": len(reps),
                           "multiplicity_free": all(r["copies"] == 1 for r in reps),
                           "tau_edge_casimir": kendall(lam, [r["edge_casimir"] for r in nt]),
                           "tau_casimir": kendall(lam, [r["casimir"] for r in nt]),
                           "tau_lowest_layer": kendall(lam, [r["lowest_copy_layer"] if r["lowest_copy_layer"] is not None
                                                             else 99 for r in nt]),
                           "tau_trace_mean": kendall(lam, [r["mean_trace"] for r in nt]),
                           "pool_complete": len(pools[g]) == len(G.reps)})
        rep_rows += reps
    taus = {k: [r[k] for r in shape_rows if r[k] is not None] for k in
            ("tau_edge_casimir", "tau_casimir", "tau_lowest_layer", "tau_trace_mean")}
    best = defaultdict(int)
    for r in shape_rows:
        vals_ = {k: r[k] for k in taus if r[k] is not None}
        if vals_:
            top = max(vals_.values())
            for k, v in vals_.items():
                if v >= top - 1e-12:
                    best[k] += 1
    checks = {
        "O1": {"groups": o1, "held": all(v["held"] for v in o1.values())},
        "O2": {"failures": o2_fail[:20], "count": len(o2_fail), "held": not o2_fail},
        "O3": {"tested": o3_tested, "failures": o3_fail, "held": not o3_fail},
        "read_not_predicted": {
            "median_tau": {k: float(np.median(v)) for k, v in taus.items()},
            "mean_tau": {k: float(np.mean(v)) for k, v in taus.items()},
            "best_yardstick_count (ties shared)": dict(best),
            "multiplicity_free_shapes": sum(r["multiplicity_free"] for r in shape_rows),
            "pool_complete_groups": {g: len(pools[g]) == len(cache[g].reps) for g in cache},
        },
    }
    for rows, name in ((rep_rows, "ladder6_reps"), (shape_rows, "ladder6_shapes")):
        keys = sorted({k for r in rows for k in r})
        pq.write_table(pa.Table.from_pylist([{k: r.get(k) for k in keys} for r in rows]), OUT / f"{name}.parquet")
    (OUT / "ladder6_checks.json").write_text(json.dumps(checks, indent=1, default=float))
    print(json.dumps({k: v for k, v in checks.items() if k != "O3"} | {"O3": {kk: (vv if kk != "failures" else vv[:15])
                                                                            for kk, vv in checks["O3"].items()}},
                     indent=1, default=float)[:5000])


if __name__ == "__main__":
    main()
