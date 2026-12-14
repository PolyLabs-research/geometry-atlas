"""The ladder, stage 2: checks N1-N3 of docs/symmetry/ladder2-predictions.md and the read-only items.

For every stage-1 shape whose largest group has at most 51,840 elements: the group is built from its Coxeter matrix (unit simple
normals from the Cholesky factor of the Gram matrix, closure, conjugacy classes), the shape is rebuilt as the orbit of
x0 = sum of the ringed fundamental weights in that frame, and stage 1's machinery (scripts/ladder_data.py) gives the spectrum,
layers and energy profiles. Characters of every eigenspace, every layer and the corner permutation are taken at one element of
each class; inner products are exact class sums. Fake degrees come from Molien's formula, read off by FFT on a circle.
Writes data/symmetry/ladder2_shapes.parquet, ladder2_eigenspaces.parquet and ladder2_checks.json. Single process.
Run: OMP_NUM_THREADS=2 uv run python scripts/ladder2_data.py            (all 266 shapes)
     OMP_NUM_THREADS=2 uv run python scripts/ladder2_data.py --only 3d-0014 --no-write
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.linalg as sl
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder_data import CAP, ZERO, clusters, edges_of, layers  # noqa: E402  (same machinery as stage 1)

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
MAX_ORDER = 51840
INT_TOL = 1e-6          # inner products must be this close to integers
FAKE_TOL = 1e-4         # fake-degree coefficients must be this close to integers
RADIUS, POINTS = 0.95, 256


class Group:
    def __init__(self, name: str, row: dict):
        edges = json.loads(row["edges"]) if isinstance(row["edges"], str) else row["edges"]
        r = row["rank"]
        M = np.full((r, r), 2.0)
        for a, b, lab in edges:
            M[a - 1, b - 1] = M[b - 1, a - 1] = lab
        C = -np.cos(np.pi / M)
        np.fill_diagonal(C, 1.0)
        N = np.linalg.cholesky(C)                       # rows: unit simple normals, <n_i, n_j> = C_ij
        self.name, self.rank, self.order = name, r, int(row["order"])
        self.degrees = [int(x) for x in row["degrees"]]
        self.exponents = sorted(int(x) for x in row["exponents"])
        self.normals = N
        self.weights = np.linalg.inv(N.T)              # rows: fundamental weights, <w_i, n_j> = delta_ij
        self.gens = [np.eye(r) - 2 * np.outer(n, n) for n in N]
        v = self.weights.T @ (1.0 + 0.137 * np.arange(1, r + 1))   # a point of the open chamber: free orbit
        self.v = v
        elems, index = [np.eye(r)], {self.key(np.eye(r)): 0}
        i = 0
        while i < len(elems):
            g = elems[i]
            for s in self.gens:
                h = s @ g
                k = self.key(h)
                if k not in index:
                    index[k] = len(elems)
                    elems.append(h)
            i += 1
        assert len(elems) == self.order, (name, len(elems), self.order)
        self.elems, self.index = np.array(elems), index
        cls = -np.ones(len(elems), dtype=int)
        reps, sizes = [], []
        for i in range(len(elems)):
            if cls[i] >= 0:
                continue
            c = len(reps)
            reps.append(i)
            cls[i] = c
            stack, count = [i], 1
            while stack:
                g = elems[stack.pop()]
                for s in self.gens:
                    k = index[self.key(s @ g @ s)]
                    if cls[k] < 0:
                        cls[k] = c
                        count += 1
                        stack.append(k)
            sizes.append(count)
        assert sum(sizes) == self.order
        self.reps = self.elems[reps]
        self.sizes = np.array(sizes, dtype=float)
        # Molien pieces on the circle t_m = RADIUS * exp(2 pi i m / POINTS)
        t = RADIUS * np.exp(2j * np.pi * np.arange(POINTS) / POINTS)
        self.t = t
        self.poincare = np.prod([1 - t ** d for d in self.degrees], axis=0)
        ev = np.linalg.eigvals(self.reps)               # classes x rank
        self.dets = np.prod(1 - t[None, None, :] * ev[:, :, None], axis=1)   # classes x points

    def key(self, M: np.ndarray) -> tuple:
        return tuple(np.round(M @ self.v, 7))

    def inner(self, a: np.ndarray, b: np.ndarray) -> float:
        return float((self.sizes * a * b).sum() / self.order)

    def fake_degrees(self, chi: np.ndarray) -> tuple[list[int] | None, float]:
        F = self.poincare * ((self.sizes * chi)[:, None] / self.dets).sum(axis=0) / self.order
        coef = (np.fft.fft(F) / POINTS) / RADIUS ** np.arange(POINTS)
        re = coef.real[: sum(d - 1 for d in self.degrees) + 1]
        err = float(max(np.abs(re - np.round(re)).max(), np.abs(coef.imag).max(), np.abs(coef.real[len(re):]).max()))
        rounded = np.round(re).astype(int)
        if err > FAKE_TOL or (rounded < 0).any():
            return None, err
        return [k for k, c in enumerate(rounded) for _ in range(c)], err


def build_shape(G: Group, construction: str) -> np.ndarray:
    ring = construction.split(":")[1]
    x0 = sum(G.weights[i] for i, ch in enumerate(ring) if ch == "1")
    pts = G.elems @ x0
    _, first = np.unique(np.round(pts, 7), axis=0, return_index=True)
    return pts[np.sort(first)]


def perms(G: Group, X: np.ndarray) -> list[np.ndarray]:
    tree = cKDTree(X)
    out = []
    for w in G.reps:
        dist, idx = tree.query(X @ w.T)
        assert dist.max() < 1e-6
        out.append(idx)
    return out


def analyse(s1: dict, pred: dict, eig1: list[dict], G: Group) -> tuple[dict, list[dict]]:
    t0 = time.time()
    X = build_shape(G, pred["construction"])
    X = X - X.mean(axis=0)
    X /= np.linalg.norm(X, axis=1, keepdims=True)
    n, d = X.shape
    E = edges_of(X)
    A = np.zeros((n, n))
    A[E[:, 0], E[:, 1]] = 1
    A[E[:, 1], E[:, 0]] = 1
    vals, vecs = sl.eigh(np.diag(A.sum(axis=1)) - A)
    H, ldiag, saturated = layers(X, CAP[d])
    energy = np.array([((h.T @ vecs) ** 2).sum(axis=0) for h in H])
    cl = clusters(vals)
    P = perms(G, X)
    nc = len(P)
    chi_perm = np.array([float((p == np.arange(n)).sum()) for p in P])
    per_vec = np.array([(vecs * vecs[p]).sum(axis=0) for p in P])        # classes x eigenvectors
    chi_E = np.array([per_vec[:, a:b].sum(axis=1) for a, b in cl])       # eigenspaces x classes
    chi_H = np.array([[float((h * h[p]).sum()) for p in P] for h in H])  # layers x classes
    # N1
    f1 = [(r["frequency"], r["multiplicity"]) for r in sorted(eig1, key=lambda r: r["rung"])]
    f2 = [(float(vals[a:b].mean()), b - a) for a, b in cl]
    freq_ok = len(f1) == len(f2) and all(abs(x[0] - y[0]) < 1e-8 * max(1, x[0]) and x[1] == y[1] for x, y in zip(f1, f2))
    layers_ok = [x["dim"] for x in ldiag] == list(s1["layer_dims"])
    sum_ok = bool(np.abs(chi_E.sum(axis=0) - chi_perm).max() < 1e-6)
    norms = [G.inner(c, c) for c in chi_E]
    norms_ok = all(abs(x - round(x)) < INT_TOL and round(x) >= 1 for x in norms)
    fake_V, _ = G.fake_degrees(chi_E[1])
    fake_T, _ = G.fake_degrees(chi_E[0])
    sym = pred["aut_r"] > 1
    K = len(H) - 1
    rows = []
    irreps: dict[tuple, dict] = {}
    for idx, (a, b) in enumerate(cl):
        chi = chi_E[idx]
        prof = energy[:, a:b].mean(axis=1)
        cover = float(prof.sum())
        support = [k for k in range(len(prof)) if prof[k] >= ZERO]
        beyond = cover < 1 - ZERO
        norm2 = int(round(norms[idx]))
        row = {"shape": s1["shape"], "rung": idx, "frequency": float(vals[a:b].mean()), "multiplicity": b - a,
               "norm2": norm2, "support": support, "beyond_cap": bool(beyond), "pure": bool(len(support) == 1 and not beyond)}
        if norm2 == 1:
            m = int(round(G.inner(chi, chi_perm)))
            lm = [int(round(G.inner(chi_H[k], chi))) for k in range(len(H))]
            copies = [k for k in range(len(H)) for _ in range(lm[k])]
            fd, err = G.fake_degrees(chi)
            predicted = None if fd is None else [e for e in fd[:m] if e <= K]
            n2 = None if fd is None else (copies == predicted)
            n3 = None if beyond else (set(support) == {k for k in range(len(H)) if lm[k] > 0})
            row.update({"copies_on_corners": m, "copy_layers": copies, "fake_degrees": fd, "fake_error": err,
                        "lowest_fake_degree": None if fd is None else fd[0], "n2": n2, "n3": n3})
            irreps.setdefault(tuple(np.round(chi, 6)), {"dim": b - a, "m": m, "copies": copies, "fake": fd, "n2": n2,
                                                        "rungs": []})["rungs"].append(idx)
        rows.append(row)
    irr_rows = list(irreps.values())
    shape_row = {
        "shape": s1["shape"], "name": s1["name"], "group": G.name, "construction": pred["construction"], "dim": d,
        "corners": n, "classes": nc, "ring_symmetry": sym, "saturated": saturated, "top_layer": K,
        "n1_frequencies": bool(freq_ok), "n1_layers": bool(layers_ok), "n1_sum": sum_ok, "n1_norms": bool(norms_ok),
        "n1_fake_coordinates": fake_V == G.exponents, "n1_fake_trivial": fake_T == [0],
        "eigenspaces": len(rows), "irreducible": sum(r["norm2"] == 1 for r in rows),
        "reducible": [r["rung"] for r in rows if r["norm2"] > 1],
        "irreps_found": len(irr_rows),
        "n2_failures": json.dumps([{k: v for k, v in x.items() if k != "n2"} for x in irr_rows if x["n2"] is False]),
        "n2_undecided": sum(x["n2"] is None for x in irr_rows),
        "n3_failures": [r["rung"] for r in rows if r.get("n3") is False],
        "seconds": round(time.time() - t0, 2),
    }
    return shape_row, rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args()
    pred = {r["shape"]: r for r in json.loads((OUT / "ladder_predicted.json").read_text())["shapes"]}
    s1 = {r["shape"]: r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist()}
    eig1 = defaultdict(list)
    for r in pq.read_table(OUT / "ladder_eigenspaces.parquet", columns=["shape", "rung", "frequency", "multiplicity"]).to_pylist():
        eig1[r["shape"]].append(r)
    groups_meta = {r["group"]: r for r in pq.read_table(ROOT / "data/coxeter/groups.parquet").to_pylist()}
    todo = [sid for sid in sorted(s1, key=lambda s: (s1[s]["dim"], s1[s]["corners"], s))
            if pred[sid]["group_order"] <= MAX_ORDER and (not args.only or sid in set(args.only))]
    cache: dict[str, Group] = {}
    srows, erows = [], []
    t0 = time.time()
    for i, sid in enumerate(todo):
        g = pred[sid]["group"]
        if g not in cache:
            tg = time.time()
            cache[g] = Group(g, groups_meta[g])
            print(f"group {g}: order {cache[g].order}, {len(cache[g].sizes)} classes, {time.time() - tg:.1f}s", flush=True)
        sr, er = analyse(s1[sid], pred[sid], eig1[sid], cache[g])
        srows.append(sr)
        erows.extend(er)
        print(f"[{i + 1}/{len(todo)}] {sid} {g} n={sr['corners']} irreps={sr['irreps_found']} reducible={len(sr['reducible'])} "
              f"N1={sr['n1_frequencies'] and sr['n1_layers'] and sr['n1_sum'] and sr['n1_norms']} "
              f"N2fail={len(json.loads(sr['n2_failures']))} N3fail={len(sr['n3_failures'])} {sr['seconds']}s "
              f"total {time.time() - t0:.0f}s", flush=True)
    if args.no_write:
        for r in erows[:60]:
            print({k: r.get(k) for k in ("shape", "rung", "frequency", "multiplicity", "norm2", "copies_on_corners",
                                         "copy_layers", "fake_degrees", "support", "n2", "n3")})
        return
    checks = judge(srows, erows)
    pq.write_table(pa.Table.from_pylist(srows), OUT / "ladder2_shapes.parquet")
    pq.write_table(pa.Table.from_pylist(erows), OUT / "ladder2_eigenspaces.parquet")
    (OUT / "ladder2_checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps({k: v for k, v in checks.items() if k != "read_not_predicted"}, indent=1))


def judge(srows: list[dict], erows: list[dict]) -> dict:
    n1 = [r["shape"] for r in srows if not (r["n1_frequencies"] and r["n1_layers"] and r["n1_sum"] and r["n1_norms"]
                                            and r["n1_fake_coordinates"] and r["n1_fake_trivial"])]
    plain = [r for r in srows if not r["ring_symmetry"]]
    n2f = [(r["shape"], json.loads(r["n2_failures"])) for r in plain if json.loads(r["n2_failures"])]
    n2u = sum(r["n2_undecided"] for r in plain)
    n3f = [(r["shape"], r["n3_failures"]) for r in plain if r["n3_failures"]]
    plain_ids = {r["shape"] for r in plain}
    irr_plain = [e for e in erows if e["shape"] in plain_ids and e["norm2"] == 1]
    return {
        "N1": {"shapes": len(srows), "failures": n1, "held": not n1},
        "N2": {"shapes": len(plain), "representations_tested": sum(r["irreps_found"] for r in plain) - n2u,
               "undecided (fake degrees not integral)": n2u, "failures": n2f, "held": not n2f and n2u == 0},
        "N3": {"shapes": len(plain), "irreducible_eigenspaces": len(irr_plain),
               "tested": sum(e["n3"] is not None for e in irr_plain), "failures": n3f, "held": not n3f},
        "read_not_predicted": {
            "reducible_eigenspaces": {r["shape"]: r["reducible"] for r in srows if r["reducible"]},
            "ring_symmetric_n2_failures": {r["shape"]: json.loads(r["n2_failures"]) for r in srows
                                           if r["ring_symmetry"] and json.loads(r["n2_failures"])},
            "ring_symmetric_n3_failures": {r["shape"]: r["n3_failures"] for r in srows if r["ring_symmetry"] and r["n3_failures"]},
        },
    }


if __name__ == "__main__":
    main()
