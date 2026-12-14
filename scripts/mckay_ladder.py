"""The ladder, stage 2, proved part: the whole ladder of the 16-cell, 24-cell and 600-cell, and the 288-cell's weights.

The corners of these polytopes are the binary groups Q8, 2T and 2I (and 2O for the 288-cell) as unit quaternions. Their edge
graphs are Cayley graphs whose generators S (the nearest elements to 1) are unions of conjugacy classes. So each eigenspace of
the adjacency matrix is a Peter-Weyl block rho (x) rho*, of dimension (dim rho)^2, with eigenvalue sum_{s in S} chi_rho(s)/dim rho.
This script builds each group, its character table (Burnside's method: common eigenvectors of the class-sum structure
constants), the McKay graph (tensoring with the natural 2-dimensional representation), and the first degree k at which rho
occurs in Sym^k. It checks the formula against the graph's numerical spectrum, the degree against the McKay distance and
against stage 1's measured polynomial degrees, and whether frequency rises with McKay distance. For 2O (the 288-cell, two
kinds of edges) it finds the weight ratios where lambda_2 is the coordinate block and where the whole ladder is in order.
Writes data/symmetry/mckay_ladder.json.
Run: uv run python scripts/mckay_ladder.py
"""

from __future__ import annotations

import itertools
import json
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

ROOT = Path(__file__).resolve().parent.parent
PHI = (1 + 5 ** 0.5) / 2


def qmul(p: np.ndarray, q: np.ndarray) -> np.ndarray:
    a, b, c, d = p
    e, f, g, h = q
    return np.array([a * e - b * f - c * g - d * h, a * f + b * e + c * h - d * g,
                     a * g - b * h + c * e + d * f, a * h + b * g - c * f + d * e])


def signs(v):
    idx = [i for i, x in enumerate(v) if x != 0]
    for s in itertools.product([1, -1], repeat=len(idx)):
        w = list(v)
        for i, si in zip(idx, s):
            w[i] *= si
        yield tuple(w)


def perms(v, even=False):
    for p in itertools.permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        if not even or inv % 2 == 0:
            yield tuple(v[i] for i in p)


def elements(name: str) -> np.ndarray:
    pts = set()
    def add(it):
        for v in it:
            for w in signs(v):
                pts.add(tuple(np.round(w, 12)))
    add(perms((1, 0, 0, 0)))
    if name in ("2T", "2O", "2I"):
        add([(0.5, 0.5, 0.5, 0.5)])
    if name == "2O":
        add(perms((2 ** -0.5, 2 ** -0.5, 0, 0)))
    if name == "2I":
        add(perms((PHI / 2, 0.5, 1 / (2 * PHI), 0), even=True))
    return np.array(sorted(pts))


class BinaryGroup:
    def __init__(self, name: str):
        self.name = name
        G = elements(name)
        self.G, n = G, len(G)
        key = {tuple(np.round(g, 9)): i for i, g in enumerate(G)}
        self.table = np.array([[key[tuple(np.round(qmul(G[i], G[j]), 9))] for j in range(n)] for i in range(n)])
        self.inv = np.array([key[tuple(np.round(G[i] * [1, -1, -1, -1], 9))] for i in range(n)])
        cls = -np.ones(n, dtype=int)
        reps = []
        for i in range(n):
            if cls[i] < 0:
                members = {self.table[self.table[x, i], self.inv[x]] for x in range(n)}
                for m in members:
                    cls[m] = len(reps)
                reps.append(i)
        self.cls, self.reps = cls, reps
        self.sizes = np.bincount(cls)
        k = len(reps)
        # structure constants a[i][j][l] = #{(x, y) in C_i x C_j : x y = rep_l}
        a = np.zeros((k, k, k))
        for x in range(n):
            for y in range(n):
                z = self.table[x, y]
                if z == reps[cls[z]]:
                    a[cls[x], cls[y], cls[z]] += 1
        rng = np.random.default_rng(1)
        A = np.tensordot(rng.standard_normal(k), a, axes=1)         # (j, l): sum_i r_i a[i][j][l]
        vals, vecs = np.linalg.eig(A)
        chars = []
        e = cls[[i for i in range(n) if np.allclose(G[i], [1, 0, 0, 0])][0]]
        for v in vecs.T:
            w = v / v[e]                                               # central character, omega(1) = 1
            dim = np.sqrt(n / np.sum(np.abs(w) ** 2 / self.sizes))
            chars.append(w * dim / self.sizes)
        self.chars = np.array(chars)                                   # irreps x classes
        self.dims = np.round(self.chars[:, e].real).astype(int)
        self.e = e
        assert int((self.dims ** 2).sum()) == n
        orth = self.inner_matrix(self.chars, self.chars)
        assert np.allclose(orth, np.eye(k), atol=1e-9), "characters not orthonormal"
        self.re = G[[r for r in reps], 0]                              # real part of each class
        self.nat = 2 * self.re                                         # natural 2-dim character: 2 Re(g)

    def inner_matrix(self, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
        return (X * self.sizes) @ Y.conj().T / len(self.G)

    def sym_char(self, k: int) -> np.ndarray:
        th = np.arccos(np.clip(self.re, -1, 1))
        out = np.empty(len(th))
        for c, t in enumerate(th):
            if abs(t) < 1e-9:
                out[c] = k + 1                                     # g = 1
            elif abs(t - np.pi) < 1e-9:
                out[c] = (-1) ** k * (k + 1)                       # g = -1
            else:
                out[c] = np.sin((k + 1) * t) / np.sin(t)
        return out

    def mckay(self) -> tuple[np.ndarray, list[int], list[int]]:
        k = len(self.dims)
        adj = np.round(self.inner_matrix(self.chars * self.nat, self.chars).real).astype(int)
        triv = int(np.argmin(np.abs(self.chars - 1).sum(axis=1)))
        dist = [-1] * k
        dist[triv] = 0
        frontier = [triv]
        while frontier:
            nxt = []
            for u in frontier:
                for v in range(k):
                    if adj[u, v] and dist[v] < 0:
                        dist[v] = dist[u] + 1
                        nxt.append(v)
            frontier = nxt
        first = []
        for r in range(k):
            deg = 0
            while abs(self.inner_matrix(self.sym_char(deg)[None, :], self.chars[r:r + 1])[0, 0]) < 0.5:
                deg += 1
            first.append(deg)
        return adj, dist, first

    def classes_with_real_part(self, re: float) -> list[int]:
        return [c for c in range(len(self.reps)) if abs(self.re[c] - re) < 1e-9]


def block_eigenvalues(B: BinaryGroup, weights: dict[float, float]) -> np.ndarray:
    """Adjacency eigenvalue of each Peter-Weyl block for edges to the classes with the given real parts, weighted."""
    total = np.zeros(len(B.dims), dtype=complex)
    for re, w in weights.items():
        for c in B.classes_with_real_part(re):
            total += w * B.sizes[c] * B.chars[:, c]
    return (total / B.dims).real


def direct_spectrum(B: BinaryGroup, weights: dict[float, float]) -> np.ndarray:
    n = len(B.G)
    A = np.zeros((n, n))
    for re, w in weights.items():
        for x in range(n):
            for y in range(n):
                if abs(B.G[B.table[B.inv[x], y], 0] - re) < 1e-9:
                    A[x, y] = w
    return np.sort(np.linalg.eigvalsh(A))


def main() -> None:
    stage1 = {r["shape"]: r for r in pq.read_table(ROOT / "data/symmetry/ladder_shapes.parquet").to_pylist()}
    catalogue = {"Q8": "4d-0002", "2T": "4d-0007", "2I": "4d-0020"}       # 16-cell, 24-cell, 600-cell
    nearest = {"Q8": {0.0: 1.0}, "2T": {0.5: 1.0}, "2I": {PHI / 2: 1.0}, "2O": {2 ** -0.5: 1.0, 0.5: 1.0}}
    out = {}
    for name in ["Q8", "2T", "2O", "2I"]:
        B = BinaryGroup(name)
        adj, dist, first = B.mckay()
        S = nearest[name]
        degree = int(sum(B.sizes[c] for re in S for c in B.classes_with_real_part(re)))
        lam = block_eigenvalues(B, S)
        formula = np.sort(np.repeat(lam, B.dims ** 2))
        direct = direct_spectrum(B, S)
        freq = degree * 1.0 - lam
        order = sorted(range(len(lam)), key=lambda r: (freq[r], dist[r]))
        rises = all(dist[order[i]] <= dist[order[i + 1]] for i in range(len(order) - 1))
        entry = {
            "order": len(B.G), "classes": len(B.reps), "degree": degree,
            "irreps": [{"dim": int(B.dims[r]), "mckay_distance": dist[r], "first_sym_degree": first[r],
                        "adjacency_eigenvalue": float(lam[r]), "laplacian_frequency": float(freq[r]),
                        "multiplicity": int(B.dims[r] ** 2)} for r in order],
            "formula_matches_spectrum": bool(np.abs(formula - direct).max() < 1e-9),
            "first_degree_equals_mckay_distance": first == dist,
            "frequency_rises_with_mckay_distance": rises,
        }
        if name in catalogue:
            s1 = stage1[catalogue[name]]
            entry["stage1_shape"] = catalogue[name]
            entry["stage1_degree_sequence"] = s1["degree_sequence"]
            levels = sorted(set(np.round(freq, 9)))
            per_level = [max(first[r] for r in range(len(freq)) if round(freq[r], 9) == f) for f in levels]
            entry["degree_per_frequency"] = per_level
            entry["matches_stage1_degrees"] = per_level == list(s1["degree_sequence"])
        if name == "2O":
            # weight r on the 6 edges of real part 1/sqrt2 (order-8 neighbours), 1 on the 8 of real part 1/2
            a = block_eigenvalues(B, {2 ** -0.5: 1.0})
            b = block_eigenvalues(B, {0.5: 1.0})
            # frequency of block rho: f_rho(r) = (6 r + 8) - (r a_rho + b_rho)
            def interval(pairs):
                lo, hi = 0.0, np.inf
                for p, q in pairs:                       # require f_p(r) <= f_q(r)
                    ca, cb = (6 - a[p]) - (6 - a[q]), (8 - b[p]) - (8 - b[q])   # f_p - f_q = ca r + cb <= 0
                    if abs(ca) < 1e-12:
                        if cb > 1e-12:
                            return None
                    elif ca > 0:
                        hi = min(hi, -cb / ca)
                    else:
                        lo = max(lo, -cb / ca)
                return (lo, hi) if lo <= hi else None
            triv = dist.index(0)
            nat = [r for r in range(len(dist)) if dist[r] == 1][0]
            geo = interval([(nat, q) for q in range(len(dist)) if q not in (triv, nat)])
            ladder = interval([(p, q) for p in range(len(dist)) for q in range(len(dist)) if dist[p] < dist[q]])
            entry["weights"] = {
                "lambda2_is_coordinates_for_ratio_in": geo,
                "lambda2_threshold_closed_form": "(4 - 2 sqrt2)/3",
                "lambda2_threshold_value": (4 - 2 * 2 ** 0.5) / 3,
                "whole_ladder_in_mckay_order_for_ratio_in": ladder,
            }
        out[name] = entry
        print(name, json.dumps({k: v for k, v in entry.items() if k != "irreps"}))
        for ir in entry["irreps"]:
            print("   ", ir)
    (ROOT / "data/symmetry/mckay_ladder.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()
