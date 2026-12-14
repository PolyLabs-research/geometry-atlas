"""The ladder, stage 3: checks K1-K2 of docs/symmetry/ladder3-predictions.md (type A, Garsia-Procesi).

For every type-A catalogue shape (A3-A8): the corners as the distinct permutations of x0 (x0_j = #{ringed i >= j}), projected to
the sum-zero hyperplane and scaled to the unit sphere; layers by stage 1's code; the character of every layer at one permutation
per cycle type; multiplicities of every irreducible lambda of S_n by the Murnaghan-Nakayama character table. Predicted: the
coefficients of the cocharge Kostka-Foulkes polynomials K~_{lambda mu}(q) = q^{n(mu)} K_{lambda mu}(1/q), with K by charge on
semistandard tableaux (Lascoux-Schutzenberger). Control: Molien fake degrees against K~_{lambda,(1^n)}.
Writes data/symmetry/ladder3_shapes.parquet, ladder3_layers.parquet and ladder3_checks.json. Single process.
Run: OMP_NUM_THREADS=2 uv run python scripts/ladder3_data.py            (all 155 shapes)
     OMP_NUM_THREADS=2 uv run python scripts/ladder3_data.py --only 6d-0046 --no-write
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ladder_data import CAP, layers  # noqa: E402  (same machinery as stage 1)

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
INT_TOL = 1e-6


# ---------- partitions, characters ----------

def partitions(n: int, maxpart: int | None = None) -> list[tuple[int, ...]]:
    maxpart = n if maxpart is None else maxpart
    if n == 0:
        return [()]
    out = []
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            out.append((k,) + rest)
    return out


def z(nu: tuple[int, ...]) -> int:
    c = Counter(nu)
    return math.prod(i ** m * math.factorial(m) for i, m in c.items())


@lru_cache(maxsize=None)
def mn(beta: frozenset, cycles: tuple[int, ...]) -> int:
    """Murnaghan-Nakayama on a beta-set: chi^lambda(nu)."""
    if not cycles:
        return 1
    r, rest = cycles[0], cycles[1:]
    total = 0
    for b in beta:
        if b - r >= 0 and (b - r) not in beta:
            sign = (-1) ** sum(1 for c in beta if b - r < c < b)
            total += sign * mn(frozenset(beta - {b} | {b - r}), rest)
    return total


def character(lam: tuple[int, ...], nu: tuple[int, ...]) -> int:
    l = len(lam)
    beta = frozenset(lam[i] + (l - 1 - i) for i in range(l))
    return mn(beta, tuple(nu))


# ---------- Kostka-Foulkes by charge ----------

def horizontal_strips(outer_max: tuple[int, ...], inner: tuple[int, ...], size: int):
    """Partitions nu with inner <= nu <= outer_max (componentwise), nu/inner a horizontal strip of the given size."""
    L = len(outer_max)
    inner = tuple(inner) + (0,) * (L - len(inner))
    def rec(i, remaining, acc):
        if i == L:
            if remaining == 0:
                yield tuple(acc)
            return
        hi = outer_max[i] if i == 0 else min(outer_max[i], inner[i - 1])   # strip: nu_i <= inner_{i-1}
        if i > 0:
            hi = min(hi, acc[i - 1])
        for v in range(inner[i], hi + 1):
            if v - inner[i] <= remaining:
                yield from rec(i + 1, remaining - (v - inner[i]), acc + [v])
    yield from rec(0, size, [])


def ssyt(lam: tuple[int, ...], mu: tuple[int, ...]) -> list[list[list[int]]]:
    """Semistandard tableaux of shape lam and content mu, as lists of rows."""
    L = len(lam)
    out = []
    def rec(i, inner, rows):
        if i == len(mu):
            if tuple(inner) == tuple(lam):
                out.append([list(r) for r in rows])
            return
        for nu in horizontal_strips(lam, inner, mu[i]):
            new_rows = [r + [i + 1] * (nu[j] - (inner[j] if j < len(inner) else 0)) for j, r in enumerate(rows)]
            rec(i + 1, list(nu), new_rows)
    rec(0, [0] * L, [[] for _ in range(L)])
    return out


def charge_standard(word: list[int]) -> int:
    pos = {a: i for i, a in enumerate(word)}
    idx, total = 0, 0
    for r in range(2, len(word) + 1):
        if pos[r] > pos[r - 1]:
            idx += 1
        total += idx
    return total


def charge(word: list[int]) -> int:
    letters = list(enumerate(word))
    total = 0
    while letters:
        top = max(a for _, a in letters)
        n = len(letters)
        # rightmost 1
        start = max(k for k in range(n) if letters[k][1] == 1)
        chosen = [start]
        k = start
        for r in range(2, top + 1):
            for step in range(1, n + 1):
                j = (k - step) % n
                if letters[j][1] == r:
                    chosen.append(j)
                    k = j
                    break
        sub = sorted(chosen)
        sw = [letters[j][1] for j in sub]
        total += charge_standard(sw)
        letters = [letters[j] for j in range(n) if j not in set(chosen)]
    return total


def reading_word(T: list[list[int]]) -> list[int]:
    return [a for row in reversed([r for r in T if r]) for a in row]


def n_of(mu: tuple[int, ...]) -> int:
    return sum(i * m for i, m in enumerate(mu))


@lru_cache(maxsize=None)
def cocharge_kf(lam: tuple[int, ...], mu: tuple[int, ...]) -> tuple[int, ...]:
    """Coefficients of K~_{lam mu}(q) = q^{n(mu)} K_{lam mu}(1/q), as a tuple indexed by degree."""
    nm = n_of(mu)
    coef = [0] * (nm + 1)
    for T in ssyt(lam, mu):
        c = charge(reading_word(T))
        coef[nm - c] += 1
    return tuple(coef)


# ---------- Molien fake degrees for S_n (control) ----------

def molien_fake(lam: tuple[int, ...], n: int, classes: list[tuple[int, ...]], sizes: list[int]) -> list[int] | None:
    P, R = 256, 0.95
    t = R * np.exp(2j * np.pi * np.arange(P) / P)
    poinc = np.prod([1 - t ** d for d in range(2, n + 1)], axis=0)
    acc = np.zeros(P, dtype=complex)
    for nu, sz in zip(classes, sizes):
        det = np.prod([1 - t ** c for c in nu], axis=0) / (1 - t)      # det(1 - t w) on the reflection representation
        acc += sz * character(lam, nu) / det
    F = poinc * acc / math.factorial(n)
    coef = (np.fft.fft(F) / P) / R ** np.arange(P)
    N = n * (n - 1) // 2
    re = coef.real[: N + 1]
    if np.abs(re - np.round(re)).max() > 1e-4 or np.abs(coef.imag).max() > 1e-4:
        return None
    return [int(x) for x in np.round(re)]


# ---------- the shapes ----------

def corners(n: int, ring: str) -> np.ndarray:
    R = [i + 1 for i, ch in enumerate(ring) if ch == "1"]
    x0 = tuple(sum(1 for i in R if i >= j) for j in range(1, n + 1))
    return np.array(sorted(set(itertools.permutations(x0)), reverse=True), dtype=float)


def block_partition(n: int, ring: str) -> tuple[int, ...]:
    R = [i + 1 for i, ch in enumerate(ring) if ch == "1"]
    cuts = [0] + R + [n]
    return tuple(sorted((b - a for a, b in zip(cuts, cuts[1:]) if b > a), reverse=True))


def perm_of_cycle_type(nu: tuple[int, ...]) -> list[int]:
    p, start = [], 0
    for c in nu:
        p += [start + (k + 1) % c for k in range(c)]
        start += c
    return p                                  # p[j] = image of position j


def analyse(s1: dict, construction: str) -> tuple[dict, list[dict]]:
    t0 = time.time()
    group, ring = construction.split(":")
    n = int(group[1:]) + 1
    mu = block_partition(n, ring)
    Xn = corners(n, ring)
    N = len(Xn)
    index = {tuple(r): i for i, r in enumerate(Xn.astype(int))}
    Xc = Xn - Xn.mean(axis=0)
    B = np.linalg.qr(np.vstack([np.ones(n), np.eye(n)[: n - 1]]).T)[0][:, 1:]   # orthonormal basis of sum-zero
    Y = Xc @ B
    Y /= np.linalg.norm(Y, axis=1, keepdims=True)
    H, ldiag, saturated = layers(Y, CAP[n - 1])
    K = len(H) - 1
    classes = partitions(n)
    sizes = [math.factorial(n) // z(nu) for nu in classes]
    lams = partitions(n)
    chi = np.array([[character(lam, nu) for nu in classes] for lam in lams], dtype=float)
    mult = np.zeros((len(lams), len(H)))
    for c, nu in enumerate(classes):
        p = perm_of_cycle_type(nu)
        img = Xn.astype(int)[:, np.argsort(p)]          # coordinates permuted: (w x)_{p[j]} = x_j
        perm = np.array([index[tuple(r)] for r in img])
        for k, h in enumerate(H):
            tr = float((h * h[perm]).sum())
            mult[:, k] += sizes[c] * tr * chi[:, c]
    mult /= math.factorial(n)
    int_err = float(np.abs(mult - np.round(mult)).max())
    mult = np.round(mult).astype(int)
    rows, mismatches = [], []
    for li, lam in enumerate(lams):
        pred = cocharge_kf(lam, mu)
        pred_cut = [pred[k] if k < len(pred) else 0 for k in range(K + 1)]
        obs = [int(mult[li, k]) for k in range(K + 1)]
        beyond = sum(pred[K + 1:]) if len(pred) > K + 1 else 0
        ok = obs == pred_cut
        if not ok:
            mismatches.append({"lambda": list(lam), "observed": obs, "predicted": list(pred)})
        if sum(pred) or sum(obs):
            rows.append({"shape": s1["shape"], "lambda": list(lam), "dim": int(chi[li, classes.index((1,) * n)]),
                         "kostka": int(sum(pred)),
                         "observed_by_layer": obs, "predicted_by_layer": list(pred), "beyond_top_layer": int(beyond),
                         "match": ok})
    kostka_ok = (not saturated) or all(r["kostka"] == sum(r["observed_by_layer"]) for r in rows)
    shape_row = {"shape": s1["shape"], "name": s1["name"], "construction": construction, "n": n, "mu": list(mu),
                 "corners": N, "corners_match": N == s1["corners"], "saturated": saturated, "top_layer": K,
                 "layer_dims": [x["dim"] for x in ldiag], "layers_match_stage1": [x["dim"] for x in ldiag] == list(s1["layer_dims"]),
                 "kostka_totals_ok": kostka_ok, "integer_error": int_err, "lambdas_present": len(rows),
                 "mismatches": json.dumps(mismatches), "seconds": round(time.time() - t0, 2)}
    return shape_row, rows


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args()
    pred = {r["shape"]: r for r in json.loads((OUT / "ladder_predicted.json").read_text())["shapes"]}
    s1 = {r["shape"]: r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist()}
    todo = [sid for sid in sorted(s1, key=lambda s: (s1[s]["dim"], s1[s]["corners"], s))
            if pred[sid]["group"].startswith("A") and (not args.only or sid in set(args.only))]
    # K1(a): Molien fake degrees against K~_{lambda,(1^n)}
    k1a = {}
    for n in range(4, 10):
        classes = partitions(n)
        sizes = [math.factorial(n) // z(nu) for nu in classes]
        bad = []
        for lam in partitions(n):
            f = molien_fake(lam, n, classes, sizes)
            kf = list(cocharge_kf(lam, (1,) * n))
            kf += [0] * (len(f) - len(kf)) if f is not None and len(f) > len(kf) else []
            if f is None or f[: len(kf)] != kf or any(f[len(kf):]):
                bad.append(list(lam))
        k1a[n] = bad
        print(f"K1(a) n={n}: {len(partitions(n))} representations, mismatches {bad}", flush=True)
    srows, lrows = [], []
    t0 = time.time()
    for i, sid in enumerate(todo):
        sr, lr = analyse(s1[sid], pred[sid]["construction"])
        srows.append(sr)
        lrows.extend(lr)
        print(f"[{i + 1}/{len(todo)}] {sid} {sr['construction']} mu={sr['mu']} n={sr['corners']} "
              f"layers_ok={sr['layers_match_stage1']} kostka_ok={sr['kostka_totals_ok']} "
              f"mismatches={len(json.loads(sr['mismatches']))} {sr['seconds']}s total {time.time() - t0:.0f}s", flush=True)
    if args.no_write:
        for r in lrows[:40]:
            print(r)
        return
    checks = judge(srows, lrows, k1a)
    pq.write_table(pa.Table.from_pylist(srows), OUT / "ladder3_shapes.parquet")
    pq.write_table(pa.Table.from_pylist(lrows), OUT / "ladder3_layers.parquet")
    (OUT / "ladder3_checks.json").write_text(json.dumps(checks, indent=1))
    print(json.dumps(checks, indent=1)[:3000])


def judge(srows: list[dict], lrows: list[dict], k1a: dict) -> dict:
    k1 = {"a_fake_degree_mismatches": {str(k): v for k, v in k1a.items() if v},
          "b_kostka_failures": [r["shape"] for r in srows if not r["kostka_totals_ok"]],
          "c_layer_or_corner_failures": [r["shape"] for r in srows if not (r["layers_match_stage1"] and r["corners_match"])],
          "worst_integer_error": max(r["integer_error"] for r in srows)}
    k1["held"] = not k1["a_fake_degree_mismatches"] and not k1["b_kostka_failures"] and not k1["c_layer_or_corner_failures"] \
        and k1["worst_integer_error"] < INT_TOL
    fails = [(r["shape"], json.loads(r["mismatches"])) for r in srows if json.loads(r["mismatches"])]
    k2 = {"shapes": len(srows), "shape_lambda_pairs": len(lrows), "failures": fails, "held": not fails}
    return {"K1": k1, "K2": k2}


if __name__ == "__main__":
    main()
