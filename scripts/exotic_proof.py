"""Type B exotic Springer, proof attempt: checks C1-C3 of docs/symmetry/exotic-proof-predictions.md.

T1's formula: for blocks nu (no zero block), the graded character of the corners is H~_nu[X + qY; q^2], i.e. the character
(alpha; beta) occurs with graded multiplicity q^{|beta|} sum_lambda c^lambda_{alpha beta} K~_{lambda nu}(q^2) (cocharge
Kostka-Foulkes by the charge rule of scripts/ladder3_data.py; Littlewood-Richardson coefficients from S_m character tables).
  C1: T1 against the corners of the z = 0 type-B catalogue shapes with n <= 6 (layers decomposed as in exotic_characters.py).
  C2: T1 against the exotic Lusztig-Shoji rows (empty; nu) for every nu |- n, n = 3..10 (data/symmetry/exotic_rows.json).
  C3: T2's layer dimensions, dim(R_X)_d = sum_k C(n,k) dim(R_{Y_[k]})_{(d-k)/2}, against stage 1 for z > 0 shapes, n <= 5.
Writes data/symmetry/exotic_proof.json.
Run: OMP_NUM_THREADS=2 uv run python scripts/exotic_proof.py
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_characters import base_corner, class_matrix, orbit  # noqa: E402
from exotic_compare import blocks, trim  # noqa: E402
from ladder3_data import character, cocharge_kf, partitions, z  # noqa: E402
from ladder_data import CAP, layers  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


@lru_cache(maxsize=None)
def char_table(m: int) -> tuple[list[tuple[int, ...]], dict]:
    parts = partitions(m)
    return parts, {(lam, rho): character(lam, rho) for lam in parts for rho in parts}


@lru_cache(maxsize=None)
def lr(lam: tuple[int, ...], alpha: tuple[int, ...], beta: tuple[int, ...]) -> int:
    """c^lam_{alpha beta} = <Res chi^lam, chi^alpha x chi^beta> over S_a x S_b."""
    a, b = sum(alpha), sum(beta)
    if a + b != sum(lam):
        return 0
    pa, ta = char_table(a)
    pb, tb = char_table(b)
    tot = 0.0
    for rho in pa:
        for sig in pb:
            cyc = tuple(sorted(rho + sig, reverse=True))
            tot += character(lam, cyc) * ta[(alpha, rho)] * tb[(beta, sig)] / (z(rho) * z(sig))
    r = round(tot)
    assert abs(tot - r) < 1e-6
    return r


@lru_cache(maxsize=None)
def kf2(lam: tuple[int, ...], nu: tuple[int, ...]) -> tuple[int, ...]:
    """K~_{lam nu}(q^2) as coefficients by degree."""
    c = cocharge_kf(lam, nu)
    out = [0] * (2 * len(c) - 1 if c else 0)
    for d, x in enumerate(c):
        out[2 * d] = x
    return tuple(out)


def t1(nu: tuple[int, ...], alpha: tuple[int, ...], beta: tuple[int, ...]) -> list[int]:
    """T1's graded multiplicity of (alpha; beta) in H~_nu[X + qY; q^2]."""
    n = sum(nu)
    acc = []
    for lam in partitions(n):
        c = lr(lam, alpha, beta)
        if not c:
            continue
        poly = kf2(lam, nu)
        for d, x in enumerate(poly):
            if x:
                dd = d + sum(beta)
                while len(acc) <= dd:
                    acc.append(0)
                acc[dd] += c * x
    return acc


def name_of(p) -> str:
    return "".join(map(str, p[0])) + "." + "".join(map(str, p[1]))


def main() -> None:
    t0 = time.time()
    rows = json.loads((OUT / "exotic_rows.json").read_text())
    checks = {}
    # ---- C2: the identity, every nu |- n, n = 3..10 ----
    c2, mism = [], []
    for g, d in sorted(rows.items(), key=lambda kv: int(kv[0][1:])):
        n = int(g[1:])
        params = [(tuple(p[0]), tuple(p[1])) for p in d["params"]]
        for key, row in d["rows"].items():
            nu = tuple(int(x) for x in key.split(",")) if key else ()
            bad = []
            for j, (alpha, beta) in enumerate(params):
                if trim(row[j]) != trim(t1(nu, alpha, beta)):
                    bad.append((name_of((alpha, beta)), trim(row[j]), trim(t1(nu, alpha, beta))))
            c2.append({"group": g, "nu": list(nu), "agree": not bad})
            if bad:
                mism.append({"group": g, "nu": list(nu), "first": bad[:3]})
        print(f"C2 {g}: {sum(1 for e in c2 if e['group'] == g)} rows checked, "
              f"{sum(1 for e in c2 if e['group'] == g and not e['agree'])} disagree [{time.time() - t0:.0f}s]", flush=True)
    checks["C2"] = {"held": bool(c2) and all(e["agree"] for e in c2) and sorted({e["group"] for e in c2}, key=lambda s: int(s[1:])) ==
                    [f"B{n}" for n in range(3, 11)],
                    "rows": len(c2), "groups": sorted({e["group"] for e in c2}, key=lambda s: int(s[1:])), "mismatches": mism[:10]}
    # ---- C1: T1 against the polytopes (z = 0, n <= 6) ----
    cl = json.loads((OUT / "exotic_classes.json").read_text())
    s2 = [r for r in pq.read_table(OUT / "ladder2_shapes.parquet").to_pylist() if str(r["construction"]).startswith("B")]
    c1 = []
    for r in sorted(s2, key=lambda r: (r["dim"], r["corners"], r["shape"])):
        cons = r["construction"]
        sizes, zero = blocks(cons)
        if zero:
            continue
        g = cons.split(":")[0]
        n = int(g[1:])
        C = cl[g]
        X = orbit(base_corner(cons))
        Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
        H, _, saturated = layers(Xn, CAP[n])
        tree = cKDTree(X)
        chars = np.zeros((len(H), len(C["classnames"])))
        for c, name in enumerate(C["classnames"]):
            dist, p = tree.query(X @ class_matrix(name, n).T)
            pinv = np.argsort(p)
            for k, Hk in enumerate(H):
                chars[k, c] = float((Hk * Hk[pinv]).sum())
        mult = np.round(chars @ (np.array(C["irr"], float) / np.array(C["centralizers"], float)).T).astype(int)
        nu = tuple(sorted(sizes, reverse=True))
        ok = True
        for j, nm in enumerate(C["charnames"]):
            a, b = nm.split(".")
            alpha, beta = tuple(int(x) for x in a), tuple(int(x) for x in b)
            pred = t1(nu, alpha, beta) + [0] * len(H)
            meas = [int(mult[k, j]) for k in range(len(H))]
            if (trim(pred) != trim(meas)) if saturated else (pred[:len(H)] != meas):
                ok = False
        c1.append({"shape": r["shape"], "construction": cons, "nu": list(nu), "saturated": bool(saturated), "agree": ok})
    checks["C1"] = {"held": bool(c1) and all(e["agree"] for e in c1), "shapes": len(c1),
                    "failures": [(e["shape"], e["construction"]) for e in c1 if not e["agree"]]}
    print(f"C1: {len(c1)} shapes, {sum(not e['agree'] for e in c1)} disagree [{time.time() - t0:.0f}s]", flush=True)
    # ---- C3: T2's layer dimensions (z > 0, n <= 5) ----
    s1 = {r["shape"]: r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist()}
    c3 = []
    for r in sorted(s2, key=lambda r: (r["dim"], r["corners"], r["shape"])):
        cons = r["construction"]
        sizes, zero = blocks(cons)
        g = cons.split(":")[0]
        n = int(g[1:])
        if not zero or n > 5:
            continue
        x0 = base_corner(cons)
        Y = np.array(sorted(set(itertools.permutations(np.round(x0 ** 2, 9)))))
        dims = {}
        for k in range(n + 1):
            Yk = Y[(Y[:, :k] != 0).all(axis=1)] if k else Y
            if len(Yk) == 0:
                continue
            Hk, _, sat = layers(Yk / np.abs(Yk).max(), 40)
            assert sat
            for e, Hm in enumerate(Hk):
                d = k + 2 * e
                dims[d] = dims.get(d, 0) + math.comb(n, k) * Hm.shape[1]
        pred = [dims.get(d, 0) for d in range(max(dims) + 1)]
        meas = list(s1[r["shape"]]["layer_dims"])
        sat1 = bool(s1[r["shape"]]["saturated"])
        ok = trim(pred) == trim(meas) if sat1 else pred[:len(meas)] == meas
        c3.append({"shape": r["shape"], "construction": cons, "predicted": pred, "measured": meas, "saturated": sat1, "agree": ok})
    checks["C3"] = {"held": bool(c3) and all(e["agree"] for e in c3), "shapes": len(c3),
                    "failures": [(e["shape"], e["construction"], e["predicted"], e["measured"]) for e in c3 if not e["agree"]]}
    print(f"C3: {len(c3)} shapes, {sum(not e['agree'] for e in c3)} disagree [{time.time() - t0:.0f}s]", flush=True)
    checks["seconds"] = round(time.time() - t0)
    for k in ("C1", "C2", "C3"):
        print(k, "HELD" if checks[k]["held"] else "FAILED", json.dumps({a: b for a, b in checks[k].items() if a != "held"}, default=str)[:1200])
    (OUT / "exotic_proof.json").write_text(json.dumps({"checks": checks, "C1": c1, "C2": c2, "C3": c3}, indent=1, default=str))


if __name__ == "__main__":
    main()
