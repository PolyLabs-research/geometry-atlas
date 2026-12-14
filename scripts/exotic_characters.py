"""Type B and Kato's exotic Springer theory, second registration: checks X4' and X5 of docs/symmetry/exotic-predictions-2.md.

For each type-B shape with n <= 6 in stage 2's scope: the corners as all signed permutations of x0 = sum of the ringed
fundamental weights (dual to the unit simple normals) in standard coordinates; stage 1's layers (scripts/ladder_data.py); the
character of each layer at one signed permutation of each signed cycle type, Chevie's class "a.b" meaning positive cycles a and
negative cycles b (fixed by the reflection character: class 111. has trace 3, 2.1 has -1); the decomposition into Chevie's
irreducible characters (data/symmetry/exotic_classes.json); and the comparison with the exotic fibres
(data/symmetry/exotic_springer.json). Writes data/symmetry/exotic_characters.json.
Run: OMP_NUM_THREADS=2 uv run python scripts/exotic_characters.py
"""

from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import blocks, trim  # noqa: E402
from ladder_data import CAP, layers  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def base_corner(construction: str) -> np.ndarray:
    ring = construction.split(":")[1]
    n = len(ring)
    rb = [n + 1 - (i + 1) for i, ch in enumerate(ring) if ch == "1"]          # Bourbaki nodes
    x = np.zeros(n)
    for k in rb:
        if k < n:
            x[:k] += np.sqrt(2.0)                    # omega_k = sqrt2 (e_1 + ... + e_k), alpha_k long
        else:
            x += 0.5                                  # omega_n = (e_1 + ... + e_n) / 2, alpha_n = e_n short
    return x


def orbit(x: np.ndarray) -> np.ndarray:
    n = len(x)
    pts = set()
    for perm in set(itertools.permutations(range(n))):
        y = x[list(perm)]
        for signs in itertools.product((1.0, -1.0), repeat=n):
            pts.add(tuple(np.round(y * np.array(signs), 9)))
    return np.array(sorted(pts))


def class_matrix(name: str, n: int) -> np.ndarray:
    a, b = name.split(".")
    pos = [int(c) for c in a] if a else []
    neg = [int(c) for c in b] if b else []
    M = np.zeros((n, n))
    start = 0
    for length, sign in [(l, 1.0) for l in pos] + [(l, -1.0) for l in neg]:
        idx = list(range(start, start + length))
        for t, i in enumerate(idx):
            j = idx[(t + 1) % length]
            M[j, i] = sign if t == length - 1 else 1.0          # one sign flip on a negative cycle
        start += length
    assert start == n
    return M


def main() -> None:
    t0 = time.time()
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    cl = json.loads((OUT / "exotic_classes.json").read_text())
    s2 = [r for r in pq.read_table(OUT / "ladder2_shapes.parquet").to_pylist() if str(r["construction"]).startswith("B")]
    s4 = {}
    for r in pq.read_table(OUT / "ladder4_shapes.parquet").to_pylist():
        s4.setdefault(r["shape"], r)
    results = []
    for r in sorted(s2, key=lambda r: (r["dim"], r["corners"], r["shape"])):
        g, cons = r["construction"].split(":")[0], r["construction"]
        n = int(g[1:])
        C, E = cl[g], ex[g]
        assert C["charnames"] == E["charnames"]
        x0 = base_corner(cons)
        X = orbit(x0)
        assert len(X) == r["corners"], (cons, len(X), r["corners"])
        Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
        H, _, saturated = layers(Xn, CAP[n])
        tree = cKDTree(X)
        chars = np.zeros((len(H), len(C["classnames"])))
        for c, name in enumerate(C["classnames"]):
            M = class_matrix(name, n)
            dist, p = tree.query(X @ M.T)
            assert dist.max() < 1e-6
            pinv = np.argsort(p)
            for k, Hk in enumerate(H):
                chars[k, c] = float((Hk * Hk[pinv]).sum())
        cent = np.array(C["centralizers"], dtype=float)
        irr = np.array(C["irr"], dtype=float)
        mult = chars @ (irr / cent).T                    # layers x characters
        err = float(np.abs(mult - np.round(mult)).max())
        mult = np.round(mult).astype(int)
        names = C["charnames"]
        top = len(H) - 1
        while top > 0 and not mult[top].any():
            top -= 1
        top_chars = [(j, int(mult[top, j])) for j in range(len(names)) if mult[top, j]]
        xi = names[top_chars[0][0]] if (saturated and len(top_chars) == 1 and top_chars[0][1] == 1) else None
        # comparison with the exotic fibres: every orbit whose graded character agrees on the computed layers
        meas = [[int(mult[k, j]) for k in range(len(H))] for j in range(len(names))]
        agree_orbits = []
        for i in range(len(names)):
            ok = True
            for j in range(len(names)):
                pred = list(E["graded"][i][j]) + [0] * len(H)
                if saturated:
                    if trim(pred) != trim(meas[j]):
                        ok = False
                        break
                elif pred[:len(H)] != meas[j]:
                    ok = False
                    break
            if ok:
                agree_orbits.append(names[i])
        sizes, zero = blocks(cons)
        rule = ("." + "".join(str(s) for s in sorted(sizes, reverse=True))) if zero == 0 else None
        results.append({"shape": r["shape"], "construction": cons, "corners": len(X), "saturated": bool(saturated),
                        "layers": len(H), "rounding": err, "top_layer": top, "top_characters": [(names[j], m) for j, m in top_chars],
                        "xi": xi, "agreeing_orbits": agree_orbits, "xi_agrees": xi in agree_orbits if xi else None,
                        "blocks": sizes, "zero_block": zero, "rule_orbit": rule,
                        "rule_holds": (rule in agree_orbits) if rule else None})
        print(f"{r['shape']} {cons:12s} n={len(X):5d} sat={saturated} top={top_chars} agree={agree_orbits} rule={rule} "
              f"err={err:.1e} [{time.time() - t0:.0f}s]", flush=True)
    sat = [e for e in results if e["saturated"]]
    uns = [e for e in results if not e["saturated"]]
    checks = {
        "X4prime": {"held": all(e["xi"] and e["xi_agrees"] for e in sat) and all(e["agreeing_orbits"] for e in uns),
                    "saturated": len(sat), "single_top": sum(bool(e["xi"]) for e in sat), "xi_agrees": sum(bool(e["xi_agrees"]) for e in sat),
                    "unsaturated": len(uns), "unsaturated_with_agreeing_orbit": sum(bool(e["agreeing_orbits"]) for e in uns),
                    "failures": [(e["shape"], e["construction"], e["top_characters"], e["agreeing_orbits"]) for e in results
                                 if (e["saturated"] and not (e["xi"] and e["xi_agrees"])) or (not e["saturated"] and not e["agreeing_orbits"])],
                    "worst_rounding": max(e["rounding"] for e in results)},
        "X5": {"held": all(e["rule_holds"] for e in results if e["rule_orbit"]),
               "scope": sum(1 for e in results if e["rule_orbit"]),
               "failures": [(e["shape"], e["construction"], e["rule_orbit"], e["agreeing_orbits"]) for e in results
                            if e["rule_orbit"] and not e["rule_holds"]]},
        "seconds": round(time.time() - t0)}
    for k in ("X4prime", "X5"):
        print(k, "HELD" if checks[k]["held"] else "FAILED", json.dumps({a: b for a, b in checks[k].items() if a != "held"}, default=str)[:1500])
    (OUT / "exotic_characters.json").write_text(json.dumps({"checks": checks, "shapes": results}, indent=1, default=str))


if __name__ == "__main__":
    main()
