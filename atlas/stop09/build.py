"""Stop 9 build: Witt groups, K1 and K2 of finite fields, representation rings, Bott periodicity from
Clifford modules, class groups.

  uv run python -m atlas.stop09.build

Reads data/harmonic and data/numbers. Writes data/ktheory/*.parquet.
"""
import json
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.ktheory import class_group, cokernel_name, complex_gammas, k2_order, real_module, relations_hold, volume, witt_group
from atlas.numtheory import prime_factors
from atlas.stop08.build import smith

OUT = Path("data/ktheory")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    # ---- Witt groups
    wrow = []
    for q in (3, 5, 7, 9, 11, 13):
        w = witt_group(q)
        w["table"], w["orders"] = json.dumps(w["table"]), json.dumps(w["orders"])
        wrow.append(w)
        print(f"  Witt group over {q}: {w['structure']} [{time.time() - t0:.0f}s]", flush=True)
    write(wrow, OUT / "witt_groups.parquet")
    # ---- K1 and K2 of finite fields
    gens = pq.read_table("data/numbers/field_generators.parquet").to_pylist()
    krow = []
    for g in gens:
        order, gen = k2_order(g["q"])
        krow.append({"q": g["q"], "k1_order": g["q"] - 1, "k1_generators_stop7": g["generators"], "k1_is_cyclic": g["generators"] > 0,
                     "generator_used": gen, "k2_order": order})
    write(krow, OUT / "k_of_finite_fields.parquet")
    # ---- representation rings
    groups = pq.read_table("data/harmonic/finite_groups.parquet").to_pylist()
    chars = pq.read_table("data/harmonic/finite_characters.parquet").to_pylist()
    classes = pq.read_table("data/harmonic/finite_classes.parquet").to_pylist()
    rrow, frow = [], []
    for g in groups:
        if g["values"] == "float":
            continue
        name, r, n = g["group"], g["classes"], g["rank"]
        X = np.zeros((r, r))
        for c in chars:
            if c["group"] == name:
                X[c["irrep"], c["class"]] = c["value"]
        cl = sorted((c for c in classes if c["group"] == name), key=lambda c: c["class"])
        sizes = np.array([c["size"] for c in cl], dtype=float)
        sq = np.array([c["square_class"] for c in cl])
        Nf = np.einsum("c,ic,jc,kc->ijk", sizes, X, X, X, optimize=True) / g["order"]
        N = np.rint(Nf).astype(np.int64)
        triv = g["exterior_power_rows"][0]
        assoc = bool(np.array_equal(np.einsum("ijm,mkl->ijkl", N, N, optimize=True), np.einsum("jkm,iml->ijkl", N, N, optimize=True)))
        Af = (X[:, sq] * sizes[None, :]) @ X.T / g["order"]              # Adams: chi(g^2) in terms of irreducibles
        A = np.rint(Af).astype(np.int64)
        refl_ok = None
        if n >= 2:
            v, w2 = g["exterior_power_rows"][1], g["exterior_power_rows"][2]
            refl_ok = bool(np.abs(X[v, sq] - (X[v] ** 2 - 2 * X[w2])).max() < 1e-9)
            refl_ring = bool(np.array_equal(A[v], N[v, v] - 2 * np.eye(r, dtype=np.int64)[w2]))
        else:
            refl_ring = None
        rrow.append({"group": name, "classes": r, "max_rounding_error": float(np.abs(Nf - N).max()), "all_non_negative": bool((N >= 0).all()),
                     "commutative": bool(np.array_equal(N, N.transpose(1, 0, 2))), "associative": assoc,
                     "trivial_is_unit": bool(np.array_equal(N[triv], np.eye(r, dtype=np.int64))),
                     "nonzero_products": int((N > 0).sum()), "largest_multiplicity": int(N.max()),
                     "adams_rounding_error": float(np.abs(Af - A).max()), "adams_most_negative": int(A.min()),
                     "reflection_adams_values_ok": refl_ok, "reflection_adams_ring_ok": refl_ring})
        if r <= 25:
            for i, j, k in zip(*np.nonzero(N)):
                if i <= j:
                    frow.append({"group": name, "i": int(i), "j": int(j), "k": int(k), "multiplicity": int(N[i, j, k])})
    write(rrow, OUT / "representation_rings.parquet")
    write(frow, OUT / "character_products.parquet")
    # ---- real Clifford modules and Bott periodicity
    mods, dims, irr, mrow = {}, {}, {}, []
    for n in range(0, 11):
        mats, d = real_module(n, -1)
        mods[n], dims[n] = mats, d
        w = volume(mats, n) if n else np.eye(1, dtype=np.int64)
        wsq = int((w @ w)[0, 0]) if np.array_equal(w @ w, (w @ w)[0, 0] * np.eye(d, dtype=np.int64)) else 0
        irr[n] = 2 if (n % 2 and wsq == 1) else 1
        mrow.append({"n": n, "module_dimension": d, "relations_hold": relations_hold(mats, -1), "volume_squared": wsq,
                     "volume_is_scalar_on_module": bool(np.array_equal(w, w[0, 0] * np.eye(d, dtype=np.int64))),
                     "irreducible_modules": irr[n]})
    write(mrow, OUT / "clifford_modules.parquet")
    brow = []
    for k in range(1, 11):
        mult = dims[k] // dims[k - 1]
        if irr[k - 1] == 2:
            tr = int(np.trace(volume(mods[k], k - 1))) // dims[k - 1]
            R = [[(mult + tr) // 2], [(mult - tr) // 2]]
        else:
            R = [[mult] * irr[k]]
        brow.append({"k": k, "kind": "real", "restriction_matrix": json.dumps(R), "cokernel": cokernel_name(R, smith)})
    # ---- complex case
    crel = True
    for k in range(1, 11):
        gs, chir = complex_gammas(k)
        d = gs[0].shape[0]
        crel &= all(np.allclose(a @ b + b @ a, 2 * (i == j) * np.eye(d)) for i, a in enumerate(gs) for j, b in enumerate(gs))
        if k % 2 == 0:                                   # restrict to k - 1 (odd): two modules, told apart by the volume element
            small, schir = complex_gammas(k - 2)
            prod = np.eye(small[0].shape[0] if small else 1, dtype=complex)
            for a in small:
                prod = prod @ a
            phase = schir[0, 0] / prod[0, 0]
            w = phase * np.eye(d, dtype=complex)
            for a in gs[:k - 1]:
                w = w @ a
            assert np.allclose(w @ w, np.eye(d))
            tr = round((np.trace(w) / (d // 2)).real)
            R = [[(2 + tr) // 2], [(2 - tr) // 2]]
        else:
            R = [[1, 1]]
        brow.append({"k": k, "kind": "complex", "restriction_matrix": json.dumps(R), "cokernel": cokernel_name(R, smith)})
    write(brow, OUT / "bott.parquet")
    # ---- class groups
    grow = []
    for c in pq.read_table("data/numbers/class_numbers.parquet").to_pylist():
        D = c["minus_discriminant"]
        res = class_group(D, json.loads(c["reduced_forms"]))
        inv = res["invariant_factors"]
        grow.append({"minus_discriminant": D, "class_number": c["class_number"], "invariant_factors": inv,
                     "cyclic": len(inv) <= 1, "two_rank": sum(1 for x in inv if x % 2 == 0), "primes_dividing_D": len(prime_factors(D)),
                     "closed": res["closed"], "associative": res["associative"], "identity": res["identity"],
                     "inverses": res["inverses"], "commutative": res["commutative"]})
    write(grow, OUT / "class_groups.parquet")
    log = {"witt": len(wrow), "fields": len(krow), "rings": len(rrow), "products": len(frow), "class_groups": len(grow),
           "complex_gamma_relations_hold": bool(crel), "seconds": round(time.time() - t0, 1)}
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
