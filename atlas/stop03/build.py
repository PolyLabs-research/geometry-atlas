"""Stop 3 build: harmonic analysis on the finite reflection groups, the compact Lie groups and the spheres.

  uv run python -m atlas.stop03.build

Reads data/coxeter and data/lie. Writes data/harmonic/*.parquet and build_log.json.
"""
import itertools
import json
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.finite import (PermGroup, certify_exact, certify_float, characters_float, degrees_by_rule, generator_perms,
                          perm_order, recognise, reflection_matrices)
from atlas.lie import RootSystem, cartan_ref, to_weight
from atlas.weights import GroupSide, WeightSystem, group_label

OUT = Path("data/harmonic")
ORDER_CAP, LEVEL_MAX, WEIGHT_DIM_CAP = 400_000, 3, 20_000


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), f"rows of {path} do not share one set of columns"
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def poly_coeffs(roots_plus):
    """Coefficients (constant term first) of the product of (t + m)."""
    c = [1]
    for m in roots_plus:
        c = [(c[i - 1] if i > 0 else 0) + m * (c[i] if i < len(c) else 0) for i in range(len(c) + 1)]
    return c


def finite_side(log):
    s1 = [g for g in pq.read_table("data/coxeter/groups.parquet").to_pylist()
          if g["kind"] == "finite" and g["order"] <= ORDER_CAP and g["rank"] <= 8]
    s1.sort(key=lambda g: (g["rank"], g["group"]))
    G_rows, C_rows, X_rows, I_rows = [], [], [], []
    for g1 in s1:
        t0 = time.time()
        name, M, n = g1["group"], np.array(json.loads(g1["matrix"])), g1["rank"]
        perms, deg, what = generator_perms(M)
        grp = PermGroup(perms, deg, g1["order"])
        r = grp.classes()
        a = grp.structure_constants()
        for seed in range(11, 17):
            X, gap = characters_float(a, grp.sizes, grp.order, seed=seed)
            rec = [[recognise(x) for x in row] for row in X]
            if gap > 1e-9:
                break
        exact = all(v is not None for row in rec for v in row)
        if exact:
            E = np.array(rec, dtype=object)
            kind = "whole numbers" if all(v[1] == 0 for row in rec for v in row) else "a + b*phi"
            norm_ok, orth_ok, alg_ok = certify_exact(E, a, grp.sizes, grp.order)
            ferr = None
        else:
            kind = "float"
            ferr = certify_float(X, a, grp.sizes, grp.order)
            norm_ok = orth_ok = alg_ok = bool(ferr < 1e-9)
        # class invariants from the geometric matrices of the representatives
        S = reflection_matrices(M)
        mats, words = [], []
        for i in grp.reps:
            w = grp.word(int(i))
            m = np.eye(n)
            for k in w:
                m = m @ S[k]
            mats.append(m)
            words.append(w)
        eig = [np.linalg.eigvals(m) for m in mats]
        fixed = [int((np.abs(e - 1) < 1e-6).sum()) for e in eig]
        dets = [int(round(float(np.linalg.det(m)))) for m in mats]
        ext = np.array([[(-1) ** k * c for k, c in enumerate(np.real(np.poly(m)))] for m in mats]).T   # ext[k, class]
        ext_rows = []
        for k in range(n + 1):
            hit = [p for p in range(r) if np.abs(X[p] - ext[k]).max() < 1e-6]
            ext_rows.append(hit[0] if len(hit) == 1 else -1)
        cox = np.arange(deg, dtype=np.uint8)
        for s in perms:
            cox = cox[s]
        cox_class = int(grp.cls[grp.index_of(cox)])
        refl = [k for k in range(r) if fixed[k] == n - 1]
        solomon = [int(sum(grp.sizes[k] for k in range(r) if fixed[k] == d)) for d in range(n + 1)]
        ind = (X[:, grp.sq_class] * grp.sizes[None, :]).sum(axis=1) / grp.order
        degrees = sorted(int(round(x)) for x in X[:, 0])
        G_rows.append({"group": name, "rank": n, "order": grp.order, "permuted": what, "permutation_degree": deg, "classes": r,
                       "values": kind, "norm_ok": bool(norm_ok), "orthogonal_ok": bool(orth_ok), "class_algebra_ok": bool(alg_ok),
                       "float_error": ferr, "eigen_gap": gap, "all_classes_self_inverse": bool((grp.inv_class == np.arange(r)).all()),
                       "indicators_all_plus_one": bool(np.abs(ind - 1).max() < 1e-9), "degrees": degrees,
                       "degrees_by_rule": degrees_by_rule(name), "sum_squared_degrees": int(sum(d * d for d in degrees)),
                       "fixed_space_counts": solomon, "solomon_expected": poly_coeffs(g1["exponents"]),
                       "reflection_classes": len(refl), "reflections": int(sum(grp.sizes[k] for k in refl)),
                       "stop1_reflections": g1["reflections"], "coxeter_class": cox_class,
                       "coxeter_element_order": int(grp.orders[cox_class]), "coxeter_class_size": int(grp.sizes[cox_class]),
                       "stop1_coxeter_number": g1["coxeter_number"], "exterior_power_rows": ext_rows,
                       "crystallographic": g1["crystallographic"], "seconds": round(time.time() - t0, 2)})
        for k in range(r):
            C_rows.append({"group": name, "class": k, "size": int(grp.sizes[k]), "element_order": int(grp.orders[k]),
                           "det": dets[k], "fixed_dim": fixed[k], "trace": float(np.trace(mats[k])),
                           "word": ".".join(str(x + 1) for x in words[k]), "length": len(words[k]),
                           "inverse_class": int(grp.inv_class[k]), "square_class": int(grp.sq_class[k]),
                           "is_reflection": fixed[k] == n - 1, "is_coxeter": k == cox_class})
        for p in range(r):
            I_rows.append({"group": name, "irrep": p, "degree": int(round(X[p, 0])), "indicator": int(round(ind[p])),
                           "is_trivial": p == ext_rows[0], "is_sign": p == ext_rows[n], "is_reflection": n >= 1 and p == ext_rows[1],
                           "exterior_power": next((k for k in range(n + 1) if ext_rows[k] == p), None)})
            for k in range(r):
                v = rec[p][k]
                X_rows.append({"group": name, "irrep": p, "class": k, "value": float(X[p, k]),
                               "a": v[0] if v is not None else None, "b": v[1] if v is not None else None})
        print(f"  {name:7s} order {grp.order:>7,} classes {r:3d} values {kind:13s} certified {norm_ok and orth_ok and alg_ok} [{time.time() - t0:.1f}s]", flush=True)
    write(G_rows, OUT / "finite_groups.parquet")
    write(C_rows, OUT / "finite_classes.parquet")
    write(I_rows, OUT / "finite_irreps.parquet")
    write(X_rows, OUT / "finite_characters.parquet")
    log["finite"] = {"groups": len(G_rows), "classes": len(C_rows), "character_values": len(X_rows)}


def lie_side(log):
    algs = pq.read_table("data/lie/algebras.parquet").to_pylist()
    s2_groups = pq.read_table("data/lie/compact_groups.parquet").to_pylist()
    s1 = {g["group"]: g for g in pq.read_table("data/coxeter/groups.parquet").to_pylist() if g["kind"] == "finite"}
    A_rows, R_rows, W_rows, systems = [], [], [], {}
    for al in algs:
        name, n = al["algebra"], al["rank"]
        rs = RootSystem(name, cartan_ref(name))
        ws, gs = WeightSystem(rs), GroupSide(rs.A)
        systems[name] = (rs, ws)
        orbits = gs.subgroup_orbits()
        labels = [group_label(name, len(H), len(orb), gs.Z.order) for H, orb in orbits]
        classes = list(gs.P.rep.values())
        allowed_counts_ok = all(sum(gs.trivial_on(c, H) for c in classes) * len(H) == gs.P.order for H, _ in orbits)
        adj = tuple(to_weight(rs.A, rs.highest))
        cas, rho2 = ws.casimir(adj), ws.ip(ws.rho, ws.rho)
        self_dual_all = True
        for lam in itertools.product(range(LEVEL_MAX + 1), repeat=n):
            if sum(lam) > LEVEL_MAX:
                continue
            dim = rs.dim_rep(list(lam))
            c = ws.casimir(lam)
            dual = ws.dual(lam)
            self_dual_all &= dual == lam
            groups = [lab for lab, (H, orb) in zip(labels, orbits) if any(gs.trivial_on(lam, h) for h in orb)]
            co = gs.class_order(lam)
            row = {"algebra": name, "weight": list(lam), "level": sum(lam), "dimension": str(dim), "dimension_float": float(dim),
                   "casimir_num": c.numerator, "casimir_den": c.denominator, "casimir": float(c), "class_order": co,
                   "centre_kernel_order": gs.Z.order // co, "groups": groups, "n_groups": len(groups), "self_dual": dual == lam,
                   "dual": list(dual), "is_adjoint": lam == adj, "is_fundamental": sum(lam) == 1,
                   "weights_computed": False, "dim_from_weights": None, "dominant_weights": None}
            if dim <= WEIGHT_DIM_CAP:
                w = ws.weights(lam)
                tot = 0
                for mu, m in sorted(w.items(), key=lambda kv: (-sum(kv[0]), kv[0])):
                    osz = ws.orbit_size(mu)
                    tot += m * osz
                    W_rows.append({"algebra": name, "highest": list(lam), "weight": list(mu), "multiplicity": m, "orbit_size": osz,
                                   "is_zero_weight": not any(mu)})
                row |= {"weights_computed": True, "dim_from_weights": str(tot), "dominant_weights": len(w)}
            R_rows.append(row)
        A_rows.append({"algebra": name, "rank": n, "casimir_adjoint_num": cas.numerator, "casimir_adjoint_den": cas.denominator,
                       "twice_dual_coxeter": 2 * al["dual_coxeter_number"], "rho_squared_num": rho2.numerator,
                       "rho_squared_den": rho2.denominator, "strange_num": Fraction(al["dual_coxeter_number"] * al["dimension"], 12).numerator,
                       "strange_den": Fraction(al["dual_coxeter_number"] * al["dimension"], 12).denominator,
                       "all_self_dual_to_level_3": self_dual_all, "weyl_group_contains_minus_one": s1[al["coxeter_group"]]["contains_minus_one"],
                       "group_labels": labels, "stop2_group_labels": sorted(g["label"] for g in s2_groups if g["algebra"] == name),
                       "labels_match_stop2": sorted(labels) == sorted(g["label"] for g in s2_groups if g["algebra"] == name),
                       "allowed_class_counts_ok": allowed_counts_ok, "centre_order": gs.Z.order})
        print(f"  {name:3s} irreps to level {LEVEL_MAX} done", flush=True)
    write(A_rows, OUT / "lie_summary.parquet")
    write(R_rows, OUT / "lie_irreps.parquet")
    write(W_rows, OUT / "lie_weights.parquet")
    log["lie"] = {"algebras": len(A_rows), "irreps": len(R_rows), "with_weights": sum(r["weights_computed"] for r in R_rows), "weight_rows": len(W_rows)}
    return systems


def binom(n, k):
    if k < 0 or k > n:
        return 0
    out = 1
    for i in range(k):
        out = out * (n - i) // (i + 1)
    return out


def monomials(N, k):
    if N == 1:
        yield (k,)
        return
    for a in range(k + 1):
        for rest in monomials(N - 1, k - a):
            yield (a,) + rest


def laplacian_rank(N, k):
    """Rank of the Laplacian from polynomials of degree k to degree k-2 in N variables."""
    if k < 2:
        return 0, 0
    cols = list(monomials(N, k))
    rows = {e: i for i, e in enumerate(monomials(N, k - 2))}
    L = np.zeros((len(rows), len(cols)))
    for c, e in enumerate(cols):
        for i in range(N):
            if e[i] >= 2:
                f = list(e)
                f[i] -= 2
                L[rows[tuple(f)], c] = e[i] * (e[i] - 1)
    return int(np.linalg.matrix_rank(L)), len(rows)


def spheres(log, systems):
    forms = [f for f in pq.read_table("data/lie/real_forms.parquet").to_pylist() if f["sphere_dim"] is not None]
    rows = []
    for f in sorted(forms, key=lambda f: f["sphere_dim"]):
        n, name = f["sphere_dim"], f["algebra"]
        rs, ws = systems[name]
        cands = [tuple(int(i == k) for i in range(rs.n)) for k in range(rs.n)] + [tuple(2 * int(i == k) for i in range(rs.n)) for k in range(rs.n)]
        vec = next(c for c in cands if rs.dim_rep(list(c)) == n + 1)
        c1 = ws.casimir(vec)
        for k in range(0, (6 if n <= 8 else 4) + 1):
            lam = tuple(k * x for x in vec)
            rank, target = laplacian_rank(n + 1, k)
            npoly = binom(n + k, k)
            ratio = ws.casimir(lam) / c1
            rows.append({"sphere_dim": n, "algebra": name, "vector_weight": list(vec), "degree": k, "polynomials": npoly,
                         "laplacian_rank": rank, "lower_degree_polynomials": target, "harmonic_by_rank": npoly - rank,
                         "harmonic_by_formula": binom(n + k, n) - binom(n + k - 2, n), "weyl_dimension": str(rs.dim_rep(list(lam))),
                         "laplace_eigenvalue": k * (k + n - 1), "casimir_ratio_num": ratio.numerator, "casimir_ratio_den": ratio.denominator,
                         "casimir_ratio_ok": ratio == Fraction(k * (k + n - 1), n)})
    write(rows, OUT / "sphere_harmonics.parquet")
    log["spheres"] = {"rows": len(rows), "spheres": len(forms)}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    log, t0 = {}, time.time()
    finite_side(log)
    log["finite_seconds"] = round(time.time() - t0, 1)
    t1 = time.time()
    systems = lie_side(log)
    log["lie_seconds"] = round(time.time() - t1, 1)
    t2 = time.time()
    spheres(log, systems)
    log["sphere_seconds"] = round(time.time() - t2, 1)
    log["total_seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
