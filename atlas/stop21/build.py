"""Stop 21 build: differential geometry. Curvature of the compact simple Lie groups and of symmetric spaces from
structure constants, Gauss-Bonnet and parallel transport, the Hopf map, torus knots, the moment map of projective
space, shortest closed geodesics of the 42 quotients of the 3-sphere. Writes data/diffgeo/."""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import brentq, minimize

from atlas.diffgeo import (CompactAlgebra, commutant_dimension, curve_numbers, e6_from_jordan, ellipsoid, f4, g2, gauss_curvature_integral,
                           gauss_linking, hopf, hopf_derivative, jordan27, lattice_compact, levi_civita, return_time, ricci_tensor, root_planes,
                           sectional, so, sp, split_by_involution, su, torus, triangle_from_angles, triangle_turn)
from atlas.globalanalysis import grouped, rotation_matrix
from atlas.topology import binary_icosahedral, qmul

OUT = Path("data/diffgeo")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def distance_print(P):
    """Sorted distances between the points, in units of their distance from the centre."""
    P = np.asarray(P, dtype=float)
    P = P - P.mean(axis=0)
    r = np.linalg.norm(P, axis=1).mean()
    D = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)[np.triu_indices(len(P), 1)]
    return np.sort(D) / r


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    rng = np.random.default_rng(21)
    load = lambda p: pq.read_table(p).to_pylist()
    stop2 = {a["algebra"]: a for a in load("data/lie/algebras.parquet")}
    all_roots = load("data/lie/roots.parquet")
    real_forms = load("data/lie/real_forms.parquet")
    J27 = jordan27()
    DF4 = f4(J27)

    def lattice(name):
        n = stop2[name]["rank"]
        rs = [r for r in all_roots if r["algebra"] == name]
        cart = stop2[name]["cartan"]
        cart = json.loads(cart) if isinstance(cart, str) else cart
        c, worst = lattice_compact([list(map(int, row)) for row in cart], [tuple(r[f"c{i}"] for i in range(1, n + 1)) for r in rs], [r["positive"] for r in rs])
        assert worst == 0.0
        return CompactAlgebra(c=c)

    # ---- 1. the 31 compact simple groups with the metric minus Killing form
    makers = [(f"A{n}", lambda n=n: CompactAlgebra(mats=su(n + 1))) for n in range(1, 9)]
    makers += [(f"B{n}", lambda n=n: CompactAlgebra(mats=so(2 * n + 1))) for n in range(2, 9)]
    makers += [(f"C{n}", lambda n=n: CompactAlgebra(mats=sp(n))) for n in range(3, 9)]
    makers += [(f"D{n}", lambda n=n: CompactAlgebra(mats=so(2 * n))) for n in range(4, 9)]
    makers += [("G2", lambda: CompactAlgebra(mats=g2())), ("F4", lambda: CompactAlgebra(mats=DF4))]
    makers += [(name, lambda name=name: lattice(name)) for name in ("E6", "E7", "E8")]
    grow = []
    for name, make in makers:
        t1 = time.time()
        alg = make()
        c, d = alg.c, alg.dim
        Gamma = levi_civita(c)
        ric = ricci_tensor(c, Gamma)
        T, planes = root_planes(c, rng)
        curv = [sectional(c, Gamma, X, Y) for X, Y in planes]
        torus_k = sectional(c, Gamma, T[:, 0], T[:, 1]) if T.shape[1] >= 2 else None
        rand = []
        for _ in range(200):
            X, Y = rng.normal(size=d), rng.normal(size=d)
            rand.append(sectional(c, Gamma, X, Y))
        s2 = stop2[name]
        grow.append({"algebra": name, "dimension": d, "stop2_dimension": s2["dimension"], "rank_found": int(T.shape[1]), "stop2_rank": s2["rank"],
                     "closure_error": alg.closure_error, "ricci_error": float(np.abs(ric - 0.25 * np.eye(d)).max()), "scalar_curvature": float(np.trace(ric)),
                     "root_plane_curvatures": json.dumps(grouped(curv, 1e-9)), "root_planes": len(planes), "stop2_positive_roots": s2["positive_roots"],
                     "stop2_long_roots": s2["long_roots"], "stop2_short_roots": s2["short_roots"], "stop2_dual_coxeter_number": s2["dual_coxeter_number"],
                     "one_over_4h": 1 / (4 * s2["dual_coxeter_number"]), "torus_plane_curvature": torus_k,
                     "random_planes_smallest": float(min(rand)), "random_planes_largest": float(max(rand)), "seconds": round(time.time() - t1, 1)})
        print(f"    {name}: dim {d}, Ricci error {grow[-1]['ricci_error']:.1e}, root planes {grow[-1]['root_plane_curvatures'][:70]} [{time.time() - t0:.0f}s]", flush=True)
    write(grow, OUT / "group_curvature.parquet")

    # ---- 2. left-invariant metrics t (minus Killing) on K plus (minus Killing) on the rest
    def conj_by(S):
        Sinv = np.linalg.inv(S)
        return lambda M: S @ M @ Sinv

    signs = lambda n, k: np.diag([-1.0] * k + [1.0] * (n - k))
    Jm = np.block([[np.zeros((2, 2)), np.eye(2)], [-np.eye(2), np.zeros((2, 2))]])
    pairs = [("SU(3)/SO(3)", su(3), np.conj), ("SU(4)/SO(4)", su(4), np.conj), ("SU(5)/SO(5)", su(5), np.conj),
             ("SO(5)/SO(4)", so(5), conj_by(signs(5, 1))), ("SO(6)/SO(5)", so(6), conj_by(signs(6, 1))), ("SO(7)/SO(6)", so(7), conj_by(signs(7, 1))),
             ("SU(4)/Sp(2)", su(4), lambda M: Jm @ M.conj() @ np.linalg.inv(Jm)), ("SU(2)/U(1)", su(2), conj_by(np.diag([1.0, -1.0])))]
    mrow = []
    for name, mats, theta in pairs:
        alg = CompactAlgebra(mats=mats)
        th, err = alg.map_on_basis([theta(M) for M in alg.mats])
        dk, dp, err2 = split_by_involution(alg, th)
        c, d = alg.c, alg.dim
        Bk = -np.einsum("iab,jba->ij", c[:dk, :dk, :dk], c[:dk, :dk, :dk])
        ratio = float(np.trace(Bk) / dk)

        def eigen(t):
            g = np.diag([t] * dk + [1.0] * dp)
            ric = ricci_tensor(c, levi_civita(c, g))
            op = ric / np.diag(g)[:, None]                            # the Ricci operator g^-1 Ric
            off = float(np.abs(op - np.diag(np.diag(op))).max())
            return np.diag(op)[:dk], np.diag(op)[dk:], off

        row = {"pair": name, "dimension_of_k": dk, "dimension_of_p": dp, "killing_ratio_c": ratio,
               "killing_ratio_spread": float(np.abs(Bk - ratio * np.eye(dk)).max()), "involution_error": max(err, err2)}
        for t, tag in ((0.5, "t_0_5"), (2.0, "t_2"), (3.0, "t_3")):
            rk, rp, off = eigen(t)
            row[f"ricci_on_k_{tag}"], row[f"ricci_on_p_{tag}"] = float(rk.mean()), float(rp.mean())
            row[f"spread_{tag}"] = float(max(np.ptp(rk), np.ptp(rp), off))
        gap = lambda t: float(eigen(t)[0].mean() - eigen(t)[1].mean())
        grid = np.concatenate([np.linspace(0.02, 0.98, 49), np.linspace(1.02, 10, 60)])
        vals = [gap(t) for t in grid]
        changes = [(a, b) for a, b, va, vb in zip(grid, grid[1:], vals, vals[1:]) if va * vb < 0 and not (a < 1 < b)]
        row["other_einstein_values"] = [float(brentq(gap, a, b, xtol=1e-14)) for a, b in changes]
        if row["other_einstein_values"]:
            rk, rp, off = eigen(row["other_einstein_values"][0])
            row["einstein_constant_there"], row["einstein_spread_there"] = float(rk.mean()), float(max(np.ptp(np.concatenate([rk, rp])), off))
        else:
            row["einstein_constant_there"], row["einstein_spread_there"] = None, None
        row["gap_at_1"] = gap(1.0)
        mrow.append(row)
    write(mrow, OUT / "left_invariant_metrics.parquet")
    print(f"  left-invariant metrics: {[(m['pair'], round(m['killing_ratio_c'], 6), m['other_einstein_values']) for m in mrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. symmetric spaces
    def sp_signs(n, k):
        return np.diag(([-1.0] * k + [1.0] * (n - k)) * 2)

    act_vec = lambda g, o: (g @ o)
    act_proj = lambda g, o: g @ o @ g.conj().T
    specs = []
    for n in (2, 4, 5, 6, 7, 8):
        o = np.zeros(n + 1)
        o[0] = 1
        specs.append((f"S^{n} = SO({n + 1})/SO({n})", "sphere", n, {2: "A1", 4: "B2", 5: "A3", 6: "B3", 7: "D4", 8: "B4"}[n], so(n + 1), conj_by(signs(n + 1, 1)), 1, (act_vec, o)))
    for n in (1, 2, 3, 4):
        o = np.zeros((n + 1, n + 1), dtype=complex)
        o[0, 0] = 1
        specs.append((f"CP^{n} = SU({n + 1})/S(U(1)xU({n}))", "complex projective", n, f"A{n}", su(n + 1), conj_by(signs(n + 1, 1)), 1, (act_proj, o)))
    for n in (1, 2, 3):
        o = np.zeros((2 * n + 2, 2 * n + 2), dtype=complex)
        o[0, 0] = o[n + 1, n + 1] = 1
        specs.append((f"HP^{n} = Sp({n + 1})/Sp(1)xSp({n})", "quaternionic projective", n, {1: "B2", 2: "C3", 3: "C4"}[n], sp(n + 1), conj_by(sp_signs(n + 1, 1)), 1, (act_proj, o)))
    o = np.zeros(27)
    o[0] = 1
    specs.append(("OP^2 = F4/Spin(9)", "octonionic projective", 2, "F4", DF4, conj_by(np.diag([1.0] * 3 + [-1.0] * 16 + [1.0] * 8)), 1, (act_vec, o)))
    specs += [("SU(3)/SO(3)", "higher rank", 3, "A2", su(3), np.conj, 2, None), ("SU(4)/SO(4)", "higher rank", 4, "A3", su(4), np.conj, 3, None),
              ("SU(5)/SO(5)", "higher rank", 5, "A4", su(5), np.conj, 4, None),
              ("SU(4)/S(U(2)xU(2))", "higher rank", 4, "A3", su(4), conj_by(signs(4, 2)), 2, None),
              ("SU(5)/S(U(2)xU(3))", "higher rank", 5, "A4", su(5), conj_by(signs(5, 2)), 2, None),
              ("SO(5)/SO(2)xSO(3)", "higher rank", 5, "B2", so(5), conj_by(signs(5, 2)), 2, None),
              ("SO(7)/SO(3)xSO(4)", "higher rank", 7, "B3", so(7), conj_by(signs(7, 3)), 3, None),
              ("Sp(3)/U(3)", "higher rank", 3, "C3", sp(3), conj_by(np.diag([1.0] * 3 + [-1.0] * 3)), 3, None),
              ("G2/SO(4)", "higher rank", 2, "G2", g2(), conj_by(np.diag([1.0] * 4 + [-1.0] * 4)), 2, None),
              ("E6/F4", "higher rank", 6, "E6", e6_from_jordan(J27, DF4), np.conj, 2, None)]
    srow = []
    for name, family, n, aname, mats, theta, rank_pred, base in specs:
        alg = CompactAlgebra(mats=mats)
        th, err = alg.map_on_basis([theta(M) for M in alg.mats])
        dk, dp, err2 = split_by_involution(alg, th)
        c, d = alg.c, alg.dim
        K, P = slice(0, dk), slice(dk, d)
        inclusion = float(max(np.abs(c[K, K, P]).max(), np.abs(c[K, P, K]).max(), np.abs(c[P, P, P]).max()))
        rows2 = [r for r in real_forms if r["algebra"] == aname and r["dim_fixed"] == dk and r["dim_space"] == dp]
        r2 = rows2[0] if len(rows2) == 1 else None
        Gamma = levi_civita(c)
        cpp = c[P, P, :]

        def kbase(z):
            X, Y = z[:dp], z[dp:]
            b = np.einsum("i,j,ijk->k", X, Y, cpp)
            return float(b @ b / ((X @ X) * (Y @ Y) - (X @ Y) ** 2))

        def embed(X):
            return np.concatenate([np.zeros(dk), X])

        ricci_err = 0.0
        for _ in range(5):
            frame = np.linalg.qr(rng.normal(size=(dp, dp)))[0]
            X = embed(frame[:, 0])
            total = 0.0
            for m in range(1, dp):
                Y = embed(frame[:, m])
                vert = np.einsum("i,j,ijk->k", X, Y, c)[K]
                total += sectional(c, Gamma, X, Y) + 0.75 * float(vert @ vert)
            ricci_err = max(ricci_err, abs(total - 0.5))
        X0 = embed(rng.normal(size=dp))
        rank = commutant_dimension(c, X0, list(range(d)), list(range(dk, d)))
        rand = [kbase(rng.normal(size=2 * dp)) for _ in range(200)] if dp > 2 else [kbase(rng.normal(size=2 * dp)) for _ in range(5)]
        best_max, best_min = max(rand), min(rand)
        if dp > 2:
            for _ in range(20):
                z0 = rng.normal(size=2 * dp)
                best_max = max(best_max, -minimize(lambda z: -kbase(z), z0, method="BFGS", options={"gtol": 1e-10}).fun)
                best_min = min(best_min, minimize(kbase, z0, method="BFGS", options={"gtol": 1e-10}).fun)
        flat = None
        if rank >= 2:
            A = np.tensordot(X0, c, axes=(0, 0))[P].T                 # columns: Y in p; rows: components of [X0, Y]
            _, sv, Vt = np.linalg.svd(A)
            null = Vt[-rank:]
            Y = next(v for v in null if abs(abs(v @ X0[P]) / (np.linalg.norm(v) * np.linalg.norm(X0[P])) - 1) > 1e-6)
            flat = kbase(np.concatenate([X0[P], Y]))
        length = None
        if base is not None:
            act, o = base
            Xu = embed(rng.normal(size=dp))
            Xu /= np.linalg.norm(Xu)
            length = return_time(alg.matrix(Xu), act, o)
        Zc = np.concatenate([c[K, a, :][:, K] for a in range(dk)], axis=1) if dk else np.zeros((0, 0))    # Z -> all [Z, k_a]
        sv = np.linalg.svd(Zc, compute_uv=False) if dk else np.array([])
        centre = int(dk - (sv > 1e-9).sum())
        j_err = inv_err = None
        if centre == 1:
            z = np.linalg.svd(Zc)[0][:, -1]
            Jp = np.tensordot(z, c[K, P, :][:, :, P], axes=(0, 0)).T  # ad(z) on p
            lam2 = -float(np.trace(Jp @ Jp)) / dp
            Jp = Jp / math.sqrt(lam2)
            j_err = float(np.abs(Jp @ Jp + np.eye(dp)).max())
            inv_err = max(float(np.abs(Jp @ c[a, P, :][:, P].T - c[a, P, :][:, P].T @ Jp).max()) for a in range(dk))
        srow.append({"space": name, "family": family, "n": n, "algebra": aname, "dimension_of_k": dk, "dimension_of_p": dp,
                     "stop2_fixed": r2["fixed"] if r2 else None, "stop2_rows_matching": len(rows2), "bracket_inclusion_error": inclusion,
                     "involution_error": max(err, err2, alg.closure_error), "ricci_error": ricci_err, "rank": rank, "rank_predicted": rank_pred,
                     "algebra_rank": stop2[aname]["rank"], "stop2_split": r2["split"] if r2 else None,
                     "largest_curvature": best_max, "smallest_curvature": best_min, "flat_plane_curvature": flat,
                     "closed_geodesic_length": length, "two_pi_over_root_of_largest_curvature": 2 * math.pi / math.sqrt(best_max),
                     "centre_of_k": centre, "stop2_centre_dim": r2["centre_dim"] if r2 else None, "stop2_hermitian": r2["hermitian"] if r2 else None,
                     "complex_structure_error": j_err, "invariance_error": inv_err})
        print(f"    {name}: k {dk}, p {dp}, stop 2 {srow[-1]['stop2_fixed']}, rank {rank}, K from {best_min:.6f} to {best_max:.6f}, Ricci error {ricci_err:.1e}, "
              f"geodesic {length} [{time.time() - t0:.0f}s]", flush=True)
    write(srow, OUT / "symmetric_spaces.parquet")

    # ---- 4. Gauss-Bonnet and parallel transport
    gl_x, gl_w = np.polynomial.legendre.leggauss(400)
    theta_nodes, theta_w = (gl_x + 1) * math.pi / 2, gl_w * math.pi / 2
    trap = lambda m: (np.arange(m) * 2 * math.pi / m, np.full(m, 2 * math.pi / m))
    brow = []
    for a, b, cc in ((1, 2, 3), (1, 1, 3), (2, 3, 3)):
        tot, absolute, area = gauss_curvature_integral(ellipsoid(a, b, cc), theta_nodes, theta_w, *trap(800))
        brow.append({"surface": f"ellipsoid with semi-axes {a}, {b}, {cc}", "total_curvature": tot, "total_absolute_curvature": absolute,
                     "absolute_curvature_by_the_first_rule": absolute, "area": area, "expected_total": 4 * math.pi, "euler_characteristic": 2})
    tot, first_absolute, area = gauss_curvature_integral(torus(3, 1), *trap(400), *trap(400))
    # |K| has kinks where K changes sign (the top and bottom circles), so the rule for smooth periodic functions is wrong
    # for it: integrate the outer and the inner band separately, each with Gauss-Legendre nodes.
    gx, gw = np.polynomial.legendre.leggauss(200)
    outer = gauss_curvature_integral(torus(3, 1), *trap(400), gx * math.pi / 2, gw * math.pi / 2)[0]
    inner = gauss_curvature_integral(torus(3, 1), *trap(400), math.pi + gx * math.pi / 2, gw * math.pi / 2)[0]
    brow.append({"surface": "torus with radii 3 and 1", "total_curvature": tot, "total_absolute_curvature": abs(outer) + abs(inner),
                 "absolute_curvature_by_the_first_rule": first_absolute, "area": area, "expected_total": 0.0, "euler_characteristic": 0})
    log["torus_bands"] = {"outer_band": outer, "inner_band": inner, "sum": outer + inner}
    write(brow, OUT / "gauss_bonnet.parquet")
    trow = []
    for i in range(20):
        A, B, C = (v / np.linalg.norm(v) for v in rng.normal(size=(3, 3)))
        turn, excess, orient, err = triangle_turn("sphere", A, B, C)
        trow.append({"model": "sphere", "source": f"random {i}", "labels": None, "turn": turn, "angle_sum_minus_pi": excess, "orientation": orient,
                     "predicted": None, "group_order": None, "closing_error": err})
    hyp = lambda dist, phi: np.array([math.cosh(dist), math.sinh(dist) * math.cos(phi), math.sinh(dist) * math.sin(phi)])
    for i in range(20):
        A, B, C = (hyp(rng.uniform(0.2, 2.0), rng.uniform(0, 2 * math.pi)) for _ in range(3))
        turn, excess, orient, err = triangle_turn("hyperbolic", A, B, C)
        trow.append({"model": "hyperbolic", "source": f"random {i}", "labels": None, "turn": turn, "angle_sum_minus_pi": excess, "orientation": orient,
                     "predicted": None, "group_order": None, "closing_error": err})
    for g in load("data/coxeter/groups.parquet"):
        if g["rank"] != 3:
            continue
        m = json.loads(g["matrix"])
        lab = [m[0][1], m[0][2], m[1][2]]
        s = sum(Fraction(1, x) for x in lab) - 1
        model = "sphere" if s > 0 else "plane" if s == 0 else "hyperbolic"
        if model == "plane":
            turn, excess, orient, err = 0.0, 0.0, 1.0, 0.0
        else:
            turn, excess, orient, err = triangle_turn(model, *triangle_from_angles(model, *(math.pi / x for x in lab)))
        trow.append({"model": model, "source": f"{g['group']} ({g['kind']})", "labels": lab, "turn": turn, "angle_sum_minus_pi": excess, "orientation": orient,
                     "predicted": float(s) * math.pi, "group_order": g["order"], "closing_error": err})
    write(trow, OUT / "triangles.parquet")
    xrow = []
    for s in load("data/manifolds/surfaces.parquet"):
        if not s["surface"].startswith("X("):
            continue
        p = int(s["surface"][2:-1])
        model = "sphere" if p < 6 else "hyperbolic"
        turn = triangle_turn(model, *triangle_from_angles(model, math.pi / 2, math.pi / 3, math.pi / p))[0]
        xrow.append({"surface": s["surface"], "triangle": [2, 3, p], "model": model, "turn_round_triangle": turn, "faces": s["cells"][2],
                     "turn_times_6_faces_over_2_pi": turn * 6 * s["cells"][2] / (2 * math.pi), "euler_characteristic": s["euler_characteristic"]})
    write(xrow, OUT / "surface_curvature.parquet")
    print(f"  Gauss-Bonnet: {[(b['surface'], round(b['total_curvature'] / math.pi, 10)) for b in brow]}; triangles {len(trow)}; "
          f"surfaces {[(x['surface'], round(x['turn_times_6_faces_over_2_pi'], 9)) for x in xrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. the Hopf map
    worst = {"norm": 0.0, "vertical": 0.0, "horizontal": 0.0}
    for _ in range(100):
        q = rng.normal(size=4)
        q /= np.linalg.norm(q)
        u = np.concatenate([[0.0], rng.normal(size=3)])
        u /= np.linalg.norm(u)
        fibre = np.array(qmul(q, u))
        v = rng.normal(size=4)
        v -= (v @ q) * q + (v @ fibre) * fibre
        worst["norm"] = max(worst["norm"], abs(np.linalg.norm(hopf(q, u)) - 1))
        worst["vertical"] = max(worst["vertical"], float(np.linalg.norm(hopf_derivative(q, fibre, u))))
        worst["horizontal"] = max(worst["horizontal"], abs(np.linalg.norm(hopf_derivative(q, v, u)) / np.linalg.norm(v) - 2))
    links = []
    ui = np.array([0.0, 1.0, 0.0, 0.0])
    s = np.arange(2000) * 2 * math.pi / 2000
    while len(links) < 10:
        curves = []
        for _ in range(2):
            q = rng.normal(size=4)
            q /= np.linalg.norm(q)
            f = np.array(qmul(q, ui))
            x = np.cos(s)[:, None] * q + np.sin(s)[:, None] * f
            dx = -np.sin(s)[:, None] * q + np.cos(s)[:, None] * f
            if (1 + x[:, 0]).min() < 0.2:
                break
            pt = x[:, 1:] / (1 + x[:, 0])[:, None]
            dpt = (dx[:, 1:] * (1 + x[:, 0])[:, None] - x[:, 1:] * dx[:, 0][:, None]) / ((1 + x[:, 0]) ** 2)[:, None]
            curves.append((pt, dpt * (2 * math.pi / 2000)))
        if len(curves) == 2:
            links.append(gauss_linking(curves[0][0], curves[0][1], curves[1][0], curves[1][1]))
    Q = binary_icosahedral()
    key = lambda v: tuple(int(round(float(x) * 1e6)) for x in v)
    index = {key(v): i for i, v in enumerate(Q)}
    mul = lambda a, b: index[key(qmul(Q[a], Q[b]))]
    ident = index[key((1.0, 0, 0, 0))]

    def order(a):
        k, x = 1, a
        while x != ident:
            x, k = mul(x, a), k + 1
        return k

    orders = [order(a) for a in range(120)]
    shapes = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    cell24 = [i for i in range(120) if all(min(abs(abs(x) - t) for t in (0.0, 0.5, 1.0)) < 1e-9 for x in Q[i])]
    hrow = []
    for poly, members, axes in (("600-cell", list(range(120)), ((5, 10), (3, 6), (2, 4))), ("24-cell", cell24, ((3, 6), (2, 4)))):
        for axis_order, element_order in axes:
            a = next(i for i in members if orders[i] == element_order)
            u = np.concatenate([[0.0], Q[a][1:] / np.linalg.norm(Q[a][1:])])
            images = np.array([hopf(Q[i], u) for i in members])
            groups = {}
            for im in images:
                groups.setdefault(key(im), []).append(im)
            pts = np.array([v[0] for v in groups.values()])
            sizes = sorted({len(v) for v in groups.values()})
            match = [nm for nm in ("tetrahedron", "octahedron", "cube", "icosahedron", "dodecahedron", "cuboctahedron", "icosidodecahedron")
                     if shapes[nm]["vertices"] == len(pts) and np.abs(distance_print(coordinates(shapes[nm]["shape"], 3)) - distance_print(pts)).max() < 1e-9]
            hrow.append({"polytope": poly, "vertices": len(members), "axis_order": axis_order, "image_points": len(pts), "vertices_over_each_point": sizes,
                         "stop1_shape_with_these_distances": match[0] if match else None, "stop1_shape_id": shapes[match[0]]["shape"] if match else None})
    circles = set()
    per_axis = {}
    for a in range(120):
        if orders[a] == 10:
            sub, x = [ident], a
            while x != ident:
                sub.append(x)
                x = mul(x, a)
            cosets = {frozenset(mul(q, y) for y in sub) for q in range(120)}
            per_axis[frozenset(sub)] = cosets
            circles |= cosets
    disjoint = all(sum(len(cs) for cs in cosets) == 120 and len(set().union(*cosets)) == 120 for cosets in per_axis.values())
    planar = all(np.linalg.matrix_rank(Q[sorted(cs)], tol=1e-9) == 2 for cs in circles)
    log["hopf"] = {"map_onto_unit_sphere_error": worst["norm"], "vertical_derivative": worst["vertical"], "horizontal_stretch_minus_2": worst["horizontal"],
                   "linking_numbers": links, "great_decagons": len(circles), "axes": len(per_axis), "decagons_per_axis": sorted({len(v) for v in per_axis.values()}),
                   "each_family_covers_all_vertices_once": disjoint, "each_decagon_in_a_plane": planar, "vertices_of_24_cell": len(cell24)}
    write(hrow, OUT / "hopf_polytopes.parquet")
    print(f"  Hopf: {log['hopf']}; {[(h['polytope'], h['axis_order'], h['image_points'], h['stop1_shape_with_these_distances']) for h in hrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. curves on a torus
    krow = []
    for p, q in ((2, 3), (3, 2), (2, 5), (3, 4), (3, 5), (2, 7), (1, 4), (5, 1)):
        tc, wr, tw, lk = curve_numbers(p, q)
        tc2, wr2, _, lk2 = curve_numbers(p, q, n=1500)
        krow.append({"p": p, "q": q, "knotted": min(p, q) > 1, "total_curvature": tc, "two_pi_min_p_q": 2 * math.pi * min(p, q), "writhe": wr, "twist": tw,
                     "writhe_plus_twist": wr + tw, "linking_with_pushed_copy": lk, "p_times_q": p * q,
                     "change_when_samples_are_halved": float(max(abs(tc - tc2), abs(wr - wr2), abs(lk - lk2)))})
    write(krow, OUT / "torus_curves.parquet")
    print(f"  curves: {[(k['p'], k['q'], round(k['total_curvature'] / math.pi, 4), round(k['writhe_plus_twist'], 5), round(k['linking_with_pushed_copy'], 6)) for k in krow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 7. the moment map of complex projective space
    orow = []
    N = 400000
    for n in (1, 2, 3, 4):
        z = rng.normal(size=(N, n + 1)) + 1j * rng.normal(size=(N, n + 1))
        x = np.abs(z) ** 2
        x /= x.sum(axis=1)[:, None]

        def stat(label, values, expected):
            m, se = float(values.mean()), float(values.std(ddof=1) / math.sqrt(N))
            orow.append({"n": n, "statistic": label, "observed": m, "expected": expected, "standard_error": se, "z": (m - expected) / se})

        for i in range(n + 1):
            stat(f"mean of x{i}", x[:, i], 1 / (n + 1))
            stat(f"mean of x{i}^2", x[:, i] ** 2, 2 / ((n + 1) * (n + 2)))
        for i, j in itertools.combinations(range(n + 1), 2):
            stat(f"mean of x{i} x{j}", x[:, i] * x[:, j], 1 / ((n + 1) * (n + 2)))
        ranks = np.argsort(x, axis=1)
        code = (ranks * (n + 1) ** np.arange(n + 1)).sum(axis=1)
        for perm in itertools.permutations(range(n + 1)):
            pc = sum(v * (n + 1) ** k for k, v in enumerate(perm))
            stat(f"share with order {''.join(map(str, perm))}", (code == pc).astype(float), 1 / math.factorial(n + 1))
        for a in (0.1, 0.25, 0.5):
            stat(f"P(x0 < {a})", (x[:, 0] < a).astype(float), 1 - (1 - a) ** n)
    write(orow, OUT / "moment_map.parquet")
    areas = {r["n"]: r["area_of_unit_n_sphere"] for r in load("data/special/sphere_constants.parquet")}
    vrow = [{"n": n, "pi_to_n_over_n_factorial": math.pi ** n / math.factorial(n), "stop6_area_of_sphere_over_2_pi": areas[2 * n + 1] / (2 * math.pi),
             "relative_difference": abs(math.pi ** n / math.factorial(n) / (areas[2 * n + 1] / (2 * math.pi)) - 1)} for n in range(1, 10)]
    write(vrow, OUT / "projective_volumes.parquet")
    print(f"  moment map: {len(orow)} statistics, largest |z| {max(abs(r['z']) for r in orow):.2f}; volumes agree to {max(v['relative_difference'] for v in vrow):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 8. shortest closed geodesics of the 42 quotients of the 3-sphere
    yrow = []
    for cl in load("data/manifolds/census.parquet"):
        best, top_order = None, 1
        for a, b in json.loads(cl["rotations"]):
            R = rotation_matrix(Q[a], Q[b])
            if np.abs(R - np.eye(4)).max() < 1e-9:
                continue
            disp = math.acos(max(-1.0, min(1.0, float(np.linalg.eigvalsh((R + R.T) / 2).max()))))
            best = disp if best is None else min(best, disp)
            k, M = 1, R.copy()
            while np.abs(M - np.eye(4)).max() > 1e-9:
                M, k = M @ R, k + 1
            top_order = max(top_order, k)
        yrow.append({"class": cl["class"], "kind": cl["kind"], "label": cl["label"], "group_order": cl["group_order"], "largest_element_order": top_order,
                     "shortest_closed_geodesic": best, "two_pi_over_largest_order": (2 * math.pi / top_order if top_order > 1 else None),
                     "shortest_over_pi": (best / math.pi if best is not None else None), "volume": 2 * math.pi ** 2 / cl["group_order"],
                     "injectivity_radius": (best / 2 if best is not None else math.pi)})
    write(yrow, OUT / "closed_geodesics.parquet")
    print(f"  closed geodesics: {sorted({(y['label'], round(y['shortest_over_pi'], 6)) for y in yrow if y['shortest_over_pi']})[:6]} ... [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
