"""Stop 24 build: operator theory. Spectral projections and semigroups on the atlas's graphs, the Volterra and
Green's operators, Toeplitz matrices and the index, numerical ranges, Jacobi matrices, the transfer operator of the
Gauss map. Writes data/operators/."""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.linalg import eigvalsh_tridiagonal, expm
from scipy.spatial import ConvexHull
from scipy.special import iv

from atlas.finite import hook_dimension, partitions
from atlas.globalanalysis import edges_of, graph_laplacian
from atlas.operators import (fixed_point_trace, gauss_taylor, gauss_transfer, gegenbauer_offdiagonal, green_dirichlet, green_traces, krylov_minimal_polynomial, numerical_radius,
                             polynomial_of_matrix_mod, projection_by_polynomial, projection_column, refine_roots, support, toeplitz,
                             toeplitz_determinant_series, volterra)
from atlas.topology import binary_icosahedral, multiplication_table

OUT = Path("data/operators")
PI = math.pi


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    rng = np.random.default_rng(24)
    load = lambda p: pq.read_table(p).to_pylist()
    op_norm = lambda M: float(np.linalg.norm(M, 2))

    # ---- 1. the spectral theorem on the graphs of the regular polytopes
    from decimal import Decimal
    stop20 = {g["shape"]: g for g in load("data/globalanalysis/graph_spectra.parquet")}
    by_name = {s["name"]: s for s in load("data/coxeter/shapes.parquet") if s["name"]}
    srow, laplace = [], {}
    for shape, g in stop20.items():
        X = coordinates(shape, g["dim"])
        E = edges_of(X)
        L = graph_laplacian(len(X), E)
        Lint = np.rint(L).astype(np.int64)
        spec = json.loads(g["spectrum"])
        ev = [v for v, _ in spec]
        n = len(L)
        # the minimal polynomial, exactly: from the first vertex, and from a random vector of whole numbers
        e0 = [1] + [0] * (n - 1)
        q = krylov_minimal_polynomial(Lint, e0)
        # a vector can miss an eigenspace, so its polynomial can be shorter: the degree is the largest over vectors
        q_random = max((krylov_minimal_polynomial(Lint, [int(x) for x in rng.integers(-50, 51, size=n)]) for _ in range(3)), key=len)
        whole = all(c.denominator == 1 for c in q)
        qi = [int(c) for c in q]
        zero_mod = all(float(np.abs(polynomial_of_matrix_mod(Lint, qi, p)).max()) == 0.0 for p in (999983, 1000003, 1048573))
        # distance from each of stop 20's eigenvalues to a root of the polynomial: one Newton step, in exact arithmetic
        newton = lambda x: abs(sum(c * Fraction(x) ** m for m, c in enumerate(qi)) / sum(m * c * Fraction(x) ** (m - 1) for m, c in enumerate(qi) if m))
        root_err = max(newton(x) for x in ev)
        precise = n > 300                                             # too many close eigenvalues for double precision
        if not precise:
            Ps, worst = [], 1.0
            for j in range(len(ev)):
                P, w = projection_by_polynomial(L, ev, j)
                Ps.append(P)
                worst = max(worst, w)
            annihilated = max(op_norm((L - ev[j] * np.eye(n)) @ Ps[j]) for j in range(len(ev)))
            idem = max(op_norm(P @ P - P) for P in Ps)
            sym = max(float(np.abs(P - P.T).max()) for P in Ps)
            ortho = max((op_norm(Ps[a] @ Ps[b]) for a in range(len(ev)) for b in range(a + 1, len(ev))), default=0.0)
            total = op_norm(sum(Ps) - np.eye(n))
            traces = [float(np.trace(P)) for P in Ps]
            agree = None
        else:
            roots = refine_roots(qi, ev)
            nb = [[] for _ in range(n)]
            for a_, b_ in E:
                nb[a_].append(int(b_))
                nb[b_].append(int(a_))
            deg = len(nb[0])
            unit = lambda x: [Decimal(1) if i == x else Decimal(0) for i in range(n)]
            cols = [projection_column(nb, deg, roots, j, unit(0)) for j in range(len(ev))]
            lap = lambda v: [deg * v[x] - sum(v[y] for y in nb[x]) for x in range(n)]
            annihilated = float(max(max(abs(a - roots[j] * b) for a, b in zip(lap(cols[j]), cols[j])) for j in range(len(ev))))
            idem = float(max(max(abs(a - b) for a, b in zip(projection_column(nb, deg, roots, j, cols[j]), cols[j])) for j in range(len(ev))))
            pairs_ = [(int(a), int(b)) for a, b in rng.integers(0, len(ev), size=(30, 2)) if a != b]
            ortho = float(max(max(abs(x) for x in projection_column(nb, deg, roots, a, cols[b])) for a, b in pairs_))
            total = float(max(abs(sum(c[x] for c in cols) - (1 if x == 0 else 0)) for x in range(n)))
            others = [int(x) for x in rng.integers(1, n, size=3)]
            sym, diag = 0.0, 0.0
            for x in others:
                for j in range(len(ev)):
                    cx = projection_column(nb, deg, roots, j, unit(x))
                    sym = max(sym, float(abs(cx[0] - cols[j][x])))
                    diag = max(diag, float(abs(cx[x] - cols[j][0])))
            traces = [float(n * c[0]) for c in cols]
            worst = None
            # the same projections from eigenvectors, for the functions of L below
            lam_f, vec_f = np.linalg.eigh(L)
            Ps = [vec_f[:, np.abs(lam_f - e) < 1e-7] @ vec_f[:, np.abs(lam_f - e) < 1e-7].T for e in ev]
            agree = max(float(np.abs(P[:, 0] - np.array([float(c) for c in col])).max()) for P, col in zip(Ps, cols))
            log["large_graph"] = {"name": g["name"], "digits": 70, "largest_change_of_an_eigenvalue_on_refining": float(max(abs(r - Decimal(repr(e))) for r, e in zip(roots, ev))),
                                  "diagonal_entries_differ_by_at_most": diag, "pairs_tested_for_orthogonality": len(pairs_), "columns_tested_for_symmetry": len(others),
                                  "eigenvector_projections_agree_with_polynomial_ones_to": agree}
        f_exp = sum(math.exp(-0.3 * e) * P for e, P in zip(ev, Ps))
        f_res = sum(P / (e + 1) for e, P in zip(ev, Ps))
        f_root = sum(math.sqrt(max(e, 0.0)) * P for e, P in zip(ev, Ps))
        srow.append({"shape": shape, "name": g["name"], "vertices": n, "distinct_eigenvalues_stop20": g["distinct_eigenvalues"],
                     "degree_of_minimal_polynomial": len(q) - 1, "largest_degree_from_three_random_vectors": len(q_random) - 1, "coefficients_are_whole_numbers": whole,
                     "polynomial_of_the_matrix_is_zero_modulo_3_primes": zero_mod, "minimal_polynomial": json.dumps([str(c) for c in qi]),
                     "stop20_eigenvalues_are_its_roots_to": float(root_err), "method": "70-digit arithmetic on columns" if precise else "double precision, whole matrices",
                     "eigen_equation_error": annihilated, "idempotent_error": idem, "symmetry_error": sym, "orthogonality_error": ortho,
                     "sum_minus_identity": total, "traces": traces, "multiplicities_stop20": [m for _, m in spec],
                     "exponential_error": op_norm(f_exp - expm(-0.3 * L)),
                     "resolvent_error": op_norm(f_res - np.linalg.inv(L + np.eye(n))), "square_root_error": op_norm(f_root @ f_root - L)})
        laplace[g["name"]] = (X, E, L)
    write(srow, OUT / "spectral_projections.parquet")
    print(f"  projections: {[(s['name'], s['degree_of_minimal_polynomial'], s['distinct_eigenvalues_stop20']) for s in srow if s['vertices'] > 100]}; worst errors "
          f"{max(s['eigen_equation_error'] for s in srow):.1e} {max(s['idempotent_error'] for s in srow):.1e} {max(s['orthogonality_error'] for s in srow):.1e}; functions "
          f"{max(max(s['exponential_error'], s['resolvent_error'], s['square_root_error']) for s in srow):.1e}; {log.get('large_graph')} [{time.time() - t0:.0f}s]", flush=True)
    # the 600-cell as the group of 120 quaternions: projections against the characters of stop 13
    Q = binary_icosahedral()
    Tm = multiplication_table(Q)
    ident = int(np.where((np.abs(Q - np.array([1.0, 0, 0, 0])) < 1e-9).all(axis=1))[0][0])
    inv = np.array([int(np.where(Tm[i] == ident)[0][0]) for i in range(120)])
    big = next(b for b in load("data/algebraic/binary_groups.parquet") if b["group_order"] == 120)
    chars = np.array([[v[0] for v in row] for row in json.loads(big["characters"])])
    sizes = list(big["class_sizes"])
    ident_col = next(c for c in range(len(sizes)) if sizes[c] == 1 and (chars[:, c] > 0).all())
    degs = chars[:, ident_col]
    natural = next(i for i in range(len(chars)) if abs(degs[i] - 2) < 1e-6)
    col_of = np.array([int(np.argmin(np.abs(chars[natural] - 2 * q_[0]))) for q_ in Q])
    near = int(np.argmin(np.abs(chars[natural] - 2 * math.cos(PI / 5))))
    L600 = graph_laplacian(120, edges_of(Q))
    ev600 = [v for v, _ in json.loads(next(g for g in stop20.values() if g["name"] == "600-cell")["spectrum"])]
    P600 = [projection_by_polynomial(L600, ev600, j)[0] for j in range(len(ev600))]
    xy = np.array([[Tm[inv[a], b] for b in range(120)] for a in range(120)])       # x^-1 y
    crow = []
    for i in range(len(chars)):
        lam = 12 * (1 - chars[i, near] / degs[i])
        j = int(np.argmin(np.abs(np.array(ev600) - lam)))
        want = degs[i] / 120 * chars[i][col_of[xy]]
        crow.append({"character_degree": int(round(degs[i])), "eigenvalue": float(lam), "eigenvalue_stop20": float(ev600[j]), "rank": int(round(np.trace(P600[j]))),
                     "largest_difference": float(np.abs(P600[j] - want).max())})
    write(crow, OUT / "group_idempotents.parquet")
    P0 = np.full((120, 120), 1 / 120)
    gap = 9 - 3 * math.sqrt(5)
    hrow = []
    for t in (0.1, 0.5, 1.0, 2.0):
        Ht = expm(-t * L600)
        hrow.append({"t": t, "smallest_entry": float(Ht.min()), "row_sum_error": float(np.abs(Ht.sum(axis=1) - 1).max()),
                     "distance_from_projection_on_constants": op_norm(Ht - P0), "exp_minus_gap_t": math.exp(-gap * t)})
    write(hrow, OUT / "heat_semigroup.parquet")
    Xt, Et, Lt = laplace["tesseract"]
    dirs = {}
    for a, b in Et:
        d = np.round(np.abs(Xt[a] - Xt[b]) / np.linalg.norm(Xt[a] - Xt[b]), 6)
        dirs.setdefault(tuple(d), []).append((a, b))
    parts = [graph_laplacian(len(Xt), np.array(v)) for v in dirs.values()]
    prod = np.eye(len(Xt))
    for Lp in parts:
        prod = prod @ expm(-Lp)
    commute = max(op_norm(A @ B - B @ A) for A in parts for B in parts)
    Xi, Ei, Li = laplace["icosahedron"]
    Es = np.array(sorted(map(tuple, Ei.tolist())))
    A, B = graph_laplacian(12, Es[:15]), graph_laplacian(12, Es[15:])
    exact = expm(-(A + B))
    frow = []
    for n in (64, 128, 256, 512, 1024):
        ea, eb, ea2 = expm(-A / n), expm(-B / n), expm(-A / (2 * n))
        frow.append({"steps": n, "alternating_error": op_norm(np.linalg.matrix_power(ea @ eb, n) - exact),
                     "symmetric_error": op_norm(np.linalg.matrix_power(ea2 @ eb @ ea2, n) - exact)})
    write(frow, OUT / "product_formulas.parquet")
    slope = lambda col: math.log(frow[-1][col] / frow[0][col]) / math.log(frow[-1]["steps"] / frow[0]["steps"])
    log["product_formulas"] = {"tesseract_directions": len(parts), "edges_per_direction": sorted({len(v) for v in dirs.values()}), "tesseract_error": op_norm(prod - expm(-Lt)),
                               "tesseract_largest_commutator": commute, "icosahedron_commutator": op_norm(A @ B - B @ A),
                               "slope_alternating": slope("alternating_error"), "slope_symmetric": slope("symmetric_error")}
    print(f"  600-cell idempotents {max(c['largest_difference'] for c in crow):.1e}; heat {[(h['t'], round(h['distance_from_projection_on_constants'] / h['exp_minus_gap_t'], 9)) for h in hrow]}; "
          f"products {log['product_formulas']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. compact operators
    V = volterra(400)
    sv = np.linalg.svd(V, compute_uv=False)
    vrow = [{"k": k, "singular_value": float(sv[k - 1]), "predicted": 2 / ((2 * k - 1) * PI)} for k in range(1, 11)]
    write(vrow, OUT / "volterra_singular_values.parquet")
    prow, Vk = [], np.eye(400)
    for k in range(1, 13):
        Vk = Vk @ V
        prow.append({"k": k, "norm": op_norm(Vk), "k_factorial_times_norm": math.factorial(k) * op_norm(Vk),
                     "hilbert_schmidt_value": math.sqrt(k / (2 * (2 * k - 1))), "k_th_root_of_norm": op_norm(Vk) ** (1 / k)})
    write(prow, OUT / "volterra_powers.parquet")
    G = green_dirichlet(400)
    ge = np.sort(np.linalg.eigvalsh((G + G.T) / 2))[::-1]
    zeta19 = {z["s"]: z["zeta"] for z in load("data/complex/zeta_values.parquet") if z["zeta"] is not None}
    tr = green_traces()
    write([{"n": n, "eigenvalue": float(ge[n - 1]), "predicted": 1 / (n * n * PI * PI)} for n in range(1, 11)], OUT / "green_eigenvalues.parquet")
    write([{"power": k, "trace_by_integrating_the_kernel": tr[k - 1], "expected": e, "stop19_zeta_over_power_of_pi": zeta19[str(2 * k)] / PI ** (2 * k)}
           for k, e in ((1, 1 / 6), (2, 1 / 90), (3, 1 / 945))], OUT / "green_traces.parquet")
    log["green_symmetry_error"] = float(np.abs(G - G.T).max())
    print(f"  Volterra: singular values to {max(abs(v['singular_value'] - v['predicted']) for v in vrow):.1e}; k! norm {[round(p['k_factorial_times_norm'], 4) for p in prow]}; "
          f"Green traces {tr} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Toeplitz matrices
    polys = {g["polynomial"]: [int(c) for c in g["coefficients_lowest_first"]] for g in load("data/fields/galois_groups.parquet")}
    zrow19 = {z["polynomial"]: z for z in load("data/complex/polynomial_zeros.parquet")}
    trow = []
    for name, coeffs in polys.items():
        z = zrow19[name]
        symbol = {m: float(c) for m, c in enumerate(coeffs) if c}
        s = np.linalg.svd(toeplitz(symbol, 1000), compute_uv=False)
        small = int((s < 1e-8 * s[0]).sum())
        s250 = np.linalg.svd(toeplitz(symbol, 250), compute_uv=False)
        trow.append({"symbol": name, "kind": "polynomial of stop 19", "size": 1000, "zeros_inside_stop19": z["zeros_inside_unit_circle"], "zeros_on_circle_stop19": z["zeros_on_unit_circle"],
                     "winding_number_stop19": z["winding_number_radius_1"], "singular_values_below_1e_8": small,
                     "next_singular_value_over_largest": float(s[::-1][small] / s[0]), "smallest_over_largest": float(s[-1] / s[0]),
                     "smallest_at_250_over_smallest_at_1000": float(s250[-1] / s[-1])})
    for w in range(-3, 4):
        s = np.linalg.svd(toeplitz({w - 1: 1.0, w: 3.0, w + 1: 1.0}, 400), compute_uv=False)
        small = int((s < 1e-8 * s[0]).sum())
        trow.append({"symbol": f"z^{w} (3 + z + 1/z)", "kind": "prescribed winding number", "size": 400, "zeros_inside_stop19": None, "zeros_on_circle_stop19": None,
                     "winding_number_stop19": w, "singular_values_below_1e_8": small, "next_singular_value_over_largest": float(s[::-1][small] / s[0]),
                     "smallest_over_largest": float(s[-1] / s[0]), "smallest_at_250_over_smallest_at_1000": None})
    write(trow, OUT / "toeplitz_sections.parquet")
    J = np.diag(np.ones(99), 1)
    shift = [{"c": c, "size": 100, "log_smallest_singular_value": float(np.log(np.linalg.svd(J - c * np.eye(100), compute_uv=False)[-1])), "size_times_log_c": 100 * math.log(c),
              "largest_eigenvalue_of_the_shift": float(np.abs(np.linalg.eigvals(J)).max())} for c in (0.5, 0.8)]
    write(shift, OUT / "shift.parquet")
    free = eigvalsh_tridiagonal(np.zeros(50), np.ones(49))
    rrow = []
    for n in (100, 400):
        ev = np.linalg.eigvalsh(toeplitz({1: 1.0, -1: 1.0, 2: 0.5, -2: 0.5}, n))
        rrow.append({"symbol": "2 cos t + cos 2t", "size": n, "smallest_eigenvalue": float(ev[0]), "largest_eigenvalue": float(ev[-1]), "symbol_minimum": -1.5, "symbol_maximum": 3.0,
                     "gap_to_maximum": float(3 - ev[-1]), "gap_to_minimum": float(ev[0] + 1.5)})
    write(rrow, OUT / "real_symbols.parquet")
    log["toeplitz_of_2_cos"] = {"largest_difference_from_2_cos_k_pi_over_n_plus_1": float(np.abs(np.sort(np.linalg.eigvalsh(toeplitz({1: 1.0, -1: 1.0}, 50)))
                                                                                                    - np.sort(2 * np.cos(np.arange(1, 51) * PI / 51))).max())}
    drow = [{"n": n, "determinant": float(np.linalg.det(np.array([[iv(abs(j - k), 2.0) for k in range(n)] for j in range(n)]))), "e": math.e} for n in range(1, 13)]
    write(drow, OUT / "szego_determinants.parquet")
    grow = []
    for n in (1, 2, 3, 4):
        ser = toeplitz_determinant_series(n, 16)
        for N in range(9):
            coeff = ser[2 * N] * math.factorial(N) ** 2
            hooks = sum(hook_dimension(lam) ** 2 for lam in partitions(N) if len(lam) <= n)
            grow.append({"n": n, "N": N, "coefficient_times_N_factorial_squared": str(coeff), "sum_of_squared_hook_numbers_stop3": hooks, "equal": coeff == hooks,
                         "odd_coefficient_is_zero": ser[2 * N + 1] == 0 if 2 * N + 1 <= 16 else None})
    write(grow, OUT / "gessel.parquet")
    print(f"  Toeplitz: {[(t['symbol'][:22], t['zeros_inside_stop19'], t['singular_values_below_1e_8']) for t in trow if t['kind'].startswith('poly')]}; winding "
          f"{[(t['winding_number_stop19'], t['singular_values_below_1e_8']) for t in trow if t['kind'].startswith('pres')]}; shift {shift}; real {rrow}; det {drow[9]['determinant'] - math.e:.1e}; "
          f"Gessel equal {sum(g['equal'] for g in grow)} of {len(grow)} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. numerical ranges
    thetas = np.linspace(0, 2 * PI, 360, endpoint=False)
    nrow = []
    for n in range(3, 13):
        U = np.roll(np.eye(n), 1, axis=0).astype(complex)
        h, pts = support(U, thetas)
        roots = np.exp(2j * PI * np.arange(n) / n)
        want = np.array([np.max((roots * np.exp(-1j * t)).real) for t in thetas])
        hull = ConvexHull(np.column_stack([pts.real, pts.imag]))
        s1 = next(s for s in by_name.values() if s["dim"] == 2 and s["vertices"] == n and s["regular"])
        P = coordinates(s1["shape"], 2)
        P = (P - P.mean(axis=0)) / np.linalg.norm(P[0] - P.mean(axis=0))
        nrow.append({"matrix": f"cyclic shift on {n} points", "size": n, "support_function_error": float(np.abs(h - want).max()), "area": float(hull.volume),
                     "expected_area": n / 2 * math.sin(2 * PI / n), "stop1_polygon_area": float(ConvexHull(P).volume), "radius": None, "expected_radius": None})
    for n in range(2, 21):
        h, _ = support(np.diag(np.ones(n - 1), 1).astype(complex), thetas)
        nrow.append({"matrix": f"shift matrix of size {n}", "size": n, "support_function_error": float(np.ptp(h)), "area": None, "expected_area": None, "stop1_polygon_area": None,
                     "radius": float(h.mean()), "expected_radius": math.cos(PI / (n + 1))})
    write(nrow, OUT / "numerical_ranges.parquet")
    ell = 0.0
    for _ in range(20):
        A2 = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
        l1, l2 = np.linalg.eigvals(A2)
        b = 0.5 * math.sqrt(max(float(np.trace(A2.conj().T @ A2).real) - abs(l1) ** 2 - abs(l2) ** 2, 0.0))
        f = abs(l1 - l2) / 2
        a, phi, c = math.sqrt(b * b + f * f), float(np.angle(l1 - l2)), (l1 + l2) / 2
        want = (c * np.exp(-1j * thetas)).real + np.sqrt(a * a * np.cos(thetas - phi) ** 2 + b * b * np.sin(thetas - phi) ** 2)
        ell = max(ell, float(np.abs(support(A2, thetas)[0] - want).max()))
    worst_low = worst_high = worst_power = -math.inf
    for _ in range(100):
        A5 = rng.normal(size=(5, 5)) + 1j * rng.normal(size=(5, 5))
        w, nm = numerical_radius(A5), op_norm(A5)
        worst_low, worst_high = max(worst_low, nm / 2 - w), max(worst_high, w - nm)
        for k in range(2, 6):
            worst_power = max(worst_power, numerical_radius(np.linalg.matrix_power(A5, k)) / w ** k - 1)
    log["numerical_range"] = {"ellipse_error_20_matrices": ell, "largest_half_norm_minus_radius": worst_low, "largest_radius_minus_norm": worst_high,
                              "largest_relative_excess_of_w_of_power": worst_power}
    print(f"  numerical ranges: polygons {max(r['support_function_error'] for r in nrow[:10]):.1e}, discs {max(abs(r['radius'] - r['expected_radius']) for r in nrow[10:]):.1e}; "
          f"{log['numerical_range']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Jacobi matrices
    log["free_jacobi_error"] = float(np.abs(np.sort(free) - np.sort(2 * np.cos(np.arange(1, 51) * PI / 51))).max())
    n = 2000
    base = eigvalsh_tridiagonal(np.zeros(n), np.ones(n - 1))
    jrow = []
    for b in (1.5, 2.0, 3.0, -2.0, 0.5, 1.0, -1.0):
        d = np.zeros(n)
        d[0] = b
        ev = eigvalsh_tridiagonal(d, np.ones(n - 1))
        outside = ev[np.abs(ev) > 2 + 1e-12]
        lace = bool(np.all(base <= ev + 1e-12) and np.all(ev[:-1] <= base[1:] + 1e-12)) if b > 0 else bool(np.all(ev <= base + 1e-12) and np.all(base[:-1] <= ev[1:] + 1e-12))
        jrow.append({"b": b, "size": n, "eigenvalues_outside": len(outside), "the_one_outside": float(outside[0]) if len(outside) == 1 else None,
                     "b_plus_1_over_b": b + 1 / b, "interlacing": lace})
    write(jrow, OUT / "jacobi_perturbations.parquet")
    erow = []
    for g in load("data/special/gegenbauer.parquet"):
        deg = g["degree"]
        if deg == 0:
            continue
        coeffs = [float(Fraction(c)) for c in g["coefficients"]]
        zeros = np.sort(np.roots(coeffs[::-1]).real)
        ev = eigvalsh_tridiagonal(np.zeros(deg), gegenbauer_offdiagonal(g["sphere_dim"], deg)) if deg > 1 else np.array([0.0])
        erow.append({"sphere_dim": g["sphere_dim"], "degree": deg, "largest_difference": float(np.abs(np.sort(ev) - zeros).max()), "largest_zero": float(zeros[-1])})
    write(erow, OUT / "gegenbauer_jacobi.parquet")
    print(f"  Jacobi: free {log['free_jacobi_error']:.1e}; {[(j['b'], j['eigenvalues_outside'], j['the_one_outside']) for j in jrow]}; Gegenbauer {len(erow)} cases, "
          f"largest difference {max(e['largest_difference'] for e in erow):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. the transfer operator of the Gauss map
    # (a) by collocation at Chebyshev points of [0, 1]; (b) as a matrix on the powers of (x - 1), with 80-digit entries
    x, M = gauss_transfer(40, 10000)
    lam_c = np.linalg.eigvals(M)
    lam_c = lam_c[np.argsort(-np.abs(lam_c))]
    K = 60
    MT = gauss_taylor(K)
    scaled = np.array([[float(MT[j][k]) * 1.5 ** (j - k) for k in range(K)] for j in range(K)])
    lam, vec = np.linalg.eig(scaled)
    order = np.argsort(-np.abs(lam))
    lam, vec = lam[order], vec[:, order]
    lead = vec[:, 0].real / 1.5 ** np.arange(K)                       # coefficients of (x - 1)^j
    lead = lead / lead[0]
    want = np.array([(-1.0) ** j / 2 ** j for j in range(K)])        # 1/(1 + x) = sum of (-1)^j (x - 1)^j / 2^(j+1)
    trace_T = sum(MT[j][j] for j in range(K))
    trace_40 = sum(MT[j][j] for j in range(40))
    write([{"k": k + 1, "eigenvalue": float(lam[k].real), "imaginary_part": float(lam[k].imag), "by_collocation": float(lam_c[k].real)} for k in range(12)], OUT / "gauss_map.parquet")
    log["gauss_map"] = {"eigenfunction_coefficients_minus_those_of_1_over_1_plus_x": float(np.abs(lead[:20] - want[:20]).max()),
                        "trace_of_the_matrix_in_powers_of_x_minus_1": float(trace_T), "the_same_with_40_powers": float(trace_40), "sum_of_60_eigenvalues": float(lam.sum().real),
                        "sum_over_fixed_points": fixed_point_trace(), "trace_of_the_collocation_matrix": float(np.trace(M)),
                        "largest_diagonal_entry_beyond_50": float(max(abs(MT[j][j]) for j in range(50, K)))}
    print(f"  Gauss map: {[round(float(l.real), 10) for l in lam[:8]]}; collocation {[round(float(l.real), 10) for l in lam_c[:6]]}; {log['gauss_map']} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
