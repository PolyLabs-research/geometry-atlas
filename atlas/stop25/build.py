"""Stop 25 build: integral equations. Fredholm's theory on the string's kernel, Nystrom's method, Love's equation,
Abel's equation and transform, layer potentials on an ellipse and on spheres, Symm's equation on the regular
polygons, the capacity of the regular solids, equations on a half-line and Chandrasekhar's H-function.
Writes data/integraleq/."""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import solve_ivp
from scipy.spatial import ConvexHull
from scipy.special import beta, ellipk

from atlas.integraleq import (abel, abel_inverse, abel_transform, circle_log_factor, descent_time, double_layer_potential, ellipse_double_layer, gauss, green_kernel,
                              h_by_factorisation, h_function, h_value, half_line, legendre_values, nystrom, solid_capacity, solid_measures,
                              sphere_single_layer_factor, symm_polygon, symm_solve)
from atlas.operators import green_dirichlet, toeplitz, volterra

OUT = Path("data/integraleq")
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
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- 1. Fredholm's theory on the string's kernel
    traces = [t["trace_by_integrating_the_kernel"] for t in sorted(load("data/operators/green_traces.parquet"), key=lambda t: t["power"])]
    t1, t2, t3 = traces
    coeff = [1.0, -t1, (t1 * t1 - t2) / 2, -(t1 ** 3 - 3 * t1 * t2 + 2 * t3) / 6]
    want = [Fraction(1), Fraction(-1, 6), Fraction(1, 120), Fraction(-1, 5040)]
    write([{"power_of_c": k, "from_stop24_traces": float(c), "expected": str(w), "difference": float(c - float(w))} for k, (c, w) in enumerate(zip(coeff, want))],
          OUT / "fredholm_coefficients.parquet")

    inv_rows, det_rows = [], []
    for n in (8, 16, 64):
        h = 1 / n
        x = np.arange(1, n) / n
        Gh = h * green_kernel(x[:, None], x[None, :])
        D2 = (2 * np.eye(n - 1) - np.eye(n - 1, k=1) - np.eye(n - 1, k=-1)) / h ** 2
        ev = np.sort(np.linalg.eigvalsh(Gh))
        formula = np.sort(h ** 2 / (2 - 2 * np.cos(np.arange(1, n) * PI / n)))
        inv_rows.append({"intervals": n, "largest_entry_of_product_minus_identity": float(np.abs(Gh @ D2 - np.eye(n - 1)).max()),
                         "largest_eigenvalue_difference": float(np.abs(ev - formula).max()), "largest_eigenvalue": float(ev[-1]), "one_over_pi_squared": 1 / PI ** 2})
    write(inv_rows, OUT / "trapezoid_inverse.parquet")
    for c in (1, 5, 20):
        limit = math.sin(math.sqrt(c)) / math.sqrt(c)
        for n in (16, 64, 256, 1024):
            h = 1 / n
            x = np.arange(1, n) / n
            sign, logdet = np.linalg.slogdet(np.eye(n - 1) - c * h * green_kernel(x[:, None], x[None, :]))
            det = float(sign * math.exp(logdet))
            th = math.acos(1 - c * h * h / 2)
            cheb = math.sin(n * th) / (n * math.sin(th))
            det_rows.append({"c": c, "intervals": n, "determinant": det, "sine_formula": cheb, "difference": det - cheb, "limit": limit, "distance_from_limit": abs(det - limit)})
    write(det_rows, OUT / "trapezoid_determinants.parquet")
    log["trapezoid_slopes"] = {str(c): math.log(next(r for r in det_rows if r["c"] == c and r["intervals"] == 1024)["distance_from_limit"]
                                                / next(r for r in det_rows if r["c"] == c and r["intervals"] == 64)["distance_from_limit"]) / math.log(16) for c in (1, 5, 20)}
    print(f"  string: coefficients {coeff}; inverse {[(r['intervals'], r['largest_entry_of_product_minus_identity']) for r in inv_rows]}; "
          f"determinants {max(abs(r['difference']) for r in det_rows):.1e}; slopes {log['trapezoid_slopes']} [{time.time() - t0:.0f}s]", flush=True)

    N = 400
    G = green_dirichlet(N)
    V = volterra(N)
    W = V @ V.T
    I = np.eye(N)

    def det_with_trace(Mx, c, exact_trace):
        sign, logdet = np.linalg.slogdet(I - c * Mx)
        return float(sign * math.exp(logdet - c * (exact_trace - np.trace(Mx))))

    frows = []
    for c in (1, 5, 20, -3):
        s = math.sqrt(abs(c))
        frows.append({"kernel": "min(x, y)(1 - max(x, y))", "c": float(c), "c_note": str(c), "determinant": det_with_trace(G, c, 1 / 6),
                      "expected": math.sin(s) / s if c > 0 else math.sinh(s) / s})
        frows.append({"kernel": "min(x, y)", "c": float(c), "c_note": str(c), "determinant": det_with_trace(W, c, 1 / 2), "expected": math.cos(s) if c > 0 else math.cosh(s)})
    for k in (1, 2, 3):
        frows.append({"kernel": "min(x, y)(1 - max(x, y))", "c": k * k * PI ** 2, "c_note": f"{k * k} pi^2", "determinant": det_with_trace(G, k * k * PI ** 2, 1 / 6), "expected": 0.0})
    frows.append({"kernel": "min(x, y)", "c": PI ** 2 / 4, "c_note": "pi^2/4", "determinant": det_with_trace(W, PI ** 2 / 4, 1 / 2), "expected": 0.0})
    write(frows, OUT / "fredholm_determinants.parquet")
    log["legendre_matrices"] = {"size": N, "trace_of_green_matrix": float(np.trace(G)), "trace_of_min_matrix": float(np.trace(W)),
                                "min_matrix_symmetry_error": float(np.abs(W - W.T).max())}

    e0 = np.zeros(N)
    e0[0] = 1.0
    xs = np.array([0.0, 0.25, 0.5, 0.9])
    Ph = legendre_values(N, xs)
    rrows = []
    for c in (1, 5, 20):
        coef = np.linalg.solve(I - c * G, e0)
        vals = Ph @ coef
        for x, v in zip(xs, vals):
            exact = math.cos(math.sqrt(c) * (x - 0.5)) / math.cos(math.sqrt(c) / 2)
            rrows.append({"c": c, "x": float(x), "value": float(v), "expected": exact, "difference": float(v - exact)})
    write(rrows, OUT / "resolvent.parquet")

    c = 4 * PI ** 2
    Mx = I - c * G
    sv = np.linalg.svd(Mx, compute_uv=False)
    xcoef = np.zeros(N)
    xcoef[0], xcoef[1] = 0.5, 1 / (2 * math.sqrt(3))
    arows = []
    for name, b, want_res in (("1", e0, 0.0), ("x", xcoef, math.sqrt(2) / (2 * PI))):
        sol = np.linalg.lstsq(Mx, b, rcond=1e-10)[0]
        arows.append({"right_side": name, "c": c, "smallest_singular_value": float(sv[-1]), "next_singular_value": float(sv[-2]),
                      "least_squares_residual": float(np.linalg.norm(Mx @ sol - b)), "expected_residual": want_res})
    write(arows, OUT / "alternative.parquet")

    half = legendre_values(N, [0.5])[0]
    nrows = []
    for c in (5, 12):
        term, total, prev = e0.copy(), e0.copy(), 1.0
        for k in range(1, 61):
            term = c * (G @ term)
            total = total + term
            nrm = float(np.linalg.norm(term))
            nrows.append({"c": c, "term": k, "norm": nrm, "ratio_to_previous": nrm / prev, "c_over_pi_squared": c / PI ** 2,
                          "partial_sum_at_one_half": float(half @ total), "solution_at_one_half": 1 / math.cos(math.sqrt(c) / 2)})
            prev = nrm
    write(nrows, OUT / "neumann.parquet")
    print(f"  Fredholm: determinants {max(abs(r['determinant'] - r['expected']) for r in frows):.1e}; resolvent {max(abs(r['difference']) for r in rrows):.1e}; "
          f"alternative {[(r['right_side'], r['smallest_singular_value'], r['least_squares_residual']) for r in arows]}; Neumann ratio "
          f"{nrows[29]['ratio_to_previous']:.10f}, sum error {abs(nrows[59]['partial_sum_at_one_half'] - nrows[59]['solution_at_one_half']):.1e}, growth {nrows[119]['norm'] / nrows[60]['norm']:.3g} "
          f"[{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Nystrom's method; Love's equation
    srows, prev = [], None
    for n in range(3, 11):
        x, w = gauss(n)
        u = nystrom(lambda a, b: np.exp(a * b), lambda a: np.exp(a) - (np.exp(a + 1) - 1) / (2 * (a + 1)), x, w, 0.5)
        err = float(np.abs(u - np.exp(x)).max())
        srows.append({"points": n, "largest_error": err, "factor_from_previous": None if prev is None else prev / err})
        prev = err
    write(srows, OUT / "nystrom_smooth.parquet")
    exact = lambda x: np.cos(x - 0.5) / math.cos(0.5)
    krows = []
    for n in (16, 32, 64, 128, 256, 512, 1024):
        x = np.linspace(0, 1, n + 1)
        w = np.full(n + 1, 1 / n)
        w[0] = w[-1] = 0.5 / n
        u = nystrom(green_kernel, np.ones_like, x, w, 1.0)
        krows.append({"rule": "trapezoid", "points": n + 1, "largest_error": float(np.abs(u - exact(x)).max())})
    for n in (8, 16, 32, 64, 128):
        x, w = gauss(n)
        u = nystrom(green_kernel, np.ones_like, x, w, 1.0)
        krows.append({"rule": "Gauss-Legendre", "points": n, "largest_error": float(np.abs(u - exact(x)).max())})
    write(krows, OUT / "nystrom_kinked.parquet")
    love_kernel = lambda a, b: 1 / (PI * (1 + (a - b) ** 2))
    lrows = []
    for sign, c in (("plus", -1.0), ("minus", 1.0)):
        for n in (32, 64):
            x, w = gauss(n, -1.0, 1.0)
            u = nystrom(love_kernel, np.ones_like, x, w, c)
            at = lambda p: float(1 + c * (w * love_kernel(p, x) * u).sum())
            lrows.append({"sign": sign, "points": n, "u_at_0": at(0.0), "u_at_1": at(1.0), "u_at_minus_1": at(-1.0), "integral_of_u": float(w @ u)})
    write(lrows, OUT / "love.parquet")
    print(f"  Nystrom: smooth {[(r['points'], r['largest_error']) for r in srows]}; kinked {[(r['rule'][:4], r['points'], r['largest_error']) for r in krows]}; "
          f"Love {[(r['sign'], r['points'], r['u_at_0'], r['u_at_1']) for r in lrows]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Abel
    prow = []
    for p in (-0.5, 0.0, 0.5, 1.0, 2.0, 5.0):
        for x in (0.3, 1.0):
            v = abel(lambda t: t ** p, x)
            want_v = float(beta(0.5, p + 1)) * x ** (p + 0.5)
            prow.append({"power": p, "x": x, "value": v, "expected": want_v, "difference": v - want_v})
    write(prow, OUT / "abel_powers.parquet")
    qrow = []
    for x in (0.5, 1.0, 2.0):
        v = abel(lambda t: np.array([abel(np.cos, float(ti)) for ti in t]), x)
        qrow.append({"x": x, "abel_twice_of_cosine": v, "pi_times_sine": PI * math.sin(x), "difference": v - PI * math.sin(x)})
    write(qrow, OUT / "abel_squared.parquet")

    cyc = lambda t: (t + np.sin(t), 1 - np.cos(t), 1 + np.cos(t), np.sin(t))
    circ = lambda t: (4 * np.sin(t), 4 - 4 * np.cos(t), 4 * np.cos(t), 4 * np.sin(t))

    def by_motion(t_start):
        """The same time from the equation of motion on the cycloid: t'' = sin t (t'^2 - 1) / (2 (1 + cos t))."""
        ev = lambda s, y: y[0]
        ev.terminal, ev.direction = True, -1
        sol = solve_ivp(lambda s, y: [y[1], math.sin(y[0]) * (y[1] ** 2 - 1) / (2 * (1 + math.cos(y[0])))], [0, 50], [t_start, 0.0], method="DOP853", rtol=1e-13, atol=1e-14, events=ev)
        return float(sol.t_events[0][0])

    drow = []
    for hgt in (0.1, 0.5, 1.0, 1.5, 1.9):
        ts = math.acos(1 - hgt)
        tm = descent_time(cyc, ts)
        drow.append({"curve": "cycloid", "start": f"height {hgt}", "time": tm, "expected": PI, "difference": tm - PI, "by_the_equation_of_motion": by_motion(ts)})
    for deg in (10, 45, 90):
        th = math.radians(deg)
        tm = descent_time(circ, th)
        want_t = 2 * float(ellipk(math.sin(th / 2) ** 2))
        drow.append({"curve": "circle of radius 4", "start": f"{deg} degrees", "time": tm, "expected": want_t, "difference": tm - want_t, "by_the_equation_of_motion": None})
        x0, y0 = 4 * math.sin(th), 4 - 4 * math.cos(th)
        tm = descent_time(lambda t: (t * x0, t * y0, np.full_like(t, x0), np.full_like(t, y0)), 1.0)
        drow.append({"curve": "chord of that circle", "start": f"{deg} degrees", "time": tm, "expected": 4.0, "difference": tm - 4.0, "by_the_equation_of_motion": None})
    write(drow, OUT / "descent_times.parquet")

    ratios = {r["n"]: r["area_ratio_to_previous"] for r in load("data/special/sphere_constants.parquet")}
    areas = {r["n"]: r["area_of_unit_n_sphere"] for r in load("data/special/sphere_constants.parquet")}
    trow, irow = [], []
    for d in range(1, 7):
        a = (d - 2) / 2
        const = float(beta(0.5, d / 2))
        for y in (0.0, 0.3, 0.6, 0.9):
            v = abel_transform(lambda r, om: om ** a, y)
            want_v = const * (1 - y * y) ** ((d - 1) / 2)
            trow.append({"sphere_dim": d, "y": y, "transform_of_the_weight": v, "expected": want_v, "difference": v - want_v, "constant": const, "stop6_area_ratio": ratios[d]})
        if d >= 2:
            b = (d - 1) / 2
            for r in (0.0, 0.3, 0.6, 0.9):
                v = abel_inverse(lambda y, om: -2 * b * const * om ** (b - 1), r)
                want_v = (1 - r * r) ** a
                irow.append({"sphere_dim": d, "r": r, "recovered": v, "expected": want_v, "difference": v - want_v})
    write(trow, OUT / "abel_projections.parquet")
    write(irow, OUT / "abel_inversions.parquet")
    print(f"  Abel: powers {max(abs(r['difference']) for r in prow):.1e}; twice {max(abs(r['difference']) for r in qrow):.1e}; descent "
          f"{[(r['curve'][:5], r['start'], round(r['time'], 10)) for r in drow]}, motion {max(abs(r['time'] - r['by_the_equation_of_motion']) for r in drow if r['by_the_equation_of_motion']):.1e}; "
          f"projections {max(abs(r['difference']) for r in trow):.1e}; inversions {max(abs(r['difference']) for r in irow):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. layer potentials
    erow = []
    for a, b in ((2, 1), (3, 1), (1, 1)):
        _, _, _, K = ellipse_double_layer(a, b, 200)
        log.setdefault("ellipse_symmetry_error", {})[f"{a},{b}"] = float(np.abs(K - K.T).max())
        ev = np.linalg.eigvalsh((K + K.T) / 2)
        ev = ev[np.argsort(-np.abs(ev))]
        q = (a - b) / (a + b)
        for k in range(9):
            size = 0.5 * q ** ((k + 1) // 2)
            erow.append({"a": a, "b": b, "rank_by_size": k + 1, "eigenvalue": float(ev[k]), "expected_size": size, "difference_in_size": float(abs(ev[k]) - size),
                         "sum_with_partner": None if k == 0 else float(ev[k] + ev[k + 1 if k % 2 else k - 1]), "largest_of_the_rest": float(np.abs(ev[9:]).max())})
    write(erow, OUT / "ellipse_spectrum.parquet")
    pts = np.array([[0.0, 0.0], [1.0, 0.3], [-1.0, -0.4], [0.5, 0.5]])
    exact_u = np.exp(pts[:, 0]) * np.cos(pts[:, 1])
    drow2 = []
    for n in (16, 32, 64, 128):
        _, X, Nrm, K = ellipse_double_layer(2, 1, n)
        g = np.exp(X[:, 0]) * np.cos(X[:, 1])
        mu = np.linalg.solve(-0.5 * np.eye(n) + K, g)
        u = double_layer_potential(X, Nrm, mu, pts)
        for p, v, e in zip(pts, u, exact_u):
            drow2.append({"points_on_the_ellipse": n, "x": float(p[0]), "y": float(p[1]), "value": float(v), "exact": float(e), "error": float(abs(v - e))})
    write(drow2, OUT / "ellipse_dirichlet.parquet")
    geg = {(g["sphere_dim"], g["degree"]): g for g in load("data/special/gegenbauer.parquet")}
    srow2 = []
    for d in range(1, 7):
        for l in range(0, 13):
            g = geg[(d, l)]
            co = [float(Fraction(c)) for c in g["coefficients"]]
            if d == 1:
                val, want_v = circle_log_factor(co), (0.0 if l == 0 else 1 / (2 * l))
            else:
                val, want_v = sphere_single_layer_factor(d, co, areas[d - 1], areas[d]), 1 / (2 * l + d - 1)
            srow2.append({"sphere_dim": d, "degree": l, "factor": float(val), "expected": want_v, "difference": float(val - want_v), "harmonics_stop6": g["harmonics"]})
    write(srow2, OUT / "sphere_single_layer.parquet")
    print(f"  layers: ellipse {max(abs(r['difference_in_size']) for r in erow):.1e}, rest {max(r['largest_of_the_rest'] for r in erow if r['a'] == 1):.1e}; Dirichlet "
          f"{[(n, max(r['error'] for r in drow2 if r['points_on_the_ellipse'] == n)) for n in (16, 32, 64, 128)]}; spheres {max(abs(r['difference']) for r in srow2 if r['sphere_dim'] > 1):.1e}, "
          f"circle {max(abs(r['difference']) for r in srow2 if r['sphere_dim'] == 1):.1e} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Symm's equation on the regular polygons
    stop19 = {r["n"]: r for r in load("data/complex/polygon_maps.parquet")}
    shapes = load("data/coxeter/shapes.parquet")
    crow = []
    refl = np.diag([1.0, -1.0])
    for n in range(3, 13):
        rots = [np.array([[math.cos(2 * PI * k / n), -math.sin(2 * PI * k / n)], [math.sin(2 * PI * k / n), math.cos(2 * PI * k / n)]]) for k in range(n)]
        images = [R for R in rots] + [R @ refl for R in rots]
        corner = np.array([1.0, 0.0])
        mid = np.array([(1 + math.cos(2 * PI / n)) / 2, math.sin(2 * PI / n) / 2])
        side = 2 * math.sin(PI / n)
        res = {}
        for M in (300, 600):
            S = symm_polygon(corner, mid, images, M)
            sigma, cap = symm_solve(S)
            _, log_radius = symm_solve(S, np.log(np.linalg.norm(S["centres"], axis=1)))
            res[M] = (S, sigma, cap, math.exp(log_radius))
        S, sigma, cap, radius = res[600]
        sel = (S["distance"] > 1e-5 * side) & (S["distance"] < 1e-3 * side)
        slope = float(np.polyfit(np.log(S["distance"][sel]), np.log(sigma[sel]), 1)[0])
        formula = math.sin(PI / n) * math.gamma(1 / n) ** 2 / (2 * PI * math.gamma(2 / n))
        s1 = next(s for s in shapes if s["dim"] == 2 and s["vertices"] == n and s["regular"])
        P = coordinates(s1["shape"], 2)
        P = (P - P.mean(axis=0)) / np.linalg.norm(P[0] - P.mean(axis=0))
        crow.append({"n": n, "stop1_shape": s1["shape"], "panels_per_half_side": 600, "capacity": cap, "formula": formula, "relative_error": cap / formula - 1,
                     "capacity_with_half_the_panels": res[300][2], "conformal_radius": radius, "stop19_conformal_radius": stop19[n]["conformal_radius_of_unit_polygon"],
                     "relative_error_of_radius": radius / stop19[n]["conformal_radius_of_unit_polygon"] - 1, "conformal_radius_with_half_the_panels": res[300][3],
                     "radius_of_equal_area_stop1": math.sqrt(float(ConvexHull(P).volume) / PI), "corner_exponent": slope, "expected_exponent": -2 / (n + 2),
                     "panels_in_the_fit": int(sel.sum())})
    write(crow, OUT / "polygon_capacity.parquet")
    seg = {}
    for M in (300, 600):
        S = symm_polygon(np.array([-2.0, 0.0]), np.array([0.0, 0.0]), [np.eye(2), np.diag([-1.0, 1.0])], M)
        sigma, cap = symm_solve(S)
        sel = (S["distance"] > 4e-5) & (S["distance"] < 4e-3)
        seg[M] = {"length": 4.0, "panels_per_half": M, "capacity": cap, "expected": 1.0, "density_at_the_centre": float(sigma[-1]), "one_over_2_pi": 1 / (2 * PI),
                  "end_exponent": float(np.polyfit(np.log(S["distance"][sel]), np.log(sigma[sel]), 1)[0]), "expected_exponent": -0.5}
    write([seg[300], seg[600]], OUT / "segment_capacity.parquet")
    print(f"  Symm: capacity {[(r['n'], round(r['capacity'], 7), f'{r['relative_error']:.1e}') for r in crow]}; radius {[f'{r['relative_error_of_radius']:.1e}' for r in crow]}; "
          f"exponents {[(r['n'], round(r['corner_exponent'], 4)) for r in crow]}; segment {seg[600]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. the capacity of the five regular solids
    solids = [("tetrahedron", (12, 24, 48)), ("cube", (8, 16, 32)), ("octahedron", (12, 24, 48)), ("dodecahedron", (8, 16, 32)), ("icosahedron", (12, 24, 48))]
    lrow, crow2 = [], []
    for name, levels in solids:
        s1 = next(s for s in shapes if s["dim"] == 3 and s["name"] == name)
        X = coordinates(s1["shape"], 3)
        X = X - X.mean(axis=0)
        edge = min(float(np.linalg.norm(X[0] - X[k])) for k in range(1, len(X)))
        X = X / edge
        assert abs(float(np.linalg.norm(X[0])) - s1["circumradius"]) < 1e-9
        meas = solid_measures(X)
        caps = []
        for m in levels:
            ts = time.time()
            r = solid_capacity(X, m)
            caps.append(r)
            lrow.append({"solid": name, "cuts_per_edge": m, "panels": r["panels"], "unknowns": r["orbits"], "symmetries": r["group_order"], "capacity": r["capacity"],
                         "face_centre_density_over_mean": r["face_centre_density_over_mean"], "largest_density_over_mean": r["largest_density_over_mean"], "seconds": round(time.time() - ts, 1)})
        c1, c2, c3 = (r["capacity"] for r in caps)
        extra = c3 - (c3 - c2) ** 2 / ((c3 - c2) - (c2 - c1))
        rv, rs, rm = (3 * meas["volume"] / (4 * PI)) ** (1 / 3), math.sqrt(meas["area"] / (4 * PI)), meas["mean_curvature"] / (4 * PI)
        crow2.append({"solid": name, "stop1_shape": s1["shape"], "faces": meas["faces"], "capacity": extra, "capacity_on_the_finest_panels": c3,
                      "observed_order": math.log2((c2 - c1) / (c3 - c2)), "volume_radius": rv, "surface_radius": rs, "mean_curvature_radius": rm,
                      "inradius": meas["inradius"], "circumradius": meas["circumradius"], "stop1_circumradius": s1["circumradius"],
                      "capacity_over_volume_radius": extra / rv, "capacity_over_surface_radius": extra / rs, "capacity_over_mean_curvature_radius": extra / rm,
                      "face_centre_density_over_mean": caps[-1]["face_centre_density_over_mean"]})
        print(f"  {name}: {[(r['cuts_per_edge'], r['panels'], r['unknowns'], round(r['capacity'], 6), r['seconds']) for r in lrow[-3:]]} -> {extra:.6f} "
              f"(order {crow2[-1]['observed_order']:.2f}); radii {rv:.5f} {rs:.5f} {rm:.5f} [{time.time() - t0:.0f}s]", flush=True)
    # one finer level for the least round solid, as a check on the extrapolation (the table of capacities keeps the three levels above)
    s1 = next(s for s in shapes if s["dim"] == 3 and s["name"] == "tetrahedron")
    X = coordinates(s1["shape"], 3)
    X = (X - X.mean(axis=0)) / min(float(np.linalg.norm(X[0] - X[k])) for k in range(1, len(X)))
    ts = time.time()
    r = solid_capacity(X, 96)
    lrow.append({"solid": "tetrahedron", "cuts_per_edge": 96, "panels": r["panels"], "unknowns": r["orbits"], "symmetries": r["group_order"], "capacity": r["capacity"],
                 "face_centre_density_over_mean": r["face_centre_density_over_mean"], "largest_density_over_mean": r["largest_density_over_mean"], "seconds": round(time.time() - ts, 1)})
    c1, c2, c3 = (x["capacity"] for x in lrow if x["solid"] == "tetrahedron" and x["cuts_per_edge"] in (24, 48, 96))
    log["tetrahedron_check"] = {"capacity_from_cuts_12_24_48": crow2[0]["capacity"], "capacity_from_cuts_24_48_96": c3 - (c3 - c2) ** 2 / ((c3 - c2) - (c2 - c1)),
                                "order_from_cuts_24_48_96": math.log2((c2 - c1) / (c3 - c2)), "capacity_at_96_cuts": c3}
    print(f"  tetrahedron check: {log['tetrahedron_check']} [{time.time() - t0:.0f}s]", flush=True)
    write(lrow, OUT / "solid_capacity_levels.parquet")
    write(crow2, OUT / "solid_capacities.parquet")

    # ---- 7. equations on a half-line
    hrow, xrow = [], []
    for name in ("exponential", "exponential integral", "gaussian"):
        for w in (0.5, 0.9):
            value, cells = half_line(name, w)
            hrow.append({"kernel": name, "w": w, "cells": cells, "value_at_the_wall": float(value(0.0)[0]), "one_over_sqrt_1_minus_w": 1 / math.sqrt(1 - w),
                         "value_at_60": float(value(60.0)[0]), "one_over_1_minus_w": 1 / (1 - w)})
            if name == "exponential":
                s = math.sqrt(1 - w)
                for x in (0.5, 1.0, 2.0, 5.0):
                    ex = (1 - (1 - s) * math.exp(-s * x)) / s ** 2
                    xrow.append({"w": w, "x": x, "value": float(value(x)[0]), "exact": ex, "relative_difference": float(value(x)[0]) / ex - 1})
    write(hrow, OUT / "half_line.parquet")
    write(xrow, OUT / "half_line_exponential.parquet")
    trow2 = []
    th = 2 * PI * np.arange(4096) / 4096
    for steps, sym in (("+-1", lambda w: {0: 1.0, 1: -w / 2, -1: -w / 2}), ("+-1, +-2", lambda w: {0: 1.0, 1: -w / 4, -1: -w / 4, 2: -w / 4, -2: -w / 4})):
        for w in (0.5, 0.9):
            co = sym(w)
            x = np.linalg.solve(toeplitz(co, 2000), np.ones(2000))
            G_det = math.exp(np.linalg.slogdet(toeplitz(co, 400))[1] - np.linalg.slogdet(toeplitz(co, 399))[1])
            G_log = math.exp(float(np.mean(np.log(sum(a * np.cos(m * th) for m, a in co.items())))))
            r_in = (1 - math.sqrt(1 - w * w)) / w
            trow2.append({"steps": steps, "w": w, "size": 2000, "first_entry": float(x[0]), "one_over_sqrt_G_times_1_minus_w": 1 / math.sqrt(G_det * (1 - w)),
                          "G_from_determinants": G_det, "G_from_the_mean_logarithm": G_log, "middle_entry": float(x[1000]), "one_over_1_minus_w": 1 / (1 - w),
                          "closed_form": (1 - r_in) / (1 - w) if steps == "+-1" else None})
    write(trow2, OUT / "toeplitz_wall.parquet")
    frow2, mrow = [], []
    for w in (0.5, 0.9, 1.0):
        m, q, H, last = h_function(w)
        for mu in (0.1, 0.5, 1.0):
            a, b = h_value(w, m, q, H, mu), h_by_factorisation(w, mu)
            frow2.append({"w": w, "m": mu, "from_the_equation": a, "from_the_factorisation": b, "difference": a - b})
        a0, a1, a2 = float(q @ H), float(q @ (m * H)), float(q @ (m * m * H))
        residual = float(np.abs(H * (1 - (w / 2) * m * ((q * H)[None, :] / (m[:, None] + m[None, :])).sum(axis=1)) - 1).max())
        mrow.append({"w": w, "integral": a0, "expected_integral": 2 / w * (1 - math.sqrt(1 - w)), "first_moment": a1, "second_moment": a2, "second_over_first": a2 / a1,
                     "h_at_1": h_value(w, m, q, H, 1.0), "one_over_h_at_a_million": 1 / h_value(w, m, q, H, 1e6), "sqrt_1_minus_w": math.sqrt(1 - w),
                     "last_newton_step": last, "residual_of_the_original_equation": residual, "points": len(m)})
    write(frow2, OUT / "h_function.parquet")
    write(mrow, OUT / "h_moments.parquet")
    print(f"  half-line: {[(r['kernel'][:5], r['w'], round(r['value_at_the_wall'], 7), round(r['value_at_60'], 7)) for r in hrow]}; exponential {max(abs(r['relative_difference']) for r in xrow):.1e}; "
          f"Toeplitz {[(r['steps'], r['w'], r['first_entry'], r['one_over_sqrt_G_times_1_minus_w']) for r in trow2]}; H {[(r['w'], r['m'], f'{r['difference']:.1e}') for r in frow2]}; "
          f"moments {mrow} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
