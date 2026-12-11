"""Stop 26 build: ordinary differential equations. Sturm-Liouville problems, monodromy of the hypergeometric equation,
Mathieu's band edges, Picard's iteration and blow-up, van der Pol's cycle, a boundary layer, curves from curvature.
Writes data/ode/."""
from __future__ import annotations

import cmath
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import solve_bvp, solve_ivp
from scipy.special import ai_zeros, mathieu_a, mathieu_b

from atlas.ode import (band_edge, blow_up, circle_fit, dirichlet_levels, eigenvalue_distance, first_zero, frenet, gegenbauer_operator, hypergeometric_monodromy,
                       mathieu_trace, padd, picard, pmul, projective_group_order, sign_changes, van_der_pol)
from atlas.quantum import radial_levels

OUT = Path("data/ode")
PI = math.pi


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- 1. Sturm-Liouville
    srow = []
    for name, q in (("0", lambda t: 0 * t), ("exp(x)", np.exp)):
        nodes, lam, vec, imag = dirichlet_levels(q)
        log.setdefault("string_imaginary_parts", {})[name] = imag
        for n in range(1, 21):
            srow.append({"potential": name, "n": n, "level": float(lam[n - 1]), "n_squared_pi_squared": n * n * PI ** 2,
                         "difference": float(lam[n - 1] - n * n * PI ** 2), "zeros_inside": sign_changes(vec[:, n - 1])})
    write(srow, OUT / "string_levels.parquet")
    geg = {(g["sphere_dim"], g["degree"]): g for g in load("data/special/gegenbauer.parquet")}
    grow, irow = [], []
    for d in range(1, 7):
        ev, imag = gegenbauer_operator(d)
        for l in range(0, 13):
            want = geg[(d, l)]["eigenvalue"]
            near = float(ev[np.argmin(np.abs(ev - want))])
            grow.append({"sphere_dim": d, "degree": l, "eigenvalue": near, "stop6_eigenvalue": want, "difference": near - want, "largest_imaginary_part": imag})
        roots = {l: np.sort(np.roots([float(Fraction(c)) for c in geg[(d, l)]["coefficients"]][::-1]).real) for l in range(1, 13)}
        for l in range(1, 12):
            lo, hi = roots[l], roots[l + 1]
            ok = bool(np.all(hi[:-1] < lo) and np.all(lo < hi[1:]))
            irow.append({"sphere_dim": d, "degree": l, "interlace": ok, "smallest_gap": float(min(np.min(lo - hi[:-1]), np.min(hi[1:] - lo)))})
    write(grow, OUT / "gegenbauer_levels.parquet")
    write(irow, OUT / "interlacing.parquet")
    lev = radial_levels(lambda r: r / 2, 0, 25.0, 200, 3)
    zeros = -ai_zeros(3)[0]
    arow = [{"n": n + 1, "level": 2 * lev[n][0], "airy_zero_from_scipy": float(zeros[n]), "rule": (3 * PI * (4 * n + 3) / 8) ** (2 / 3),
             "rule_relative_error": abs((3 * PI * (4 * n + 3) / 8) ** (2 / 3) / float(zeros[n]) - 1), "imaginary_part": lev[n][2]} for n in range(3)]
    write(arow, OUT / "airy_levels.parquet")
    print(f"  Sturm-Liouville: string {max(abs(r['difference']) for r in srow if r['potential'] == '0' and r['n'] <= 10):.1e}; exp "
          f"{[(r['n'], round(r['difference'], 5)) for r in srow if r['potential'] == 'exp(x)' and r['n'] in (1, 5, 10, 20)]}, zeros "
          f"{[r['zeros_inside'] for r in srow if r['potential'] == 'exp(x)'][:10]}; Gegenbauer {max(abs(r['difference']) for r in grow):.1e}; interlacing "
          f"{sum(r['interlace'] for r in irow)} of {len(irow)}; Airy {[(r['level'], r['airy_zero_from_scipy']) for r in arow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. monodromy of the hypergeometric equation
    binary = {b["finite_type"]: b["group_order"] for b in load("data/algebraic/binary_groups.parquet") if b["finite_type"] in ("E6", "E7", "E8")}
    mirror = {s["name"]: s["largest_constructing_group_order"] for s in load("data/coxeter/shapes.parquet") if s["dim"] == 3 and s["name"] in ("tetrahedron", "octahedron", "icosahedron")}
    solid_of = {"E6": "tetrahedron", "E7": "octahedron", "E8": "icosahedron"}
    cases = [("1/2,1/3,1/3", (2, 3, 3), "E6"), ("1/2,1/3,1/4", (2, 3, 4), "E7"), ("1/2,1/3,1/5", (2, 3, 5), "E8"), ("1/2,1/2,1/3", (2, 2, 3), None),
             ("1/2,1/2,1/4", (2, 2, 4), None), ("1/2,1/2,1/5", (2, 2, 5), None), ("1/2,1/3,1/7", (2, 3, 7), None)]
    mrow = []
    unit = lambda x: cmath.exp(2j * PI * x)
    for label, (p, q_, r), etype in cases:
        l, m, n = 1 / p, 1 / q_, 1 / r
        a, b, c = (1 - l - m + n) / 2, (1 - l - m - n) / 2, 1 - l
        M0, M1 = hypergeometric_monodromy(a, b, c, 0.0), hypergeometric_monodromy(a, b, c, 1.0)
        P = M0 @ M1
        order = projective_group_order([M0, M1])
        mrow.append({"exponent_differences": label, "a": a, "b": b, "c": c,
                     "eigenvalue_error_at_0": eigenvalue_distance(M0, [1, unit(1 - c)]), "eigenvalue_error_at_1": eigenvalue_distance(M1, [1, unit(c - a - b)]),
                     "eigenvalue_error_of_the_product": min(eigenvalue_distance(P, [unit(-a), unit(-b)]), eigenvalue_distance(P, [unit(a), unit(b)])),
                     "group_order_up_to_scalars": order, "more_than_2000": order is None, "solid": solid_of.get(etype),
                     "stop1_reflection_group_order": mirror[solid_of[etype]] if etype else None, "stop13_binary_order": binary.get(etype), "determinant_of_M0": abs(np.linalg.det(M0)), "determinant_of_M1": abs(np.linalg.det(M1))})
    write(mrow, OUT / "monodromy.parquet")
    M0, M1 = hypergeometric_monodromy(0.5, 0.5, 1.0, 0.0), hypergeometric_monodromy(0.5, 0.5, 1.0, 1.0)
    I2 = np.eye(2)
    erow = [{"a": 0.5, "b": 0.5, "c": 1.0, "trace_M0": float(np.trace(M0).real), "trace_M1": float(np.trace(M1).real), "trace_M0_M1": float(np.trace(M0 @ M1).real),
             "largest_imaginary_part_of_the_traces": float(max(abs(np.trace(X).imag) for X in (M0, M1, M0 @ M1))),
             "square_of_M0_minus_1": float(np.abs((M0 - I2) @ (M0 - I2)).max()), "square_of_M1_minus_1": float(np.abs((M1 - I2) @ (M1 - I2)).max()),
             "M0_minus_1": float(np.abs(M0 - I2).max()), "M1_minus_1": float(np.abs(M1 - I2).max()),
             "group_order_up_to_scalars": projective_group_order([M0, M1])}]
    write(erow, OUT / "elliptic_monodromy.parquet")
    print(f"  monodromy: {[(r['exponent_differences'], r['group_order_up_to_scalars'], f'{max(r['eigenvalue_error_at_0'], r['eigenvalue_error_at_1'], r['eigenvalue_error_of_the_product']):.0e}') for r in mrow]}; "
          f"elliptic {erow[0]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Mathieu
    brackets = {1.0: [("a0", 2, -1.0, -0.3), ("b1", -2, -0.3, 0.5), ("a1", -2, 1.0, 2.5), ("b2", 2, 3.0, 4.1), ("a2", 2, 4.1, 5.0)],
                0.1: [("a0", 2, -0.5, 0.3), ("b1", -2, 0.5, 0.95), ("a1", -2, 1.0, 1.5)]}
    series = {"a0": lambda q: -q ** 2 / 2 + 7 * q ** 4 / 128, "b1": lambda q: 1 - q - q ** 2 / 8 + q ** 3 / 64 - q ** 4 / 1536,
              "a1": lambda q: 1 + q - q ** 2 / 8 - q ** 3 / 64 - q ** 4 / 1536}
    lib = {"a0": lambda q: mathieu_a(0, q), "b1": lambda q: mathieu_b(1, q), "a1": lambda q: mathieu_a(1, q), "b2": lambda q: mathieu_b(2, q), "a2": lambda q: mathieu_a(2, q)}
    mrow2 = []
    for q, items in brackets.items():
        for name, target, lo, hi in items:
            edge = band_edge(q, target, lo, hi)
            mrow2.append({"q": q, "edge": name, "a": edge, "trace_there": target, "trace_just_below": mathieu_trace(edge - 1e-3, q), "trace_just_above": mathieu_trace(edge + 1e-3, q),
                          "from_scipy": float(lib[name](q)), "series_in_q": float(series[name](q)) if name in series else None})
    write(mrow2, OUT / "mathieu_edges.parquet")
    strow = [{"a": -0.3, "q": q, "trace": mathieu_trace(-0.3, q), "two_cosh_pi_sqrt_minus_a": 2 * math.cosh(PI * math.sqrt(0.3)) if q == 0 else None,
              "stable": abs(mathieu_trace(-0.3, q)) < 2} for q in (0.0, 0.5, 1.0, 1.5)]
    write(strow, OUT / "mathieu_stability.parquet")
    print(f"  Mathieu: {[(r['q'], r['edge'], round(r['a'], 8), round(r['from_scipy'], 8)) for r in mrow2]}; stability {[(r['q'], round(r['trace'], 4)) for r in strow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Picard, blow-up, non-uniqueness
    prow = []
    for k, y in enumerate(picard(lambda y: y, 1, 10), start=1):
        prow.append({"equation": "y' = y, y(0) = 1", "step": k, "coefficients": [str(c) for c in y], "is_the_series_cut_off": y == [Fraction(1, math.factorial(j)) for j in range(k + 1)]})
    for k, y in enumerate(picard(lambda y: padd([Fraction(1)], pmul(y, y)), 0, 3), start=1):
        prow.append({"equation": "y' = 1 + y^2, y(0) = 0", "step": k, "coefficients": [str(c) for c in y], "is_the_series_cut_off": None})
    write(prow, OUT / "picard.parquet")
    brow = []
    for y0 in (0.5, 1.0, 2.0):
        v = blow_up(lambda x, y: y * y, lambda x, v: -1.0, y0, 0.0)
        brow.append({"equation": "y' = y^2", "start": y0, "blows_up_at": v, "expected": 1 / y0, "by_the_linear_equation": None})
    brow.append({"equation": "y' = 1 + y^2", "start": 0.0, "blows_up_at": blow_up(lambda x, y: 1 + y * y, lambda x, v: -(v * v + 1), 0.0, 0.5), "expected": PI / 2, "by_the_linear_equation": None})
    brow.append({"equation": "y' = x^2 + y^2", "start": 0.0, "blows_up_at": blow_up(lambda x, y: x * x + y * y, lambda x, v: -(x * x * v * v + 1), 0.0, 1.0), "expected": 2.003147,
                 "by_the_linear_equation": first_zero(2)})
    brow.append({"equation": "y' = x + y^2", "start": 0.0, "blows_up_at": blow_up(lambda x, y: x + y * y, lambda x, v: -(x * v * v + 1), 0.0, 1.0), "expected": 1.986352,
                 "by_the_linear_equation": first_zero(1)})
    write(brow, OUT / "blow_up.parquet")
    urow = []
    for start in (0.0, 1e-12, 1e-8, 1e-4):
        val = float(solve_ivp(lambda t, y: [math.sqrt(abs(y[0]))], [0, 2], [start], method="DOP853", rtol=1e-13, atol=1e-18).y[0, -1])
        urow.append({"start": start, "value_at_2": val, "formula": (1 + math.sqrt(start)) ** 2 if start > 0 else None, "other_solution_from_0": 1.0 if start == 0 else None})
    write(urow, OUT / "nonuniqueness.parquet")
    print(f"  Picard {sum(bool(r['is_the_series_cut_off']) for r in prow)} of 10, third iterate {prow[-1]['coefficients']}; blow-up {[(r['equation'], r['start'], r['blows_up_at'], r['by_the_linear_equation']) for r in brow]}; "
          f"non-uniqueness {[(r['start'], r['value_at_2']) for r in urow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. van der Pol
    vrow = []
    for m, t_end, method, rtol, atol in ((0.1, 300.0, "DOP853", 1e-12, 1e-14), (1.0, 150.0, "DOP853", 1e-12, 1e-14), (10.0, 150.0, "Radau", 1e-9, 1e-11),
                                         (100.0, 900.0, "Radau", 1e-9, 1e-11), (1000.0, 5200.0, "Radau", 1e-9, 1e-11)):
        ts = time.time()
        r = van_der_pol(m, t_end, method, rtol, atol)
        vrow.append({"m": m, "method": method, "period": r["period"], "previous_period": r["previous_period"], "amplitude": r["amplitude"], "steps": r["steps"],
                     "small_m_formula": 2 * PI * (1 + m * m / 16), "large_m_formula": (3 - 2 * math.log(2)) * m + 3 * 2.33810741 * m ** (-1 / 3), "seconds": round(time.time() - ts, 1)})
    write(vrow, OUT / "van_der_pol.parquet")
    frow = []
    for method in ("RK45", "Radau"):
        ts = time.time()
        r = van_der_pol(100.0, 330.0, method, 1e-6, 1e-9)
        frow.append({"m": 100.0, "time": 330.0, "method": method, "steps": r["steps"], "period": r["period"], "seconds": round(time.time() - ts, 1)})
    write(frow, OUT / "stiffness.parquet")
    print(f"  van der Pol: {[(r['m'], round(r['period'], 6), round(r['amplitude'], 5), r['steps'], r['seconds']) for r in vrow]}; steps {[(r['method'], r['steps'], r['seconds']) for r in frow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. a boundary layer
    lrow = []
    for eps in (0.01, 0.001, 0.0001):
        r1, r2 = (-1 + math.sqrt(1 - 4 * eps)) / (2 * eps), (-1 - math.sqrt(1 - 4 * eps)) / (2 * eps)
        x = np.unique(np.concatenate([np.linspace(0, 1, 20001), np.geomspace(1e-9, 1, 6000)]))
        exact = (np.exp(r1 * (x - 1)) - np.exp(r2 * x - r1)) / (1 - math.exp(r2 - r1))
        matched = np.exp(1 - x) - np.exp(1 - x / eps)
        diff = np.abs(exact - matched)
        k = int(np.argmax(diff))
        lrow.append({"eps": eps, "largest_difference": float(diff[k]), "largest_difference_over_eps": float(diff[k] / eps), "at_x_over_eps": float(x[k] / eps),
                     "outer_solution_error_at_0": float(abs(math.e - exact[0]))})
    write(lrow, OUT / "boundary_layer.parquet")
    eps = 0.01
    r1, r2 = (-1 + math.sqrt(1 - 4 * eps)) / (2 * eps), (-1 - math.sqrt(1 - 4 * eps)) / (2 * eps)
    mesh = np.unique(np.concatenate([np.linspace(0, 1, 201), np.geomspace(1e-5, 1, 200)]))
    sol = solve_bvp(lambda x, y: np.vstack([y[1], -(y[1] + y[0]) / eps]), lambda ya, yb: np.array([ya[0], yb[0] - 1]), mesh, np.vstack([mesh, np.ones_like(mesh)]), tol=1e-10, max_nodes=200000)
    xs = np.linspace(0, 1, 1001)
    log["boundary_value_solver"] = {"eps": eps, "converged": bool(sol.success), "nodes": int(sol.x.size),
                                    "largest_difference_from_the_exact_formula": float(np.abs(sol.sol(xs)[0] - (np.exp(r1 * (xs - 1)) - np.exp(r2 * xs - r1)) / (1 - math.exp(r2 - r1))).max())}
    print(f"  boundary layer: {[(r['eps'], round(r['largest_difference_over_eps'], 4), round(r['at_x_over_eps'], 2)) for r in lrow]}; solver {log['boundary_value_solver']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 7. curves from curvature and torsion
    kap, tau = 1.0, 0.5
    w = math.sqrt(kap ** 2 + tau ** 2)
    turn = 2 * PI / w
    s = np.linspace(0, 3 * turn, 3001)
    Y = frenet(lambda s: kap, lambda s: tau, 0.0, 3 * turn, s)
    R, T, B = Y[:, :3], Y[:, 3:6], Y[:, 9:12]
    darboux = tau * T + kap * B
    axis = darboux[0] / np.linalg.norm(darboux[0])
    e1 = np.cross(axis, [0.3, 0.5, 0.8])
    e1 = e1 / np.linalg.norm(e1)
    e2 = np.cross(axis, e1)
    _, _, radius = circle_fit(R @ e1, R @ e2)
    crow = [{"curve": "helix (curvature 1, torsion 1/2)", "quantity": "radius of the cylinder", "value": radius, "expected": kap / w ** 2},
            {"curve": "helix (curvature 1, torsion 1/2)", "quantity": "advance along the axis per turn", "value": float((R[1000] - R[0]) @ axis), "expected": 2 * PI * tau / w ** 2},
            {"curve": "helix (curvature 1, torsion 1/2)", "quantity": "largest change of the Darboux vector", "value": float(np.abs(darboux - darboux[0]).max()), "expected": 0.0},
            {"curve": "helix (curvature 1, torsion 1/2)", "quantity": "largest distance from the fitted cylinder", "value": float(np.abs(np.hypot(*(np.array([R @ e1, R @ e2]) - np.array(circle_fit(R @ e1, R @ e2)[:2])[:, None])) - radius).max()), "expected": 0.0}]
    pts = np.array([10.0, 20.0, 30.0, 40.0])
    Y = frenet(lambda s: s, lambda s: 0.0, 0.0, 40.0, pts)
    for sv, y in zip(pts, Y):
        crow.append({"curve": "Euler's spiral (curvature s)", "quantity": f"x - sin(s^2/2)/s at s = {sv:g}", "value": float(y[0] - math.sin(sv * sv / 2) / sv), "expected": math.sqrt(PI) / 2})
        crow.append({"curve": "Euler's spiral (curvature s)", "quantity": f"y + cos(s^2/2)/s at s = {sv:g}", "value": float(y[1] + math.cos(sv * sv / 2) / sv), "expected": math.sqrt(PI) / 2})
    pts = np.array([2.0, 10.0, 50.0, 100.0])
    Y = frenet(lambda s: 1 / s, lambda s: 0.0, 1.0, 100.0, pts)
    for sv, y in zip(pts, Y):
        z = (sv ** (1 + 1j) - 1) / (1 + 1j)
        crow.append({"curve": "logarithmic spiral (curvature 1/s)", "quantity": f"distance from (s^(1+i) - 1)/(1 + i) at s = {sv:g}", "value": float(abs(complex(y[0], y[1]) - z)), "expected": 0.0})
    write(crow, OUT / "curves.parquet")
    print(f"  curves: {[(r['quantity'][:28], r['value'], r['expected']) for r in crow]} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
