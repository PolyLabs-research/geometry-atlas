"""Stop 52 build: numerical analysis. Writes data/numerics/."""
from __future__ import annotations

import json
import math
import time
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.numerics import (barycentric, chebyshev_nodes, conjugate_gradient, equispaced_nodes, hilbert_inverse, hilbert_kappa1, kepler, lebesgue,
                            monomial_errors, newton_basins, newton_secant, orders)
from atlas.oprog import adjacency, edge_graph

OUT = Path("data/numerics")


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
    OUT.mkdir(parents=True, exist_ok=True)
    exp = json.load(open("data/expected/stop-52.json"))
    shapes = {s["name"]: s for s in pq.read_table("data/coxeter/shapes.parquet").to_pylist() if s["name"]}

    # ---- 1. quadrature
    grow = []
    for n in exp["N1"]["gauss_legendre_n"]:
        x, w = np.polynomial.legendre.leggauss(n)
        errs = [abs(float(w @ x ** k) - (2 / (k + 1) if k % 2 == 0 else 0.0)) for k in range(2 * n + 1)]
        grow.append({"n": n, "largest_error_up_to_2n_minus_1": max(errs[:2 * n]), "error_at_2n": errs[2 * n]})
    write(grow, OUT / "gauss_legendre.parquet")
    drow = []
    for name, v in exp["N1"]["designs_stop43"].items():
        X = coordinates(shapes[name]["shape"], v["dim"])
        X = X - X.mean(axis=0)
        X = X / np.linalg.norm(X, axis=1)[:, None]
        me = monomial_errors(X, v["strength"] + 1)
        drow.append({"polytope": name, "dim": v["dim"], "stop43_strength": v["strength"], "largest_error_up_to_t": max(me[m] for m in range(v["strength"] + 1)),
                     "largest_error_at_t_plus_1": me[v["strength"] + 1], "errors_by_degree": json.dumps({str(k): val for k, val in me.items()})})
    write(drow, OUT / "sphere_rules.parquet")
    print(f"  quadrature done [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. conjugate gradients
    rng = np.random.default_rng(52)
    crow = []
    for name, v in exp["N2"]["graphs_stop41"].items():
        X = coordinates(v["shape"], shapes[name]["dim"])
        pairs, _ = edge_graph(X)
        A = adjacency(len(X), pairs).toarray()
        L = np.diag(A.sum(1)) - A + exp["N2"]["shift"] * np.eye(len(X))
        b = rng.standard_normal(len(X))
        m = v["distinct"]
        res = conjugate_gradient(L, b, m + 2)
        distinct = len({round(float(x), 6) for x in np.linalg.eigvalsh(L)})
        crow.append({"graph": name, "corners": len(X), "stop41_distinct": m, "distinct_here": distinct, "residual_at_m_minus_1": res[m - 1], "residual_at_m": res[m],
                     "residuals": json.dumps(res), "condition": float(np.linalg.cond(L))})
    write(crow, OUT / "conjugate_gradients.parquet")
    print(f"  CG: {[(r['graph'], r['stop41_distinct'], f'{r['residual_at_m_minus_1']:.1e}', f'{r['residual_at_m']:.1e}') for r in crow][:6]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Newton, secant, basins
    root, ne, se = newton_secant()
    log["root_60_digits"] = str(root)[:62]
    orow = []
    for method, errs in (("Newton", ne), ("secant", se)):
        for k, q, lg in orders(errs):
            orow.append({"method": method, "step": k, "order_estimate": q, "log10_next_error": lg})
    write(orow, OUT / "orders.parquet")
    for method in ("Newton", "secant"):
        last = [r for r in orow if r["method"] == method and r["log10_next_error"] > -500]
        log[f"{method}_order_at_last_step_above_1e-500"] = last[-1]["order_estimate"]
        log[f"{method}_that_step"] = last[-1]["step"]
    pts, shares, fail = newton_basins()
    log.update({"basin_points": pts, "basin_shares": shares, "basin_unconverged": fail})
    print(f"  orders: Newton {log['Newton_order_at_last_step_above_1e-500']:.6f}, secant {log['secant_order_at_last_step_above_1e-500']:.6f}; basins {shares} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. interpolation
    f = lambda x: 1 / (1 + 25 * x * x)
    xg = np.linspace(-1, 1, 20001)
    irow = []
    for n in range(2, 101, 2):
        xn, w = chebyshev_nodes(n)
        irow.append({"nodes": "Chebyshev", "n": n, "max_error": float(np.abs(barycentric(xn, w, f(xn), xg) - f(xg)).max())})
    for n in (10, 20, 30, 40):
        xn, w = equispaced_nodes(n)
        irow.append({"nodes": "equally spaced", "n": n, "max_error": float(np.abs(barycentric(xn, w, f(xn), xg) - f(xg)).max())})
    write(irow, OUT / "interpolation.parquet")
    sel = [r for r in irow if r["nodes"] == "Chebyshev" and 20 <= r["n"] <= 100]
    log["chebyshev_slope"] = float(np.polyfit([r["n"] for r in sel], np.log([r["max_error"] for r in sel]), 1)[0])
    lrow = []
    x10 = np.linspace(-1, 1, 10001)
    for n in range(1, 201):
        xn, w = chebyshev_nodes(n)
        at1 = float(lebesgue(xn, w, np.array([1.0]))[0])
        grid = x10[np.abs(x10[:, None] - xn[None, :]).min(1) > 1e-12]
        lrow.append({"n": n, "lebesgue_at_1": at1, "grid_max": float(lebesgue(xn, w, grid).max()), "minus_2_over_pi_ln": at1 - 2 / math.pi * math.log(n + 1)})
    write(lrow, OUT / "lebesgue.parquet")
    print(f"  interpolation: slope {log['chebyshev_slope']:.6f} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Kepler
    krow = []
    e = exp["N5"]["eccentricity"]
    for method in ("rk4", "leapfrog"):
        for N in (200, 400, 800, 1600):
            ends, _ = kepler(e, N, 1, method)
            krow.append({"method": method, "steps_per_period": N, "position_error": math.hypot(ends[0][0] - (1 - e), ends[0][1])})
    write(krow, OUT / "kepler_order.parquet")
    erow = []
    for method in ("rk4", "leapfrog"):
        _, em = kepler(e, 200, 1000, method)
        erow += [{"method": method, "period": i + 1, "largest_energy_error": v} for i, v in enumerate(em)]
    write(erow, OUT / "kepler_energy.parquet")
    print(f"  Kepler done [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. Hilbert
    hrow = []
    for n in range(1, 9):
        H = [[Fraction(1, i + j - 1) for j in range(1, n + 1)] for i in range(1, n + 1)]
        I = hilbert_inverse(n)
        ok = all(sum(H[i][k] * I[k][j] for k in range(n)) == (1 if i == j else 0) for i in range(n) for j in range(n))
        hrow.append({"n": n, "inverse_checked": ok, "kappa1": str(hilbert_kappa1(n)), "kappa1_float": float(hilbert_kappa1(n))})
    for n in (10, 20, 30, 40, 50, 60, 61):
        hrow.append({"n": n, "inverse_checked": None, "kappa1": str(hilbert_kappa1(n)), "kappa1_float": float(hilbert_kappa1(n))})
    write(hrow, OUT / "hilbert.parquet")
    log["hilbert_ratio_61_60"] = float(hilbert_kappa1(61) / hilbert_kappa1(60))

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
