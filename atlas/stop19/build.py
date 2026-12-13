"""Stop 19 build: conformal maps onto regular polygons, zeros of polynomials, the zeta function and its zeros,
the explicit formula against the table of primes, monodromy and genus of algebraic functions.

  uv run python -m atlas.stop19.build

Reads data/coxeter, data/fields, and Michael's table of primes (read-only). Writes data/complex/*.parquet.
"""
import cmath
import json
import math
import os
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.special import gamma

from atlas.complexvar import (Z, exact_branch_polynomial, in_convex_hull, log_derivative, mahler_measure, monodromy, polygon_map, polygon_radius_by_quadrature,
                              polygon_radius_formula, winding_number, zeros_by_argument, zeros_on_line, zeta)
from atlas.fieldtheory import closure, cycle_type

OUT = Path("data/complex")
PRIMES = Path(os.environ.get("PRIMES_DATA", "data/external/primes")) / "primes-0000.parquet"  # not in the repository (README, Running)
LEHMER = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
CURVES = {"y^2 = x^3 - x": ({(0, 2): 1, (3, 0): -1, (1, 0): 1}, 2), "y^2 = x^5 - x": ({(0, 2): 1, (5, 0): -1, (1, 0): 1}, 2),
          "y^2 = x^6 - 1": ({(0, 2): 1, (6, 0): -1, (0, 0): 1}, 2), "y^2 = x^7 - 1": ({(0, 2): 1, (7, 0): -1, (0, 0): 1}, 2),
          "y^3 = x^4 - 1": ({(0, 3): 1, (4, 0): -1, (0, 0): 1}, 3), "x^3 y + y^3 + x = 0": ({(3, 1): 1, (0, 3): 1, (1, 0): 1}, 3),
          "x^3 + y^3 = 1": ({(0, 3): 1, (3, 0): 1, (0, 0): -1}, 3), "x^4 + y^4 = 1": ({(0, 4): 1, (4, 0): 1, (0, 0): -1}, 4),
          "x^5 + y^5 = 1": ({(0, 5): 1, (5, 0): 1, (0, 0): -1}, 5), "y^5 - y = x": ({(0, 5): 1, (0, 1): -1, (1, 0): -1}, 5),
          "T5(y) = x": ({(0, 5): 16, (0, 3): -20, (0, 1): 5, (1, 0): -1}, 5), "T7(y) = x": ({(0, 7): 64, (0, 5): -112, (0, 3): 56, (0, 1): -7, (1, 0): -1}, 7),
          "y^6 = x": ({(0, 6): 1, (1, 0): -1}, 6), "y^3 - 3y = x": ({(0, 3): 1, (0, 1): -3, (1, 0): -1}, 3)}


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()

    # ---- 1. conformal maps onto regular polygons
    stop1 = {s["f_vector"][0]: s for s in load("data/coxeter/shapes.parquet") if s["dim"] == 2 and s["regular"]}
    prow = []
    for n in range(3, 13):
        R = polygon_radius_formula(n)
        V0, V1 = R, R * cmath.exp(2j * math.pi / n)
        dev = 0.0
        for f in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9):
            w = polygon_map(n, 1.0, 2 * math.pi / n * f)
            dev = max(dev, abs(((w - V0) / (V1 - V0)).imag) * abs(V1 - V0) / R)
        inner = polygon_map(n, 0.5, 0.3)
        s1 = stop1.get(n)
        prow.append({"n": n, "corner_distance_formula": R, "corner_distance_by_quadrature": polygon_radius_by_quadrature(n), "largest_deviation_from_straight": dev,
                     "side_of_image": abs(V1 - V0), "stop1_shape": s1["shape"] if s1 else None, "stop1_circumradius_for_unit_side": s1["circumradius"] if s1 else None,
                     "side_times_stop1_circumradius": abs(V1 - V0) * s1["circumradius"] if s1 else None, "conformal_radius_of_unit_polygon": 1 / R,
                     "sample_value_real": inner.real, "sample_value_imag": inner.imag})
    write(prow, OUT / "polygon_maps.parquet")
    print(f"  polygons: R = {[round(p['corner_distance_formula'], 6) for p in prow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. zeros of polynomials
    polys = [(g["polynomial"], g["coefficients_lowest_first"], g["group"]) for g in load("data/fields/galois_groups.parquet")]
    polys.append(("Lehmer: x^10 + x^9 - x^7 - x^6 - x^5 - x^4 - x^3 + x + 1", LEHMER, None))
    zrow = []
    for name, c, group in polys:
        roots = np.roots(c[::-1])
        crit = np.roots([k * a for k, a in enumerate(c)][1:][::-1])
        inside = int((np.abs(roots) < 1 - 1e-9).sum())
        on = int((np.abs(np.abs(roots) - 1) <= 1e-9).sum())
        hull = [in_convex_hull(complex(z), [complex(r) for r in roots], tol=1e-7) for z in crit]
        zrow.append({"polynomial": name, "degree": len(c) - 1, "stop17_group": group, "zeros_inside_unit_circle": inside, "zeros_on_unit_circle": on,
                     "winding_number_radius_1": winding_number(c, 1.0) if on == 0 else None, "winding_number_radius_0_99": winding_number(c, 0.99),
                     "winding_number_radius_1_01": winding_number(c, 1.01), "zeros_inside_radius_1_01": int((np.abs(roots) < 1.01).sum()),
                     "zeros_inside_radius_0_99": int((np.abs(roots) < 0.99).sum()),
                     "critical_points_in_hull": all(h[0] for h in hull), "largest_hull_slack": max(h[1] for h in hull), "mahler_measure": mahler_measure(c),
                     "largest_zero_modulus": float(np.abs(roots).max())})
    write(zrow, OUT / "polynomial_zeros.parquet")
    print(f"  polynomials: Mahler measures {[round(z['mahler_measure'], 5) for z in zrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. the zeta function
    vrow = [{"s": str(s), "zeta": float(zeta(float(s)).real), "expected": e, "relative_error": abs(float(zeta(float(s)).real) / e - 1)}
            for s, e in ((2, math.pi ** 2 / 6), (4, math.pi ** 4 / 90), (6, math.pi ** 6 / 945), (0, -0.5), (-1, -1 / 12))]
    rng = np.random.default_rng(19)
    worst = 0.0
    for _ in range(20):
        s = complex(rng.uniform(-3, 4), rng.uniform(-30, 30))
        chi = 2 ** s * math.pi ** (s - 1) * cmath.sin(math.pi * s / 2) * complex(gamma(1 - s))
        worst = max(worst, abs(zeta(s, N=200) / (chi * zeta(1 - s, N=200)) - 1))
    vrow.append({"s": "functional equation at 20 random points", "zeta": None, "expected": None, "relative_error": worst})
    write(vrow, OUT / "zeta_values.parquet")
    zs, imag = zeros_on_line(1000)
    counts = {T: sum(1 for z in zs if z < T) for T in (100, 1000)}
    by_argument = {T: zeros_by_argument(T) for T in (100, 1000)}
    write([{"k": k + 1, "height": z} for k, z in enumerate(zs)], OUT / "zeta_zeros.parquet")
    gaps = np.diff(zs)
    diag = []
    for _ in range(200):                                             # where does the functional equation lose accuracy?
        s = complex(rng.uniform(-3, 4), rng.uniform(-30, 30))
        chi = 2 ** s * math.pi ** (s - 1) * cmath.sin(math.pi * s / 2) * complex(gamma(1 - s))
        diag.append((min(s.real, 1 - s.real), abs(zeta(s, N=200) / (chi * zeta(1 - s, N=200)) - 1)))
    log["functional_equation_diagnostic"] = {"points": len(diag), "worst_overall": max(d[1] for d in diag),
                                             "worst_when_both_real_parts_above_minus_1": max(d[1] for d in diag if d[0] > -1),
                                             "worst_when_a_real_part_below_minus_2": max(d[1] for d in diag if d[0] < -2)}
    log["zeta"] = {"sign_changes": {str(k): v for k, v in counts.items()}, "zeros_by_argument_principle": {str(k): v for k, v in by_argument.items()},
                   "largest_imaginary_part_of_Z": imag, "smallest_gap_between_zeros": float(gaps.min()), "grid_step": 0.02,
                   "functional_equation_worst_relative_error": float(worst)}
    print(f"  zeta: {log['zeta']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. the explicit formula against the primes
    primes = pq.read_table(PRIMES, filters=[("p", "<=", 100000)]).column("p").to_numpy()
    primes = np.sort(primes[primes <= 100000])
    c0, c1 = complex(log_derivative(zeta, 0.0)), complex(log_derivative(zeta, -1.0))
    rho = 0.5 + 1j * np.array(zs)
    erow = []
    for x in (100, 1000, 10000, 100000):
        psi1 = 0.0
        for p in primes[primes <= x]:
            q, lp = int(p), math.log(int(p))
            while q <= x:
                psi1 += lp * (x - q)
                q *= int(p)
        zero_sum = float(2 * np.real(np.exp((rho + 1) * math.log(x)) / (rho * (rho + 1))).sum())
        trivial = sum(x ** (1 - 2 * r) / (2 * r * (2 * r - 1)) for r in range(1, 40))
        smooth = x * x / 2 - x * c0.real + c1.real - trivial
        erow.append({"x": x, "primes_used": int((primes <= x).sum()), "from_primes": psi1, "formula_with_zeros": smooth - zero_sum, "formula_without_zeros": smooth,
                     "relative_error_with_zeros": abs((smooth - zero_sum) / psi1 - 1), "relative_error_without_zeros": abs(smooth / psi1 - 1), "zeros_used": len(zs)})
    write(erow, OUT / "explicit_formula.parquet")
    log["constants"] = {"zeta_log_derivative_at_0": c0.real, "log_2_pi": math.log(2 * math.pi), "zeta_log_derivative_at_minus_1": c1.real}
    print(f"  explicit formula: {[(e['x'], f'{e['relative_error_with_zeros']:.1e}', f'{e['relative_error_without_zeros']:.1e}') for e in erow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. Riemann surfaces
    rrow = []
    for name, (F, n) in CURVES.items():
        bp = exact_branch_polynomial(F, n)
        B = [complex(b) for b in np.roots([float(c) for c in bp[::-1]])] if len(bp) > 1 else []
        perms, big, x0 = monodromy(F, n, B)
        ram = sum(n - len(cycle_type(p)) for p in perms) + (n - len(cycle_type(big)))
        G = closure(perms) if perms else {tuple(range(n))}
        transitive = len({g[0] for g in G}) == n
        rrow.append({"equation": name, "sheets": n, "finite_branch_points": len(B), "cycle_types": json.dumps([list(cycle_type(p)) for p in perms]),
                     "cycle_type_at_infinity": list(cycle_type(big)), "total_ramification": ram, "genus": (ram - 2 * n + 2) // 2, "genus_is_whole": (ram - 2 * n + 2) % 2 == 0,
                     "group_order": len(G), "connected": transitive, "base_point": f"{x0:.4f}"})
    write(rrow, OUT / "riemann_surfaces.parquet")
    print(f"  Riemann surfaces: {[(r['equation'], r['genus'], r['group_order']) for r in rrow]} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
