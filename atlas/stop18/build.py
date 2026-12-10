"""Stop 18 build: Milnor and Tjurina numbers, Bergman kernels and the invariant J, theta series and the j-function,
Hodge numbers from Jacobian rings, domains of convergence.

  uv run python -m atlas.stop18.build

Reads data/coxeter, data/numbers. Writes data/analytic/*.parquet.
"""
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from atlas.analytic import (boundary_estimate, decimal_pi, fermat_hilbert_function, j_invariant, jacobian_hilbert_function, kernel_and_invariant,
                            local_dimension, log_norms, norm_by_quadrature, poly_from_roots, weights_of)
from atlas.numtheory import is_fundamental

OUT = Path("data/analytic")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def simple_singularity(name):
    """(equation in three variables as text, the part in x and y as terms)."""
    fam, n = name[0], int(name[1:])
    if fam == "A":
        return f"w^2 + x^2 + y^{n + 1}", {(2, 0): 1, (0, n + 1): 1}
    if fam == "D":
        return f"w^2 + x^2 y + y^{n - 1}", {(2, 1): 1, (0, n - 1): 1}
    return {6: ("w^2 + x^3 + y^4", {(3, 0): 1, (0, 4): 1}), 7: ("w^2 + x^3 + x y^3", {(3, 0): 1, (1, 3): 1}), 8: ("w^2 + x^3 + y^5", {(3, 0): 1, (0, 5): 1})}[n]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    exp = json.loads(Path("data/expected/stop-18.json").read_text())

    # ---- 1. singular points
    groups = {g["group"]: g for g in load("data/coxeter/groups.parquet")}
    srow = []
    for name in exp["simple_singularities"]:
        text, g = simple_singularity(name)
        rank = int(name[1:])
        mu, tau = local_dimension(g, 2, False), local_dimension(g, 2, True)
        cap = 2 * rank + 6
        mu_local, tau_local = len(local_dimension(g, 2, False, cap)), len(local_dimension(g, 2, True, cap))
        wx, wy = weights_of(g)
        grp = groups[name]
        h = grp["coxeter_number"]
        degrees = sorted((a * wx + b * wy) * h for a, b in mu)
        srow.append({"singularity": name, "equation": text, "kind": "simple", "variables_used": 2, "milnor_number": len(mu), "tjurina_number": len(tau),
                     "milnor_at_origin": mu_local, "tjurina_at_origin": tau_local, "nodes_of_diagram": rank, "weights": [str(wx), str(wy)],
                     "coxeter_number": h, "weighted_degrees_times_h": [str(d) for d in degrees],
                     "stop1_exponents_minus_1": [m - 1 for m in sorted(grp["exponents"])],
                     "degrees_match_exponents": all(d.denominator == 1 for d in degrees) and [int(d) for d in degrees] == [m - 1 for m in sorted(grp["exponents"])]})
    others = {"x^3 + y^3 + z^3": ({(3, 0, 0): 1, (0, 3, 0): 1, (0, 0, 3): 1}, 3, 9), "x^4 + y^4 + z^2": ({(4, 0): 1, (0, 4): 1}, 2, 14),
              "x^4 + y^5 + x^2 y^3": ({(4, 0): 1, (0, 5): 1, (2, 3): 1}, 2, 18), "x^5 + y^5 + x^2 y^2": ({(5, 0): 1, (0, 5): 1, (2, 2): 1}, 2, 18)}
    for text, (g, nv, cap) in others.items():
        mu, tau = local_dimension(g, nv, False), local_dimension(g, nv, True)
        stable = [len(local_dimension(g, nv, False, c)) for c in (cap, cap + 3)], [len(local_dimension(g, nv, True, c)) for c in (cap, cap + 3)]
        srow.append({"singularity": text, "equation": text, "kind": "other", "variables_used": nv, "milnor_number": len(mu) if mu is not None else None,
                     "tjurina_number": len(tau) if tau is not None else None, "milnor_at_origin": stable[0][1], "tjurina_at_origin": stable[1][1],
                     "nodes_of_diagram": None, "weights": None, "coxeter_number": None, "weighted_degrees_times_h": None, "stop1_exponents_minus_1": None,
                     "degrees_match_exponents": stable[0][0] == stable[0][1] and stable[1][0] == stable[1][1]})
    write(srow, OUT / "singularities.parquet")
    print(f"  singularities: {[(s['singularity'], s['milnor_at_origin'], s['tjurina_at_origin']) for s in srow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. Bergman kernels
    brow, nrow = [], []
    points = [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.3, 0.4), (0.6, 0.2), (0.3, 0.0), (0.8, 0.0), (0.0, 0.25), (0.0, 0.7), (0.0, 0.85), (0.0, 0.95)]
    for dom, label in (("ball", "ball"), ("bidisc", "bidisc"), (("egg", 2), "egg |z|^2 + |w|^4 < 1")):
        for r, s in points:
            x, y = r * r, s * s
            inside = {"ball": x + y < 0.95, "bidisc": True}.get(dom, x + y * y < 1) if dom != "bidisc" else max(x, y) < 0.95
            if not inside:
                continue
            K, J = kernel_and_invariant(dom, x, y, top=2500)
            closed = {"ball": 2 / (math.pi ** 2 * (1 - x - y) ** 3), "bidisc": 1 / (math.pi ** 2 * (1 - x) ** 2 * (1 - y) ** 2)}.get(dom)
            brow.append({"domain": label, "abs_z": r, "abs_w": s, "kernel": K, "closed_form": closed, "relative_error": abs(K / closed - 1) if closed else None, "J": J})
        ln = log_norms(dom, 6)
        for a, b in ((0, 0), (2, 3), (5, 1)):
            q = norm_by_quadrature(dom, a, b)
            nrow.append({"domain": label, "a": a, "b": b, "norm_squared_by_formula": math.exp(ln[a, b]), "norm_squared_by_quadrature": q, "relative_difference": abs(q / math.exp(ln[a, b]) - 1)})
    write(brow, OUT / "bergman.parquet")
    write(nrow, OUT / "bergman_norms.parquet")
    log["J"] = {"ball_predicted": 9 * math.pi ** 2 / 2, "bidisc_predicted": 4 * math.pi ** 2}
    print(f"  Bergman: egg J along w = 0 {[round(b['J'], 5) for b in brow if b['domain'].startswith('egg') and b['abs_w'] == 0]}, along z = 0 "
          f"{[round(b['J'], 4) for b in brow if b['domain'].startswith('egg') and b['abs_z'] == 0]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. theta series and the j-function
    sigma = lambda n, k, odd=False: sum(d ** k for d in range(1, n + 1) if n % d == 0 and (not odd or d % 2))
    trow = []
    for r in load("data/numbers/lattice_shells.parquet"):
        if r["lattice"] in ("E8", "D4") and r["norm_num"] % (2 * r["norm_den"]) == 0 and r["norm_num"] > 0:
            n = r["norm_num"] // (2 * r["norm_den"])
            trow.append({"lattice": r["lattice"], "norm": 2 * n, "vectors_stop7": r["points"],
                         "formula": 240 * sigma(n, 3) if r["lattice"] == "E8" else 24 * sigma(n, 1, odd=True)})
    write(trow, OUT / "lattice_theta.parquet")
    getcontext().prec = 250
    pi = decimal_pi()
    classes = [c for c in load("data/numbers/class_numbers.parquet") if c["minus_discriminant"] <= exp["class_polynomials_down_to"] and is_fundamental(c["minus_discriminant"])]
    crow = []
    for c in classes:
        D = c["minus_discriminant"]
        forms = json.loads(c["reduced_forms"])
        js = [j_invariant(a, b, D, pi) for a, b, _ in forms]
        coeffs = poly_from_roots(js)
        whole = [co[0].to_integral_value() for co in coeffs]
        err = max(max(abs(co[0] - w), abs(co[1])) for co, w in zip(coeffs, whole))
        crow.append({"minus_discriminant": D, "class_number": c["class_number"], "forms": len(forms), "class_polynomial_highest_first": [str(int(w)) for w in whole],
                     "distance_from_whole_numbers": f"{err:.3E}", "whole_number_coefficients": err < Decimal(10) ** -60,
                     "j_if_class_number_1": str(int(whole[1] * -1)) if len(forms) == 1 else None})
    write(crow, OUT / "class_polynomials.parquet")
    ram = (pi * Decimal(163).sqrt()).exp()
    log["ramanujan"] = {"value": str(ram)[:60], "distance_from_whole_number": f"{abs(ram - ram.to_integral_value()):.3E}", "nearest_whole_number": str(int(ram.to_integral_value()))}
    print(f"  theta shells: {len(trow)}; class polynomials: {len(crow)} discriminants, class number 1: {[(c['minus_discriminant'], c['j_if_class_number_1']) for c in crow if c['forms'] == 1]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Hodge numbers from Jacobian rings
    hrow = []
    for d in range(1, 9):
        hf = fermat_hilbert_function(d, 3, 3 * max(d - 2, 0) + 1)
        hrow.append({"kind": "curve in the plane", "degree": d, "equation": "x^d + y^d + z^d", "hilbert_function": hf, "genus": hf[d - 3] if d >= 3 else 0,
                     "h20": None, "h11": None, "euler_characteristic": 2 - 2 * (hf[d - 3] if d >= 3 else 0), "second_equation": None, "second_hilbert_function": None})
    klein = jacobian_hilbert_function({(3, 1, 0): 1, (0, 3, 1): 1, (1, 0, 3): 1}, 3, 7)
    hrow[3]["second_equation"], hrow[3]["second_hilbert_function"] = "x^3 y + y^3 z + z^3 x", klein
    second = {3: ("x^2 y + y^2 z + z^2 w + w^2 x", {(2, 1, 0, 0): 1, (0, 2, 1, 0): 1, (0, 0, 2, 1): 1, (1, 0, 0, 2): 1}),
              4: ("x^4 + y^4 + z^4 + w^4 + xyzw", {(4, 0, 0, 0): 1, (0, 4, 0, 0): 1, (0, 0, 4, 0): 1, (0, 0, 0, 4): 1, (1, 1, 1, 1): 1})}
    for d in range(1, 7):
        top = 4 * max(d - 2, 0) + 1
        hf = fermat_hilbert_function(d, 4, top)
        at = lambda k: hf[k] if 0 <= k < len(hf) else 0
        h20, h11 = at(d - 4), at(2 * d - 4) + 1
        eq, hf2 = None, None
        if d in second:
            eq = second[d][0]
            hf2 = jacobian_hilbert_function(second[d][1], 4, top)
        hrow.append({"kind": "surface in 3-space", "degree": d, "equation": "x^d + y^d + z^d + w^d", "hilbert_function": hf, "genus": None, "h20": h20, "h11": h11,
                     "euler_characteristic": 2 + 2 * h20 + h11, "second_equation": eq, "second_hilbert_function": hf2})
    write(hrow, OUT / "hodge_numbers.parquet")
    print(f"  Hodge: genus {[h['genus'] for h in hrow if h['genus'] is not None]}; surfaces {[(h['h20'], h['h11'], h['euler_characteristic']) for h in hrow if h['h20'] is not None]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. domains of convergence
    series = {"1/(1 - z - w)": (lambda j, k: math.lgamma(j + k + 1) - math.lgamma(j + 1) - math.lgamma(k + 1), lambda r: 1 - r),
              "1/((1 - z)(1 - w))": (lambda j, k: 0.0, lambda r: 1.0),
              "1/(1 - zw)": (lambda j, k: 0.0 if j == k else None, lambda r: 1 / r),
              "1/((1 - w)(1 - zw))": (lambda j, k: 0.0 if k >= j else None, lambda r: min(1.0, 1 / r))}
    vrow = []
    for name, (lc, exact) in series.items():
        for i in range(1, 10):
            r1 = i / 10
            est = boundary_estimate(lc, r1, 400)
            vrow.append({"series": name, "abs_z": r1, "boundary_estimate_from_degree_400": est, "exact_boundary": exact(r1), "error": abs(est - exact(r1))})
    write(vrow, OUT / "convergence.parquet")
    print(f"  convergence: largest error {max(v['error'] for v in vrow):.4f} [{time.time() - t0:.0f}s]", flush=True)
    log["seconds"] = round(time.time() - t0, 1)
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
