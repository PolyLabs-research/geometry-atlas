"""Stop 39 build: astronomy and astrophysics. Writes data/astro/."""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.integrate import quad
from scipy.special import jv

from atlas.astro import (collinear_points, equation_of_time, kapteyn_q, kepler_bessel, kepler_newton, lane_emden, lobe_radius, planck_peak,
                         singular_branch)
from atlas.functional import facets_of

OUT = Path("data/astro")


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
    rng = np.random.default_rng(39)
    exp = json.load(open("data/expected/stop-39.json"))
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    pi = math.pi

    # ---- 1. Kepler's equation
    krow = []
    M = rng.uniform(0, 2 * pi, 1000)
    for e in (0.1, 0.3, 0.6, 0.9, 0.99):
        E, used = kepler_newton(M, e)
        terms = {0.1: 200, 0.3: 200, 0.6: 200, 0.9: 1000}.get(e)
        bessel = float(np.abs(kepler_bessel(M, e, terms)[0] - E).max()) if terms else None
        n = np.arange(1, 1001)
        if e < 0.99:
            ok = n * math.log10(kapteyn_q(e)) > -290                    # where q^n is a normal floating-point number
            kap = float((np.abs(jv(n[ok], n[ok] * e)) / kapteyn_q(e) ** n[ok]).max())
            checked_to = int(n[ok].max())
        else:
            kap, checked_to = None, None
        krow.append({"e": e, "largest_residual": float(np.abs(E - e * np.sin(E) - M).max()), "newton_steps": used, "bessel_terms": terms,
                     "largest_difference_from_bessel": bessel, "q": kapteyn_q(e) if e < 1 else None, "largest_J_over_q_to_the_n": kap, "kapteyn_checked_up_to_n": checked_to})
    write(krow, OUT / "kepler_equation.parquet")
    Ms = np.linspace(pi / 2, 0.05, 305)
    br = singular_branch(Ms, complex(pi / 2, exp["A1"]["y"]))
    write([{"M": float(m), "nearest_singular_e": float(v)} for m, v in zip(Ms, br)], OUT / "laplace_branch.parquet")
    log["laplace"] = {"at_pi_over_2": float(br[0]), "smallest_along_the_branch": float(br.min()), "at_M": float(Ms[br.argmin()]), "at_0.05": float(br[-1])}
    print(f"  Kepler {[(r['e'], r['largest_residual'], r['newton_steps'], r['largest_difference_from_bessel'], r['largest_J_over_q_to_the_n']) for r in krow]}; {log['laplace']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. polytropes
    prow = []
    for n in (0.0, 1.0, 1.5, 2.0, 3.0, 4.0):
        xi, th, dth, I = lane_emden(n)
        om = -xi * xi * dth
        prow.append({"n": n, "first_zero": xi, "omega": om, "central_over_mean_density": xi ** 3 / (3 * om), "energy_over_GM2_over_R": -xi / om ** 2 * I,
                     "minus_3_over_5_minus_n": -3 / (5 - n)})
    write(prow, OUT / "polytropes.parquet")
    x5, th5, dth5, _ = lane_emden(5.0, xi_end=1000.0)
    om3 = next(r["omega"] for r in prow if r["n"] == 3.0)
    hbar, c, G, mu = 1.054571817e-34, 299792458.0, 6.67430e-11, 1.66053906660e-27
    msun = 1.32712440018e20 / G
    log["polytropes"] = {"n5_minus_xi2_dtheta_at_1000": -x5 * x5 * dth5, "sqrt3": math.sqrt(3), "n5_theta_error": th5 - (1 + x5 ** 2 / 3) ** -0.5,
                         "chandrasekhar_solar_masses": om3 * math.sqrt(3 * pi) / 2 * (hbar * c / G) ** 1.5 / (2 * mu) ** 2 / msun}
    print(f"  polytropes {[(r['n'], round(r['first_zero'], 6), round(r['omega'], 6), round(r['energy_over_GM2_over_R'], 8)) for r in prow]}; {log['polytropes']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Roche and Hill
    L1, L2, L3 = collinear_points(0.012150585)
    s28 = {r["point"]: r["x"] for r in load("data/mechanics/lagrange_points.parquet")}
    log["stop28"] = {"L1": L1, "stop28_L1": s28["L1"], "L2": L2, "stop28_L2": s28["L2"], "L3": L3, "stop28_L3": s28["L3"]}
    rrow = []
    egg = lambda q: 0.49 * q ** (2 / 3) / (0.6 * q ** (2 / 3) + math.log(1 + q ** (1 / 3)))
    for q in (0.1, 0.3, 1.0, 3.0, 10.0):
        r = lobe_radius(q / (1 + q))
        rh = lobe_radius(q / (1 + q), n_theta=200, n_phi=48)
        rrow.append({"q": q, "lobe_radius": r, "with_half_the_points": rh, "eggleton": egg(q), "relative_difference": r / egg(q) - 1})
        print(f"    q = {q}: {r:.7f} ({rh:.7f}) Eggleton {egg(q):.7f} [{time.time() - t0:.0f}s]", flush=True)
    write(rrow, OUT / "roche_lobes.parquet")
    hrow = []
    for m in (1e-3, 1e-4, 1e-5, 1e-6):
        a, b, _ = collinear_points(m)
        rh = (m / 3) ** (1 / 3)
        d1, d2 = 1 - m - a, b - (1 - m)
        hrow.append({"mass_ratio": m, "hill_radius": rh, "L1_distance": d1, "L2_distance": d2, "L1_less_first_order": d1 - rh * (1 - rh / 3),
                     "L2_less_first_order": d2 - rh * (1 + rh / 3), "hill_radius_cubed": rh ** 3})
    write(hrow, OUT / "hill.parquet")
    print(f"  stop 28 {log['stop28']}; Hill {[(r['mass_ratio'], r['L1_less_first_order'] / r['hill_radius_cubed'], r['L2_less_first_order'] / r['hill_radius_cubed']) for r in hrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. Kepler's solids
    srow, ratio = [], {}
    for name, f in (("tetrahedron", [4, 6, 4]), ("cube", [8, 12, 6]), ("octahedron", [6, 12, 8]), ("dodecahedron", [20, 30, 12]), ("icosahedron", [12, 30, 20])):
        sid = regular(3, f)
        X = coordinates(sid, 3)
        X = X - X.mean(axis=0)
        _, b, _ = facets_of(X)
        ratio[name] = float(b.min() / np.linalg.norm(X, axis=1).max())
        srow.append({"solid": name, "stop1_shape": sid, "inradius_over_circumradius": ratio[name], "expected": exp["A4"]["in_over_circumradius"][name]})
    write(srow, OUT / "kepler_solids.parquet")
    planets = exp["A4"]["planet_ratios"]
    score = lambda order: sum(math.log(r / ratio[s]) ** 2 for r, s in zip(planets.values(), order))
    orders = sorted(itertools.permutations(ratio), key=score)
    orow = [{"rank": i + 1, "order_from_outside": json.dumps(o), "score": score(o), "is_keplers": list(o) == exp["A4"]["kepler_order"]} for i, o in enumerate(orders)]
    write(orow, OUT / "kepler_orders.parquet")
    A = {"Mercury": 0.38709927, "Venus": 0.72333566, "Earth": 1.00000261, "Mars": 1.52371034, "Jupiter": 5.20288700, "Saturn": 9.53667594}
    T = {"Mercury": 0.2408467, "Venus": 0.61519726, "Earth": 1.0000174, "Mars": 1.8808476, "Jupiter": 11.862615, "Saturn": 29.447498}
    write([{"planet": p, "a_AU": A[p], "T_years": T[p], "a3_over_T2": A[p] ** 3 / T[p] ** 2} for p in A], OUT / "third_law.parquet")
    print(f"  solids {ratio}; best {[(r['rank'], r['score'], r['is_keplers']) for r in orow[:6]]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. light
    h, kB = 6.62607015e-34, 1.380649e-23
    xl, xn = planck_peak(5), planck_peak(3)
    integral = quad(lambda x: x ** 3 / math.expm1(x) if x < 700 else 0.0, 0, np.inf, epsabs=1e-14, epsrel=1e-14)[0]
    wien = h * c / (xl * kB)
    sigma = 2 * pi ** 5 * kB ** 4 / (15 * h ** 3 * c ** 2)
    tsun = (3.828e26 / (4 * pi * 6.957e8 ** 2 * sigma)) ** 0.25
    lrow = [{"quantity": "integral of x^3/(e^x - 1)", "value": integral}, {"quantity": "peak of x^3/(e^x - 1)", "value": xn}, {"quantity": "peak of x^5/(e^x - 1)", "value": xl},
            {"quantity": "Wien's constant, m K", "value": wien}, {"quantity": "Stefan-Boltzmann constant", "value": sigma}, {"quantity": "Sun's effective temperature, K", "value": tsun},
            {"quantity": "Sun's peak wavelength, nm", "value": 1e9 * wien / tsun}]
    write(lrow, OUT / "light.parquet")

    # ---- 6. the equation of time
    d = np.arange(0, 365.2422, 0.01)
    eot = equation_of_time(d)
    ext = [(i, float(d[i]), float(eot[i]), "max" if eot[i] > eot[i - 1] else "min") for i in range(1, len(d) - 1)
           if (eot[i] - eot[i - 1]) * (eot[i + 1] - eot[i]) < 0]
    zeros = [float(d[i] - eot[i] * (d[i + 1] - d[i]) / (eot[i + 1] - eot[i])) for i in range(len(d) - 1) if eot[i] * eot[i + 1] < 0]
    erow = [{"kind": k, "day": dd, "minutes": v} for _, dd, v, k in ext] + [{"kind": "zero", "day": z, "minutes": 0.0} for z in zeros]
    write(erow, OUT / "equation_of_time.parquet")
    print(f"  light {[(r['quantity'][:22], r['value']) for r in lrow]}; equation of time {[(r['kind'], round(r['day'], 2), round(r['minutes'], 3)) for r in erow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
