"""Stop 28 build: mechanics of particles and systems. Kepler's problem, rigid bodies, frameworks on the regular
polytopes, three bodies, integrators and slow changes. Writes data/mechanics/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.globalanalysis import edges_of
from atlas.mechanics import (apsidal_angle, axis_points, bracket, changing_oscillator, euler_body, foucault_turn, kepler_invariants, kepler_jets, kepler_orbit, leapfrog,
                             n_body, n_body_energy, omega_jet, polyhedron_inertia, runge_kutta, stiffness, triangular_eigenvalues)

OUT = Path("data/mechanics")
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
    rng = np.random.default_rng(28)

    # ---- 1. Kepler
    krow = []
    for e in (0.0, 0.3, 0.6, 0.9):
        Y = kepler_orbit(e)
        H, L, A, rn = kepler_invariants(Y)
        body = slice(0, len(Y) - 1)                                   # uniform samples over one period, end point left out
        krow.append({"eccentricity": e, "largest_change_of_energy": float(np.abs(H - H[0]).max()), "largest_change_of_angular_momentum": float(np.abs(L - L[0]).max()),
                     "largest_change_of_A": float(np.abs(A - A[0]).max()), "length_of_A": float(np.linalg.norm(A[0])), "closing_error": float(np.abs(Y[-1] - Y[0]).max()),
                     "energy": float(H[0]), "mean_r": float(rn[body].mean()), "one_plus_e_squared_over_2": 1 + e * e / 2, "mean_one_over_r": float((1 / rn[body]).mean()),
                     "mean_potential_over_energy": float((-1 / rn[body]).mean() / H[0])})
    write(krow, OUT / "kepler_orbits.parquet")
    eps = np.zeros((3, 3, 3))
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        eps[i, j, k], eps[j, i, k] = 1, -1
    brow = []
    for trial in range(5):
        pt = np.concatenate([rng.normal(size=3) + np.array([1.5, 0, 0]), rng.normal(size=3) * 0.5])
        H, L, A = kepler_jets(pt)
        Lv, Av = np.array([l.v for l in L]), np.array([a.v for a in A])
        LL = max(abs(bracket(L[i], L[j]) - eps[i, j] @ Lv) for i in range(3) for j in range(3))
        LA = max(abs(bracket(L[i], A[j]) - eps[i, j] @ Av) for i in range(3) for j in range(3))
        AA = max(abs(bracket(A[i], A[j]) + 2 * H.v * (eps[i, j] @ Lv)) for i in range(3) for j in range(3))
        brow.append({"point": trial + 1, "energy": float(H.v), "error_L_L": LL, "error_L_A": LA, "error_A_A": AA, "L_dot_A": float(abs(Lv @ Av)),
                     "A_squared_minus_1_minus_2_H_L_squared": float(abs(Av @ Av - 1 - 2 * H.v * (Lv @ Lv))), "largest_bracket_with_H": max(abs(bracket(H, q)) for q in L + A)})
    write(brow, OUT / "kepler_brackets.parquet")
    so4 = {s["n"]: s for s in load("data/quantum/so4_shells.parquet")}
    srow = []
    for n in range(1, 6):
        E = -1 / (2 * n * n)
        r0 = 0.7 * n * n                                              # a point on an orbit of that energy
        speed = math.sqrt(2 * (E + 1 / r0))
        pt = np.array([r0, 0, 0, 0.3 * speed, math.sqrt(1 - 0.09) * speed, 0.0])
        H, L, A = kepler_jets(pt)
        Lv, Av = np.array([l.v for l in L]), np.array([a.v for a in A])
        srow.append({"n": n, "energy": float(H.v), "L_squared_plus_A_squared_over_minus_2H": float(Lv @ Lv + (Av @ Av) / (-2 * H.v)), "n_squared": n * n,
                     "stop22_shell_dimension": so4[n]["dimension"], "stop22_quantum_value_n_squared_minus_1": n * n - 1})
    write(srow, OUT / "kepler_shells.parquet")
    q22 = load("data/quantum/radial_levels.parquet")
    hyd = [r for r in q22 if r["potential"] == "-1/r"]
    osc = [r for r in q22 if r["potential"] == "r^2/2"]
    log["stop22_virial"] = {"hydrogen_rows": len(hyd), "largest_error_of_mean_potential_over_2_energy": float(max(abs(r["mean_potential"] / (2 * r["energy"]) - 1) for r in hyd)),
                            "oscillator_rows": len(osc), "largest_error_of_2_mean_potential_over_energy": float(max(abs(2 * r["mean_potential"] / r["energy"] - 1) for r in osc))}
    arow = []
    for n in (-2.0, 1.0, -1.0, 0.0, -2.5):
        arow.append({"power": n, "speed_over_circular": 1.001, "angle": apsidal_angle(n, 1.001), "pi_over_sqrt_3_plus_n": PI / math.sqrt(3 + n)})
    for n in (-2.0, 1.0, -1.0):
        arow.append({"power": n, "speed_over_circular": 0.7, "angle": apsidal_angle(n, 0.7), "pi_over_sqrt_3_plus_n": PI / math.sqrt(3 + n)})
    write(arow, OUT / "apsidal_angles.parquet")
    print(f"  Kepler: {[(k['eccentricity'], k['largest_change_of_energy'], k['largest_change_of_A'], k['closing_error'], k['mean_r'], k['mean_potential_over_energy']) for k in krow]}; brackets "
          f"{max(max(b['error_L_L'], b['error_L_A'], b['error_A_A']) for b in brow):.1e}; shells {[(s['n'], s['L_squared_plus_A_squared_over_minus_2H']) for s in srow]}; {log['stop22_virial']}; "
          f"angles {[(a['power'], a['speed_over_circular'], a['angle'], a['pi_over_sqrt_3_plus_n']) for a in arow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. rigid bodies
    shapes = load("data/coxeter/shapes.parquet")
    irow = []
    for name in ("tetrahedron", "cube", "octahedron", "dodecahedron", "icosahedron"):
        s1 = next(s for s in shapes if s["dim"] == 3 and s["name"] == name)
        X = coordinates(s1["shape"], 3)
        X = X - X.mean(axis=0)
        X = X / min(float(np.linalg.norm(X[0] - X[k])) for k in range(1, len(X)))
        full, hollow, vol, area = polyhedron_inertia(X)
        aniso = lambda T: float(max(np.abs(T - np.diag(np.diag(T))).max(), np.ptp(np.diag(T))))
        irow.append({"solid": name, "stop1_shape": s1["shape"], "moment_full": float(np.trace(full) / 3), "moment_hollow": float(np.trace(hollow) / 3),
                     "hollow_over_full": float(np.trace(hollow) / np.trace(full)), "largest_departure_from_a_multiple_of_the_identity": max(aniso(full), aniso(hollow)),
                     "volume": vol, "area": area})
    write(irow, OUT / "inertia.parquet")
    I = (1.0, 2.0, 3.0)
    en = lambda w: 0.5 * (I[0] * w[0] ** 2 + I[1] * w[1] ** 2 + I[2] * w[2] ** 2)
    l2 = lambda w: (I[0] * w[0]) ** 2 + (I[1] * w[1]) ** 2 + (I[2] * w[2]) ** 2
    erow = []
    for axis, w0, comp in ((1, [1.0, 1e-4, 1e-4], 1), (3, [1e-4, 1e-4, 1.0], 0)):
        ev = lambda t, w, c=comp: w[c]
        ev.direction = 1
        sol = euler_body(I, w0, 120.0, events=ev)
        tz = sol.t_events[0]
        freq = 2 * PI * (len(tz) - 1) / (tz[-1] - tz[0])
        want = math.sqrt((I[1] - I[0]) * (I[2] - I[0]) / (I[1] * I[2])) if axis == 1 else math.sqrt((I[2] - I[0]) * (I[2] - I[1]) / (I[0] * I[1]))
        erow.append({"spun_about_axis": axis, "quantity": "wobble frequency over spin", "value": float(freq), "expected": want,
                     "change_of_energy": float(abs(en(sol.y[:, -1]) - en(w0))), "change_of_squared_angular_momentum": float(abs(l2(sol.y[:, -1]) - l2(w0)))})
    w0 = [1e-10, 1.0, 0.0]
    sol = euler_body(I, w0, 20.0, t_eval=[10.0, 20.0])
    erow.append({"spun_about_axis": 2, "quantity": "growth rate of a disturbance over spin", "value": float(math.log(abs(sol.y[0, 1] / sol.y[0, 0])) / 10),
                 "expected": math.sqrt((I[1] - I[0]) * (I[2] - I[1]) / (I[0] * I[2])), "change_of_energy": float(abs(en(sol.y[:, -1]) - en(w0))),
                 "change_of_squared_angular_momentum": float(abs(l2(sol.y[:, -1]) - l2(w0)))})
    write(erow, OUT / "euler_body.parquet")
    print(f"  rigid: {[(r['solid'], r['moment_full'], r['moment_hollow'], r['largest_departure_from_a_multiple_of_the_identity']) for r in irow]}; Euler {[(r['spun_about_axis'], r['value'], r['expected']) for r in erow]} "
          f"[{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. frameworks on stop 20's polytopes
    frow, mrow = [], []
    for g in load("data/globalanalysis/graph_spectra.parquet"):
        d = g["dim"]
        X = coordinates(g["shape"], d)
        E = edges_of(X)
        ts = time.time()
        lam = np.linalg.eigvalsh(stiffness(X, E))
        zero = int((np.abs(lam) < 1e-8).sum())
        spec = json.loads(g["spectrum"])
        frow.append({"shape": g["shape"], "name": g["name"], "dim": d, "vertices": len(X), "edges": len(E), "stop20_edges": g["edges"], "sum_of_squared_frequencies": float(lam.sum()),
                     "twice_the_edges": 2 * len(E), "trace_of_stop20_spectrum": float(sum(v * m for v, m in spec)), "motions_without_energy": zero, "rigid_motions": d * (d + 1) // 2,
                     "freedoms_minus_edges": len(X) * d - len(E), "smallest_other_squared_frequency": float(lam[np.abs(lam) >= 1e-8].min()), "largest_squared_frequency": float(lam.max()),
                     "seconds": round(time.time() - ts, 1)})
        if "simplex" in g["name"] or g["name"] in ("tetrahedron", "5-cell"):
            rest = lam[np.abs(lam) >= 1e-8]
            groups = []
            for v in rest:
                if groups and abs(v - groups[-1][0]) < 1e-8:
                    groups[-1][1] += 1
                else:
                    groups.append([float(v), 1])
            for v, m in groups:
                mrow.append({"name": g["name"], "dim": d, "squared_frequency": v, "multiplicity": m})
    write(frow, OUT / "frameworks.parquet")
    write(mrow, OUT / "simplex_modes.parquet")
    print(f"  frameworks: {[(f['name'], f['motions_without_energy'], round(f['sum_of_squared_frequencies'], 6), f['seconds']) for f in frow]}; simplex modes "
          f"{[(m['name'], round(m['squared_frequency'], 9), m['multiplicity']) for m in mrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. three bodies
    m = 0.012150585
    jac = lambda x, y: 2 * omega_jet(x, y, m).v
    prow = [{"point": f"L{i + 1}", "x": float(x), "y": 0.0, "jacobi_constant": float(jac(x, 0.0)), "largest_force": float(np.abs(omega_jet(x, 0.0, m).g).max())} for i, x in enumerate(axis_points(m))]
    for i, sgn in ((4, 1.0), (5, -1.0)):
        x, y = 0.5 - m, sgn * math.sqrt(3) / 2
        prow.append({"point": f"L{i}", "x": x, "y": y, "jacobi_constant": float(jac(x, y)), "largest_force": float(np.abs(omega_jet(x, y, m).g).max())})
    write(prow, OUT / "lagrange_points.parquet")
    trow = []
    for mm in (m, 0.0384, 0.0386, 0.05):
        ev = triangular_eigenvalues(mm)
        disc = 1 - 27 * mm * (1 - mm)
        trow.append({"mass_ratio": mm, "largest_real_part": float(np.abs(ev.real).max()), "frequencies": sorted(float(abs(v)) for v in ev.imag if v > 0),
                     "formula": sorted([math.sqrt((1 + math.sqrt(disc)) / 2), math.sqrt((1 - math.sqrt(disc)) / 2)]) if disc >= 0 else None, "one_minus_27_m_one_minus_m": disc})
    write(trow, OUT / "triangular_points.parquet")
    x1, v3 = np.array([0.97000436, -0.24308753]), np.array([-0.93240737, -0.86473146])
    X0, V0 = np.array([x1, -x1, [0.0, 0.0]]), np.array([-v3 / 2, -v3 / 2, v3])
    Tp = 6.32591398
    Xs, Vs = n_body(X0, V0, Tp, t_eval=np.linspace(0, Tp, 301))
    en = [n_body_energy(Xs[k], Vs[k]) for k in range(len(Xs))]
    third = Xs[100]
    perm = [int(np.argmin(np.linalg.norm(X0 - third[i], axis=1))) for i in range(3)]
    grow = [{"quantity": "largest distance from the start after the period", "value": float(np.abs(Xs[-1] - X0).max())},
            {"quantity": "largest change of velocity after the period", "value": float(np.abs(Vs[-1] - V0).max())},
            {"quantity": "after a third of the period: largest distance to another body's starting place", "value": float(max(np.linalg.norm(third[i] - X0[perm[i]]) for i in range(3)))},
            {"quantity": "energy", "value": float(en[0][0])}, {"quantity": "largest change of energy", "value": float(max(abs(e_[0] - en[0][0]) for e_ in en))},
            {"quantity": "largest angular momentum", "value": float(max(abs(e_[1]) for e_ in en))},
            {"quantity": "largest distance of the centre of mass from the origin", "value": float(np.abs(Xs.mean(axis=1)).max())}]
    log["figure_eight_exchange"] = perm
    write(grow, OUT / "figure_eight.parquet")
    qrow = []
    for N in range(3, 13):
        P = np.array([[math.cos(2 * PI * k / N), math.sin(2 * PI * k / N)] for k in range(N)])
        w2 = 0.25 * sum(1 / math.sin(PI * k / N) for k in range(1, N))
        D = P[None, :, :] - P[:, None, :]
        r3 = (D ** 2).sum(axis=2) ** 1.5 + np.eye(N)
        F = (D / r3[:, :, None]).sum(axis=1)
        s1 = next(s for s in shapes if s["dim"] == 2 and s["vertices"] == N and s["regular"])
        qrow.append({"N": N, "stop1_shape": s1["shape"], "squared_angular_speed": w2, "largest_imbalance": float(np.abs(F + w2 * P).max()), "period": 2 * PI / math.sqrt(w2), "return_error": None})
    P = np.array([[math.cos(2 * PI * k / 3), math.sin(2 * PI * k / 3)] for k in range(3)])
    w = math.sqrt(qrow[0]["squared_angular_speed"])
    Xs, _ = n_body(P, w * np.column_stack([-P[:, 1], P[:, 0]]), 2 * PI / w)
    qrow[0]["return_error"] = float(np.abs(Xs[-1] - P).max())
    write(qrow, OUT / "polygon_equilibria.parquet")
    print(f"  three bodies: {[(p['point'], round(p['x'], 7), round(p['jacobi_constant'], 6)) for p in prow]}; triangular {[(t['mass_ratio'], t['largest_real_part'], t['frequencies']) for t in trow]}; eight "
          f"{[(g_['quantity'][:30], g_['value']) for g_ in grow]} {perm}; polygons {[(q['N'], q['largest_imbalance']) for q in qrow]}, return {qrow[0]['return_error']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. integrators and slow changes
    ts = time.time()
    worst, worstL = leapfrog(0.6, 200, 1000)
    half, _ = leapfrog(0.6, 400, 10)
    rk = runge_kutta(0.6, 200, 1000)
    nrow = [{"method": "leapfrog", "energy_error_first_10_periods": max(worst[:10]), "energy_error_last_10_periods": max(worst[-10:]), "largest_error_of_angular_momentum": worstL,
             "energy_error_first_10_periods_with_half_the_step": max(half), "energy_error_after_10_periods": None, "energy_error_after_1000_periods": None},
            {"method": "Runge-Kutta 4", "energy_error_first_10_periods": None, "energy_error_last_10_periods": None, "largest_error_of_angular_momentum": None,
             "energy_error_first_10_periods_with_half_the_step": None, "energy_error_after_10_periods": rk[9], "energy_error_after_1000_periods": rk[999]}]
    write(nrow, OUT / "integrators.parquet")
    log["integrator_seconds"] = round(time.time() - ts, 1)
    orow = []
    for T in (20.0, 0.01):
        e0, w0_, e1, w1 = changing_oscillator(T)
        orow.append({"T": T, "energy_before": e0, "energy_after": e1, "energy_ratio": e1 / e0, "frequency_ratio": w1 / w0_, "energy_over_frequency_before": e0 / w0_,
                     "energy_over_frequency_after": e1 / w1, "relative_change": (e1 / w1) / (e0 / w0_) - 1})
    write(orow, OUT / "adiabatic.parquet")
    crow = [{"latitude_degrees": lat, "turn_of_the_plane_in_a_day": foucault_turn(lat), "minus_2_pi_sine": -2 * PI * math.sin(math.radians(lat))} for lat in (30.0, 48.85, 90.0)]
    write(crow, OUT / "foucault.parquet")
    print(f"  integrators: {nrow}; adiabatic {[(o['T'], o['energy_ratio'], o['relative_change']) for o in orow]}; Foucault {crow} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
