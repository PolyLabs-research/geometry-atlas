"""Stop 41 build: systems theory and control. Writes data/control/."""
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
from scipy.integrate import solve_ivp
from scipy.linalg import solve_continuous_are
from scipy.sparse.linalg import expm_multiply

from atlas.control import (adjacency_lists, eigen_groups, exact_rank, kharitonov, krylov_columns, laplacian, pbh_controllable, routh_stable,
                           winding_about_zero)

OUT = Path("data/control")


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
    rng = np.random.default_rng(41)
    exp = json.load(open("data/expected/stop-41.json"))
    graphs = load("data/globalanalysis/graph_spectra.parquet")

    # ---- 1, 2 (a). consensus and single-corner ranks on the 23 graphs
    crow, adjs = [], {}
    for g in graphs:
        X = coordinates(g["shape"], g["dim"])
        adj = adjacency_lists(X)
        adjs[g["name"]] = adj
        L = laplacian(adj)
        n = len(adj)
        l2, lmax = exp["S1"]["lambda_2"][g["name"]], exp["S1"]["lambda_max"][g["name"]]
        x0 = rng.normal(size=n)
        x0 -= x0.mean()
        t1, t2 = 10 / l2, 20 / l2
        s1, s2 = np.linalg.norm(expm_multiply(-t1 * L, x0)), np.linalg.norm(expm_multiply(-t2 * L, x0))
        rate = math.log(s1 / s2) / (t2 - t1)
        if n <= 300:                                                    # not judged: the same window from the start's split over the eigenvalues
            w_, V_ = np.linalg.eigh(laplacian(adj, sparse=False))
            c2 = (V_.T @ x0) ** 2
            modal = 0.5 * math.log((c2 * np.exp(-2 * w_ * t1)).sum() / (c2 * np.exp(-2 * w_ * t2)).sum()) / (t2 - t1)
        else:
            modal = None
        simplex = abs(l2 - lmax) < 1e-9
        if simplex:
            y = x0 - (L @ x0) / l2
            step_ratio, one_step = None, float(np.linalg.norm(y) / np.linalg.norm(x0))
        else:
            e = 2 / (l2 + lmax)
            y, prev, k = x0.copy(), np.linalg.norm(x0), 0
            while True:
                y = y - e * (L @ y)
                k += 1
                cur = np.linalg.norm(y)
                if cur < 1e-6 * np.linalg.norm(x0):
                    break
                prev = cur
            step_ratio, one_step = float(cur / prev), None
        y = x0.copy()
        for _ in range(200):
            y = y - 1.01 * 2 / lmax * (L @ y)
        rank = exact_rank(krylov_columns(adj, [0], g["distinct_eigenvalues"] + 2))
        crow.append({"graph": g["name"], "stop1_shape": g["shape"], "corners": n, "edges": sum(len(a) for a in adj) // 2, "stop20_edges": g["edges"],
                     "lambda_2": l2, "decay_rate_measured": rate, "relative_difference": rate / l2 - 1, "same_window_from_the_eigenvalues_not_judged": modal,
                     "best_step_contraction_expected": exp["S1"]["best_step_contraction"][g["name"]], "best_step_contraction_measured": step_ratio, "steps_used": k if not simplex else 1,
                     "simplex_one_step_spread": one_step, "growth_with_too_long_steps": float(np.linalg.norm(y) / np.linalg.norm(x0)),
                     "single_corner_rank": rank, "stop20_distinct_eigenvalues": g["distinct_eigenvalues"]})
        print(f"    {g['name']}: rate {rate:.6f} ({rate / l2 - 1:.1e}), step {step_ratio} vs {exp['S1']['best_step_contraction'][g['name']]:.6f}, rank {rank} [{time.time() - t0:.0f}s]", flush=True)
    write(crow, OUT / "networks.parquet")

    # ---- 2 (b). fewest corners for the five solids
    frow = []
    for name in ("tetrahedron", "octahedron", "cube", "icosahedron", "dodecahedron"):
        adj = adjs[name]
        n = len(adj)
        groups = eigen_groups(laplacian(adj, sparse=False))
        m_max = max(V.shape[1] for _, V in groups)
        found, below, first = 0, 0, None
        for S in itertools.combinations(range(n), m_max):
            if pbh_controllable([V for _, V in groups], S):
                found += 1
                first = first or S
        for S in itertools.combinations(range(n), m_max - 1):
            below += pbh_controllable([V for _, V in groups], S)
        cols = []
        for s in first:
            cols += krylov_columns(adj, [s], len(groups))
        frow.append({"solid": name, "largest_multiplicity": m_max, "sets_of_that_size": math.comb(n, m_max), "sets_that_steer": found, "smaller_sets_that_steer": int(below),
                     "a_set_that_steers": json.dumps(list(map(int, first))), "exact_kalman_rank_of_that_set": exact_rank(cols), "corners": n})
        print(f"    {name}: {found} of {math.comb(n, m_max)} sets of {m_max} steer; smaller {below}; exact rank {frow[-1]['exact_kalman_rank_of_that_set']} [{time.time() - t0:.0f}s]", flush=True)
    write(frow, OUT / "fewest_corners.parquet")

    # ---- 3. stability of polynomials
    agree = disagree = skipped = 0
    for _ in range(10000):
        deg = int(rng.integers(2, 9))
        c = np.concatenate([[1.0], rng.uniform(-1, 3, deg)])
        top = float(np.roots(c).real.max())
        if abs(top) < 1e-6:
            skipped += 1
            continue
        if bool(routh_stable(c)[0]) == (top < 0):
            agree += 1
        else:
            disagree += 1
    krow, families_stable, counter = [], 0, 0
    for _ in range(200):
        deg = int(rng.integers(4, 7))
        roots = -rng.uniform(0.2, 2.0, deg) + 0j
        pairs = deg // 2
        roots[:pairs] = -rng.uniform(0.1, 1.0, pairs) + 1j * rng.uniform(0.2, 2.0, pairs)
        roots = np.concatenate([roots[:pairs], np.conj(roots[:pairs]), roots[2 * pairs:]])[:deg] if deg % 2 == 0 else np.concatenate([roots[:pairs], np.conj(roots[:pairs]), roots[2 * pairs:2 * pairs + 1]])
        centre = np.real(np.poly(roots))[::-1]                          # a_0 .. a_deg, a_deg = 1
        width = rng.uniform(0.02, 0.25) * np.abs(centre)
        lo, hi = centre - width, centre + width
        lo[-1] = hi[-1] = 1.0
        ks = kharitonov(lo, hi)
        four = all(bool(routh_stable(np.array(k))[0]) for k in ks)
        members = lo[None, :] + rng.uniform(0, 1, (1000, deg + 1)) * (hi - lo)[None, :]
        members_stable = routh_stable(members[:, ::-1])
        families_stable += four
        counter += int(four and not members_stable.all())
        krow.append({"degree": deg, "four_kharitonov_stable": four, "members_stable": int(members_stable.sum()), "members": 1000})
    write(krow, OUT / "kharitonov.parquet")
    frac = []
    for deg in (2, 3, 4, 5):
        c = np.concatenate([np.ones((1_000_000, 1)), rng.uniform(0, 1, (1_000_000, deg))], axis=1)
        p = float(routh_stable(c).mean())
        frac.append({"degree": deg, "share_stable": p, "standard_error": math.sqrt(p * (1 - p) / 1e6) if 0 < p < 1 else 0.0,
                     "expected": exp["S3"]["fraction_stable"].get(str(deg))})
    write(frac, OUT / "stable_share.parquet")
    log["routh"] = {"agree": agree, "disagree": disagree, "skipped_near_the_axis": skipped, "kharitonov_families_with_four_stable": families_stable,
                    "kharitonov_counterexamples": counter}
    print(f"  Routh {log['routh']}; shares {[(r['degree'], r['share_stable'], r['standard_error']) for r in frac]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. the pendulum
    A, B = np.array([[0.0, 1.0], [1.0, 0.0]]), np.array([[0.0], [1.0]])
    P = solve_continuous_are(A, B, np.eye(2), np.eye(1))
    K = (B.T @ P).ravel()
    poles = np.sort(np.linalg.eigvals(A - B @ K[None, :]).real)
    prow = []
    for th0 in (0.5, 1.0, 2.0, 3.0):
        sol = solve_ivp(lambda t, y: [y[1], math.sin(y[0]) - K[0] * y[0] - K[1] * y[1]], (0, 20), [th0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        prow.append({"released_at": th0, "angle_at_t_20": float(sol.y[0, -1]), "speed_at_t_20": float(sol.y[1, -1]), "largest_angle": float(np.abs(sol.y[0]).max())})
    write(prow, OUT / "pendulum.parquet")
    log["pendulum"] = {"P": P.tolist(), "K": K.tolist(), "poles": poles.tolist()}

    # ---- 5. the loop K/(s + 1)^3
    stable = lambda Kg: bool((np.roots([1, 3, 3, 1 + Kg]).real < 0).all())
    lo_, hi_ = 1.0, 20.0
    for _ in range(80):
        mid = (lo_ + hi_) / 2
        lo_, hi_ = (mid, hi_) if stable(mid) else (lo_, mid)
    w = np.concatenate([-np.logspace(4, -4, 200001), [0.0], np.logspace(-4, 4, 200001)])
    Lw = lambda Kg: Kg / (1j * w + 1) ** 3
    wind = {Kg: winding_about_zero(1 + Lw(Kg)) for Kg in (4.0, 12.0)}
    rhp = {Kg: int((np.roots([1, 3, 3, 1 + Kg]).real > 0).sum()) for Kg in (4.0, 12.0)}
    from scipy.optimize import brentq
    wc = brentq(lambda x: 4 / (1 + x * x) ** 1.5 - 1, 0.1, 10, xtol=1e-15)
    pm = 180 + math.degrees(np.angle(4 / (1j * wc + 1) ** 3))
    w180 = brentq(lambda x: float((1 / (1j * x + 1) ** 3).imag), 1.5, 2.0, xtol=1e-15)       # where L(i w) meets the real axis
    log["loop"] = {"critical_gain": (lo_ + hi_) / 2, "phase_crossover_frequency": w180, "real_part_there_over_K": float((1 / (1j * w180 + 1) ** 3).real),
                   "winding_K4": wind[4.0], "winding_K12": wind[12.0], "right_half_plane_roots_K4": rhp[4.0], "right_half_plane_roots_K12": rhp[12.0],
                   "gain_crossover_K4": wc, "phase_margin_K4": pm, "gain_margin_K4": 1 / abs(4 / (1j * w180 + 1) ** 3)}
    print(f"  pendulum {log['pendulum']} {[(r['released_at'], r['angle_at_t_20']) for r in prow]}; loop {log['loop']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. Kalman's filter
    Pk, fib, riccati = Fraction(1), [0, 1], []
    while len(fib) < 50:
        fib.append(fib[-1] + fib[-2])
    for k in range(21):
        riccati.append({"k": k, "prior_variance": f"{Pk.numerator}/{Pk.denominator}", "equals_F_2k_plus_2_over_F_2k_plus_1": Pk == Fraction(fib[2 * k + 2], fib[2 * k + 1]),
                        "as_decimal": float(Pk)})
        Pk = Pk / (Pk + 1) + 1
    write(riccati, OUT / "riccati.parquet")
    N = 100_000
    x = np.cumsum(rng.normal(size=N))
    y = x + rng.normal(size=N)
    est, Pp, errs, gains = 0.0, 1.0, np.empty(N), []
    for k in range(N):
        if k > 0:
            Pp = Pp + 1.0                                               # predict (x moves by a unit-variance step)
        g = Pp / (Pp + 1.0)
        est = est + g * (y[k] - est)
        Pp = Pp * (1 - g)
        errs[k] = (est - x[k]) ** 2
        if k < 60:
            gains.append(g)
    phi = (1 + math.sqrt(5)) / 2
    log["kalman"] = {"mean_squared_error_after_update": float(errs.mean()), "standard_error": float(errs.std() / math.sqrt(N)), "one_over_phi": 1 / phi,
                     "gain_after_60_steps": gains[-1], "gain_error_after_50": abs(gains[50] - 1 / phi)}
    print(f"  Kalman {log['kalman']}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
