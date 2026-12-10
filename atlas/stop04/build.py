"""Stop 4 build: summability of harmonic expansions on the spheres of dimension 1 to 6.

  uv run python -m atlas.stop04.build

Zonal harmonics: on the n-sphere the degree-k piece of a function of the angle theta alone is
d_k * a_k * G_k(cos theta), with d_k the number of harmonics of degree k, G_k the Gegenbauer
polynomial of index (n-1)/2 scaled so that G_k(1) = 1, and a_k the average of f * G_k over the sphere.
Floating point throughout. Writes data/summability/*.parquet.
"""
import json
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.special import gammaln

OUT = Path("data/summability")
SPHERES, NS, NFIT, NCENTRE = [1, 2, 3, 4, 5, 6], [16, 32, 64, 128, 256, 512], [64, 128, 256, 512], 1024
CAP = np.pi / 3


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows)
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def binom(n, k):
    if k < 0 or k > n:
        return 0
    out = 1
    for i in range(k):
        out = out * (n - i) // (i + 1)
    return out


def dims(n, kmax):
    return np.array([float(binom(n + k, n) - binom(n + k - 2, n)) for k in range(kmax + 1)])


def gegenbauer(n, kmax, x):
    """Yield G_0, G_1, ..., G_kmax on the points x (three-term recurrence, G_k(1) = 1)."""
    lam = (n - 1) / 2
    g0, g1 = np.ones_like(x), x.copy()
    yield g0
    if kmax >= 1:
        yield g1
    for k in range(2, kmax + 1):
        g0, g1 = g1, (2 * (k + lam - 1) / (k + 2 * lam - 1)) * x * g1 - ((k - 1) / (k + 2 * lam - 1)) * g0
        yield g1


def measure(n, theta):
    """Density of the normalised surface measure in the angle theta."""
    c = np.exp(gammaln((n + 1) / 2) - gammaln(n / 2)) / np.sqrt(np.pi)
    return c * np.sin(theta) ** (n - 1)


def cesaro_weights(N, delta):
    k = np.arange(N + 1)
    logA = lambda m: gammaln(m + delta + 1) - gammaln(delta + 1) - gammaln(m + 1)
    return np.exp(logA(N - k) - logA(N))


def deltas_for(n):
    crit = (n - 1) / 2
    return sorted({0.0, crit, crit + 0.5, float(n - 1), float(n)} | ({crit - 0.5} if crit - 0.5 > 0 else set()))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    kern, fits, centre, summ, heat = [], [], [], [], []
    for n in SPHERES:
        crit, dl = (n - 1) / 2, deltas_for(n)
        d = dims(n, NCENTRE)
        # ---- kernels
        norms = {dv: {} for dv in dl}
        for N in NS:
            M = 80 * N + 400
            theta = (np.arange(M) + 0.5) * np.pi / M
            w = {dv: cesaro_weights(N, dv) for dv in dl}
            K = {dv: np.zeros(M) for dv in dl}
            for k, g in enumerate(gegenbauer(n, N, np.cos(theta))):
                for dv in dl:
                    K[dv] += (w[dv][k] * d[k]) * g
            dens = measure(n, theta) * (np.pi / M)
            for dv in dl:
                k0 = float((w[dv] * d[:N + 1]).sum())
                l1 = float((np.abs(K[dv]) * dens).sum())
                norms[dv][N] = l1
                kern.append({"sphere_dim": n, "delta": dv, "N": N, "l1_norm": l1, "kernel_at_zero": k0,
                             "min_over_max": float(K[dv].min() / k0), "mass": float((K[dv] * dens).sum())})
        for dv in dl:
            L = [norms[dv][N] for N in NFIT]
            slope = float(np.polyfit(np.log(NFIT), np.log(L), 1)[0])
            fits.append({"sphere_dim": n, "delta": dv, "critical_index": crit,
                         "side": "below" if dv < crit else ("at" if dv == crit else "above"),
                         "fitted_exponent": slope, "predicted_exponent": max(crit - dv, 0.0), "norms": L,
                         "doubling_increments": [L[i + 1] - L[i] for i in range(len(L) - 1)]})
        # ---- the cap of radius pi/3
        nodes, wts = np.polynomial.legendre.leggauss(4000)
        th = (nodes + 1) * CAP / 2
        ww = wts * CAP / 2 * measure(n, th)
        a = np.array([float((g * ww).sum()) for g in gegenbauer(n, NCENTRE, np.cos(th))])
        terms = d * a
        at_centre = np.cumsum(terms)
        at_anti = np.cumsum(terms * (-1.0) ** np.arange(NCENTRE + 1))
        for N in range(NCENTRE + 1):
            centre.append({"sphere_dim": n, "N": N, "partial_sum_at_centre": float(at_centre[N]),
                           "partial_sum_at_antipode": float(at_anti[N])})
        starts = [32, 64, 128, 256, 512]
        amp_c = [float(np.abs(at_centre[s:2 * s] - 1).max()) for s in starts]
        amp_a = [float(np.abs(at_anti[s:2 * s]).max()) for s in starts]
        gibbs = []
        for N in NFIT:
            grid = np.linspace(CAP - 12 * np.pi / N, CAP + 2 * np.pi / N, 3000)
            s = np.zeros_like(grid)
            for k, g in enumerate(gegenbauer(n, N, np.cos(grid))):
                s += terms[k] * g
            gibbs.append(float(s.max()))
        # Cesaro of order n applied to the cap, N = 256
        N = 256
        grid = np.linspace(0, np.pi, 4001)
        wn = cesaro_weights(N, float(n))
        s = np.zeros_like(grid)
        for k, g in enumerate(gegenbauer(n, N, np.cos(grid))):
            s += wn[k] * terms[k] * g
        summ.append({"sphere_dim": n, "window_starts": starts, "centre_amplitudes": amp_c,
                     "centre_exponent": float(np.polyfit(np.log(starts), np.log(amp_c), 1)[0]),
                     "antipode_amplitudes": amp_a, "antipode_exponent": float(np.polyfit(np.log(starts), np.log(amp_a), 1)[0]),
                     "gibbs_N": NFIT, "gibbs_max": gibbs, "cesaro_order_n_max": float(s.max()), "cesaro_order_n_min": float(s.min())})
        # ---- heat summation
        for t in (0.01, 0.1):
            kmax = 400
            M = 20000
            theta = (np.arange(M) + 0.5) * np.pi / M
            damp = np.exp(-t * np.arange(kmax + 1) * (np.arange(kmax + 1) + n - 1))
            Kt = np.zeros(M)
            for k, g in enumerate(gegenbauer(n, kmax, np.cos(theta))):
                Kt += damp[k] * d[k] * g
            dens = measure(n, theta) * (np.pi / M)
            heat.append({"sphere_dim": n, "t": t, "min_over_max": float(Kt.min() / (damp * d[:kmax + 1]).sum()),
                         "mass": float((Kt * dens).sum())})
        print(f"  sphere {n} done [{time.time() - t0:.0f}s]", flush=True)
    write(kern, OUT / "kernels.parquet")
    write(fits, OUT / "fits.parquet")
    write(centre, OUT / "cap_centre.parquet")
    write(summ, OUT / "cap_summary.parquet")
    write(heat, OUT / "heat.parquet")
    used = [{"sphere_dim": n, "degree": k, "harmonics": int(dims(n, 6)[k])} for n in SPHERES for k in range(7)]
    write(used, OUT / "harmonic_dimensions_used.parquet")
    log = {"kernel_rows": len(kern), "fits": len(fits), "centre_rows": len(centre), "seconds": round(time.time() - t0, 1)}
    (OUT / "build_log.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log))


if __name__ == "__main__":
    main()
