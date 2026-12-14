"""Type D, stage 1 (docs/symmetry/typeD-predictions.md): orbit harmonics of W(D_n)-orbits without a zero coordinate.

X_D = W(D_n) x0 is half of X_B = W(B_n) x0 (fixed product of signs). By TD1 its ring splits over complementary pairs {S, S^c}, each
contributing gr_F C[Y] with F_d = y_S V_{(d-|S|)/2} + V_{(d-n+|S|)/2} (V_e = polynomials of degree <= e on the squared points Y).
  pd1: TD1's Hilbert series against the catalogue's measured layer dimensions for the 31 catalogue type-D shapes.
  pd2: R_XD = R_XB/(x_1...x_n): per pair, dim gr_F C[Y] in each degree against x^S(R_Y/y_{S^c}R_Y) + x^{S^c}(R_Y/y_S R_Y);
       28 ring sets with 4 <= n <= 6.
  chars: if pd2 holds, the graded W(B_n)-character of R_XB/(x_1...x_n) (so of R_XD by restriction to W(D_n)), from the
       S_k x S_{n-k}-characters of R_Y/(y_{k+1}...y_n R_Y).
Exact arithmetic mod two primes. Writes data/symmetry/typeD.json.
Run: OMP_NUM_THREADS=2 uv run python scripts/typeD_data.py pd1|pd2|chars
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_modules import Space  # noqa: E402
from exotic_proof_2 import PRIMES  # noqa: E402
from ladder3_data import character, partitions, z  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RESULT = OUT / "typeD.json"


def save(section, payload):
    d = json.loads(RESULT.read_text()) if RESULT.exists() else {}
    d[section] = payload
    RESULT.write_text(json.dumps(d, indent=1, default=str))


def base_corner_D(construction: str) -> list[Fraction]:
    """ring[i] is Bourbaki node i + 1; omega_k = e_1+..+e_k (k <= n-2), omega_{n-1} = (e_1+..+e_{n-1} - e_n)/2,
    omega_n = (e_1+..+e_n)/2."""
    ring = construction.split(":")[1]
    n = len(ring)
    x = [Fraction(0)] * n
    for i, ch in enumerate(ring):
        if ch != "1":
            continue
        k = i + 1
        if k <= n - 2:
            for j in range(k):
                x[j] += 1
        elif k == n - 1:
            for j in range(n - 1):
                x[j] += Fraction(1, 2)
            x[n - 1] -= Fraction(1, 2)
        else:
            for j in range(n):
                x[j] += Fraction(1, 2)
    return x


def squared_points(x0) -> np.ndarray:
    sq = tuple(int(4 * v * v) for v in x0)                     # (2x)^2: integers
    return np.array(sorted(set(itertools.permutations(sq))), dtype=np.int64)


class Filtration:
    """V_e (polynomials of degree <= e restricted to the points), as RREF bases mod p, for e = 0..top."""

    def __init__(self, P: np.ndarray, p: int):
        self.p, self.N, self.n = p, len(P), P.shape[1]
        self.Y = [P[:, i] % p for i in range(self.n)]
        sp = Space(self.N, p)
        new = sp.add(np.ones((1, self.N), dtype=np.int64))
        self.V = [(sp.E.copy(), list(sp.piv))]
        while sp.dim < self.N:
            cand = np.vstack([(new * yi) % p for yi in self.Y])
            new = sp.add(cand)
            if new.shape[0] == 0:
                raise RuntimeError("stalled")
            self.V.append((sp.E.copy(), list(sp.piv)))
        self.top = len(self.V) - 1

    def basis(self, e):
        if e < 0:
            return np.zeros((0, self.N), dtype=np.int64)
        return self.V[min(e, self.top)][0]

    def span(self, *blocks) -> Space:
        sp = Space(self.N, self.p)
        for B in blocks:
            if B.shape[0]:
                sp.add(B)
        return sp


def monomial(F: Filtration, idx) -> np.ndarray:
    v = np.ones(F.N, dtype=np.int64)
    for i in idx:
        v = (v * F.Y[i]) % F.p
    return v


def cumulative_pair_dims(F: Filtration, k: int) -> dict:
    """Same as pair_dims, but F_d taken cumulatively (F_d includes F_{d-1}, which matters when the parities of k and n-k differ)."""
    n, N = F.n, F.N
    yS = monomial(F, range(k))
    dims, d = {}, 0
    sp = Space(N, F.p)
    while sp.dim < N:
        before = sp.dim
        if (d - k) >= 0 and (d - k) % 2 == 0:
            sp.add((F.basis((d - k) // 2) * yS) % F.p)
        if (d - n + k) >= 0 and (d - n + k) % 2 == 0:
            sp.add(F.basis((d - n + k) // 2))
        if sp.dim > before:
            dims[d] = sp.dim - before
        d += 1
        if d > 4 * n * n + 10:
            raise RuntimeError("no saturation")
    return dims


def quotient_dims(F: Filtration, S_comp) -> dict:
    """dim (R_Y / y_T R_Y) by y-degree e, T = S_comp: dim V_e - dim(y_T V_{e-|T|} + V_{e-1})."""
    yT = monomial(F, S_comp)
    t = len(S_comp)
    out = {}
    for e in range(F.top + 1):
        Ve = F.basis(e).shape[0]
        U = F.span((F.basis(e - t) * yT) % F.p, F.basis(e - 1)).dim
        if Ve - U:
            out[e] = Ve - U
    return out


def d_ring_sets(n):
    for rest in itertools.product("01", repeat=n - 2):
        yield f"D{n}:" + "".join(rest) + "10"


def pd2() -> None:
    t0 = time.time()
    res = []
    for n in range(4, 7):
        for cons in d_ring_sets(n):
            P = squared_points(base_corner_D(cons))
            per_p = []
            for p in PRIMES:
                F = Filtration(P, p)
                pairs = []
                for k in range(0, n // 2 + 1):
                    g = cumulative_pair_dims(F, k)
                    qS = quotient_dims(F, list(range(k, n)))            # x^S part, S = [k]: R_Y / y_{S^c}
                    qC = quotient_dims(F, list(range(k)))               # x^{S^c} part: R_Y / y_S
                    pred = {}
                    for e, v in qS.items():
                        pred[k + 2 * e] = pred.get(k + 2 * e, 0) + v
                    for e, v in qC.items():
                        pred[n - k + 2 * e] = pred.get(n - k + 2 * e, 0) + v
                    pairs.append({"k": k, "grF": g, "quotient": pred, "agree": g == pred,
                                  "dim_grF": sum(g.values()), "dim_quotient": sum(pred.values())})
                per_p.append(pairs)
            assert json.dumps(per_p[0], sort_keys=True) == json.dumps(per_p[1], sort_keys=True), "primes disagree"
            pairs = per_p[0]
            ok = all(pr["agree"] for pr in pairs)
            hilb = {}
            for pr in pairs:
                k = pr["k"]
                mult = math.comb(n, k) if 2 * k != n else math.comb(n, k) // 2
                for d, v in pr["grF"].items():
                    hilb[d] = hilb.get(d, 0) + mult * v
            res.append({"construction": cons, "x0_times2": [int(2 * v) for v in base_corner_D(cons)], "Y": len(P),
                        "corners": len(P) * 2 ** (n - 1), "agree": ok, "pairs": pairs,
                        "hilbert": [hilb.get(d, 0) for d in range(max(hilb) + 1)]})
            print(f"{cons}: |Y|={len(P)} corners={len(P) * 2 ** (n - 1)}: PD2 {'holds' if ok else 'FAILS'} "
                  f"{[(pr['k'], pr['dim_grF'], pr['dim_quotient']) for pr in pairs]} [{time.time() - t0:.0f}s]", flush=True)
    held = len(res) == 28 and all(r["agree"] for r in res)
    print(f"PD2 {'HELD' if held else 'FAILED'}: {sum(r['agree'] for r in res)}/{len(res)} [{time.time() - t0:.0f}s]", flush=True)
    save("PD2", {"held": held, "ring_sets": len(res), "rows": res, "primes": PRIMES, "seconds": round(time.time() - t0)})


def pd1() -> None:
    import pyarrow.parquet as pq
    t0 = time.time()
    rows = [r for r in pq.read_table(OUT / "ladder_shapes.parquet").to_pylist() if str(r["construction"]).startswith("D")]
    res = []
    for r in sorted(rows, key=lambda r: (r["dim"], r["corners"])):
        cons = r["construction"]
        n = int(cons.split(":")[0][1:])
        P = squared_points(base_corner_D(cons))
        F = Filtration(P, PRIMES[0])
        hilb = {}
        for k in range(0, n // 2 + 1):
            mult = math.comb(n, k) if 2 * k != n else math.comb(n, k) // 2
            for d, v in cumulative_pair_dims(F, k).items():
                hilb[d] = hilb.get(d, 0) + mult * v
        pred = [hilb.get(d, 0) for d in range(max(hilb) + 1)]
        meas = list(r["layer_dims"])
        saturated = sum(meas) == r["corners"]
        ok = (pred == meas) if saturated else (pred[:len(meas)] == meas)
        assert sum(pred) == r["corners"], (cons, sum(pred), r["corners"])
        res.append({"construction": cons, "shape": r["shape"], "corners": r["corners"], "saturated": saturated,
                    "predicted": pred, "measured": meas, "agree": ok})
        print(f"{cons} ({r['corners']} corners, {'saturated' if saturated else 'prefix'}): {'agree' if ok else 'DIFFER'} "
              f"pred={pred} meas={meas}", flush=True)
    held = len(res) == 31 and all(x["agree"] for x in res)
    print(f"PD1 {'HELD' if held else 'FAILED'}: {sum(x['agree'] for x in res)}/{len(res)} [{time.time() - t0:.0f}s]", flush=True)
    save("PD1", {"held": held, "shapes": len(res), "rows": res})


if __name__ == "__main__":
    {"pd1": pd1, "pd2": pd2}[sys.argv[1]]()
