"""Type B exotic Springer, proof attempt part 2: checks D1-D3 of docs/symmetry/exotic-proof-2-predictions.md.

  d1: T1's formula H~_nu[X + qY; q^2] against the exotic rows (∅; ν) for n = 10, computed mod p by scripts/exotic_rows_modp.jl
      (data/symmetry/exotic_rows_modp.json); the rows for n = 3..9 there are also compared with data/symmetry/exotic_rows.json.
  d2: numerical checks of the normalisations in the general proof:
      (a) Hall polynomials g^tau_{kappa pi}(t), computed from Hall-Littlewood products (Macdonald III (3.6)), against direct counts
          of x-stable subspaces over F_2 (n <= 5), F_3 (n <= 5) and F_5 (n <= 4);
      (b) Achar-Henderson Prop 5.8 with Theorem 5.2 at v = 0, t^{|beta|} sum g^tau_{kappa pi}(t^2) K~_{alpha kappa}(t^2)
          K~_{beta pi}(t^2), against the exotic rows (∅; τ), n = 3..10.
  d3: shapes with a zero block, n = 3..6 (56 ring sets): the corners' graded character from Proposition T2, with the orbit
      harmonics of the squared point sets Y_[k] computed exactly mod two primes, against the exotic row of the block rule's
      orbit; control (amendment A2): the z > 0 catalogue shapes' characters computed directly from their corners.
Writes data/symmetry/exotic_proof_2.json (one section per check; a run updates only its own section).
Run: OMP_NUM_THREADS=2 uv run python scripts/exotic_proof_2.py d1|d2|d3
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from exotic_compare import blocks, trim  # noqa: E402
from exotic_proof import kf2, lr, name_of, t1  # noqa: E402
from exotic_rule import rule  # noqa: E402
from ladder3_data import character, cocharge_kf, partitions, z  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"
RESULT = OUT / "exotic_proof_2.json"


def save(section: str, payload: dict) -> None:
    d = json.loads(RESULT.read_text()) if RESULT.exists() else {}
    d[section] = payload
    RESULT.write_text(json.dumps(d, indent=1, default=str))


def n_of(p) -> int:
    return sum(i * x for i, x in enumerate(p))


# ---------------------------------------------------------------- D1
def d1() -> None:
    t0 = time.time()
    modp = json.loads((OUT / "exotic_rows_modp.json").read_text())
    exact = json.loads((OUT / "exotic_rows.json").read_text())
    same = {}
    for g in sorted(exact, key=lambda s: int(s[1:])):
        a, b = exact[g]["rows"], modp[g]["rows"]
        same[g] = sorted(a) == sorted(b) and all([trim(x) for x in a[k]] == [trim(x) for x in b[k]] for k in a)
    print("rows mod p equal the exact rows:", same, flush=True)
    d = modp["B10"]
    params = [(tuple(p[0]), tuple(p[1])) for p in d["params"]]
    res, mism = [], []
    for key, row in sorted(d["rows"].items()):
        nu = tuple(int(x) for x in key.split(","))
        bad = []
        for j, (alpha, beta) in enumerate(params):
            pred = t1(nu, alpha, beta)
            if trim(row[j]) != trim(pred):
                bad.append((name_of((alpha, beta)), trim(row[j]), trim(pred)))
        res.append({"nu": list(nu), "agree": not bad})
        if bad:
            mism.append({"nu": list(nu), "first": bad[:3]})
    held = len(res) == 42 and all(e["agree"] for e in res) and all(same.values())
    out = {"held": held, "rows_B10": len(res), "agree_B10": sum(e["agree"] for e in res), "mismatches": mism[:10],
           "modp_rows_equal_exact_B3_B9": same, "modp_record_B10": d["record"], "polynomial_nonneg_B10": d["polynomial_nonneg"],
           "rows": res, "seconds": round(time.time() - t0)}
    print(f"D1 {'HELD' if held else 'FAILED'}: B10 {out['agree_B10']}/{out['rows_B10']} rows agree with T1 "
          f"[{out['seconds']}s]", flush=True)
    save("D1", out)


# ---------------------------------------------------------------- D2
def padd(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def pmul(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def pscale(a, c):
    return [c * x for x in a]


def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


@lru_cache(maxsize=None)
def kostka_charge(lam, mu):
    """K_{lam mu}(t) (charge version) = t^{n(mu)} K~(1/t), coefficients by degree."""
    c = list(cocharge_kf(lam, mu))
    if not any(c):
        return ()
    nm = n_of(mu)
    c = c + [0] * (nm + 1 - len(c))
    return tuple(ptrim(c[::-1]))


@lru_cache(maxsize=None)
def kmat(m):
    parts = partitions(m)
    K = [[list(kostka_charge(l, u)) for u in parts] for l in parts]
    N = len(parts)
    X = [[[] for _ in range(N)] for _ in range(N)]                 # K^{-1}, upper unitriangular in this order
    for j in range(N):
        X[j][j] = [1]
        for i in range(j - 1, -1, -1):
            acc = []
            for k in range(i + 1, j + 1):
                if K[i][k] and X[k][j]:
                    acc = padd(acc, pmul(K[i][k], X[k][j]))
            X[i][j] = ptrim(pscale(acc, -1))
    return parts, K, X


@lru_cache(maxsize=None)
def hall_g(tau, kappa, pi):
    """Hall polynomial g^tau_{kappa pi}(t) = t^{n(tau)-n(kappa)-n(pi)} f^tau_{kappa pi}(1/t), with f the structure constants
    of Hall-Littlewood P-functions: P_kappa P_pi = sum f^tau_{kappa pi}(t) P_tau (Macdonald III (3.6)). Coefficients by degree."""
    a, b, n = sum(kappa), sum(pi), sum(tau)
    pa, _, Xa = kmat(a)
    pb, _, Xb = kmat(b)
    pn, Kn, _ = kmat(n)
    ia, ib, it = pa.index(kappa), pb.index(pi), pn.index(tau)
    f = []
    for ja, alpha in enumerate(pa):
        if not Xa[ia][ja]:
            continue
        for jb, beta in enumerate(pb):
            if not Xb[ib][jb]:
                continue
            xx = pmul(Xa[ia][ja], Xb[ib][jb])
            for jg, gam in enumerate(pn):
                c = lr(gam, alpha, beta)
                if c and Kn[jg][it]:
                    f = padd(f, pscale(pmul(xx, Kn[jg][it]), c))
    f = ptrim(f)
    d = n_of(tau) - n_of(kappa) - n_of(pi)
    if not f:
        return ()
    assert len(f) <= d + 1, (tau, kappa, pi, f, d)
    f = f + [0] * (d + 1 - len(f))
    return tuple(ptrim(f[::-1]))


def peval(a, x):
    return sum(c * x ** i for i, c in enumerate(a))


def rank_mod(rows, q):
    A = [list(r) for r in rows]
    rk, ncol = 0, (len(A[0]) if A else 0)
    for c in range(ncol):
        piv = next((i for i in range(rk, len(A)) if A[i][c] % q), None)
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][c], q - 2, q)
        A[rk] = [(x * inv) % q for x in A[rk]]
        for i in range(len(A)):
            if i != rk and A[i][c] % q:
                f = A[i][c]
                A[i] = [(x - f * y) % q for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk


def subspaces(n, q):
    for k in range(n + 1):
        for piv in itertools.combinations(range(n), k):
            free = [(i, c) for i, p in enumerate(piv) for c in range(p + 1, n) if c not in piv]
            for vals in itertools.product(range(q), repeat=len(free)):
                G = [[0] * n for _ in range(k)]
                for i, p in enumerate(piv):
                    G[i][p] = 1
                for (i, c), v in zip(free, vals):
                    G[i][c] = v
                yield G


def jordan_rows(tau, n):
    """X^T for the nilpotent x of type tau (x e_j = e_{j-1} inside each block); row vectors w map to w X^T."""
    XT = [[0] * n for _ in range(n)]
    s = 0
    for part in tau:
        for j in range(1, part):
            XT[s + j][s + j - 1] = 1          # (w X^T)_{j-1} gets w_j
        s += part
    return XT


def matmul_rows(A, B, q):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) % q for j in range(len(B[0]))] for i in range(len(A))]


def type_from_ranks(r):
    blocks_ge = [r[i - 1] - r[i] for i in range(1, len(r))]
    lamT = [x for x in blocks_ge if x > 0]
    if not lamT:
        return ()
    return tuple(sum(1 for x in lamT if x > i) for i in range(lamT[0]))


def count_subspaces(tau, q):
    n = sum(tau)
    XT = jordan_rows(tau, n)
    powers = [[[int(i == j) for j in range(n)] for i in range(n)]]
    for _ in range(n):
        powers.append(matmul_rows(powers[-1], XT, q))
    counts = {}
    for G in subspaces(n, q):
        k = len(G)
        if k and rank_mod(G + matmul_rows(G, XT, q), q) != k:
            continue
        rw = [k] + [rank_mod(matmul_rows(G, powers[i], q), q) if k else 0 for i in range(1, n + 1)]
        rq = [n - k] + [rank_mod(powers[i] + G, q) - k for i in range(1, n + 1)]
        key = (type_from_ranks(rw), type_from_ranks(rq))
        counts[key] = counts.get(key, 0) + 1
    return counts


def d2() -> None:
    t0 = time.time()
    # (a) Hall polynomials against subspace counts
    a_res, a_bad = [], []
    for q, nmax in ((2, 5), (3, 5), (5, 4)):
        for n in range(1, nmax + 1):
            for tau in partitions(n):
                cnt = count_subspaces(tau, q)
                for k in range(n + 1):
                    for kappa in partitions(k):
                        for pi in partitions(n - k):
                            g = hall_g(tau, kappa, pi)
                            pred = peval(g, q) if g else 0
                            meas = cnt.get((kappa, pi), 0)
                            ok = pred == meas and (hall_g(tau, pi, kappa) == g)
                            a_res.append(ok)
                            if not ok and len(a_bad) < 10:
                                a_bad.append({"q": q, "tau": tau, "sub": kappa, "quotient": pi, "g": g, "count": meas})
        print(f"(a) q = {q}: done [{time.time() - t0:.0f}s]", flush=True)
    # (b) AH Prop 5.8 + Thm 5.2 at v = 0 against the exotic rows
    rows = json.loads((OUT / "exotic_rows.json").read_text())
    rows.update({"B10": json.loads((OUT / "exotic_rows_modp.json").read_text())["B10"]})
    b_res, b_bad = [], []
    for g in sorted(rows, key=lambda s: int(s[1:])):
        d = rows[g]
        params = [(tuple(p[0]), tuple(p[1])) for p in d["params"]]
        for key, row in d["rows"].items():
            tau = tuple(int(x) for x in key.split(","))
            for j, (alpha, beta) in enumerate(params):
                acc = []
                for kappa in partitions(sum(alpha)):
                    ka = kf2(alpha, kappa)
                    if not any(ka):
                        continue
                    for pi in partitions(sum(beta)):
                        kb = kf2(beta, pi)
                        hg = hall_g(tau, kappa, pi)
                        if not any(kb) or not hg:
                            continue
                        hg2 = [0] * (2 * len(hg) - 1)
                        for i, c in enumerate(hg):
                            hg2[2 * i] = c
                        acc = padd(acc, pmul(pmul(hg2, list(ka)), list(kb)))
                pred = [0] * sum(beta) + acc
                ok = trim(pred) == trim(row[j])
                b_res.append(ok)
                if not ok and len(b_bad) < 10:
                    b_bad.append({"group": g, "tau": tau, "char": name_of((alpha, beta)), "pred": trim(pred), "row": trim(row[j])})
        print(f"(b) {g}: {len(b_res)} entries so far, {b_res.count(False)} disagree [{time.time() - t0:.0f}s]", flush=True)
    out = {"a_hall_vs_counts": {"held": all(a_res), "entries": len(a_res), "failures": a_bad},
           "b_AH58_vs_rows": {"held": all(b_res), "entries": len(b_res), "failures": b_bad},
           "seconds": round(time.time() - t0)}
    print("D2 (a)", "HELD" if all(a_res) else "FAILED", len(a_res), "| (b)", "HELD" if all(b_res) else "FAILED", len(b_res), flush=True)
    save("D2", out)


# ---------------------------------------------------------------- D3
def is_prime(m: int) -> bool:
    if m < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if m % p == 0:
            return m == p
    d, s = m - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, m)
        if x in (1, m - 1):
            continue
        for _ in range(s - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


PRIMES = [p for p in range(2 ** 26 - 1, 2 ** 26 - 200, -1) if is_prime(p)][:2]


def rref_modp(A: np.ndarray, p: int) -> tuple[np.ndarray, list[int]]:
    A = A % p
    m, N = A.shape
    piv, r = [], 0
    for c in range(N):
        if r == m:
            break
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = (A[r] * pow(int(A[r, c]), p - 2, p)) % p
        f = A[:, c].copy()
        f[r] = 0
        rows = np.nonzero(f)[0]
        if len(rows):
            A[rows] = (A[rows] - (np.outer(f[rows], A[r]) % p)) % p
        piv.append(c)
        r += 1
    return A[:r], piv


def graded_traces(P: np.ndarray, imgs: list[np.ndarray], p: int) -> tuple[list[int], list[list[int]]]:
    """Exact orbit harmonics of the point set P (integer coordinates) mod p: dims of the layers of the degree filtration and
    the trace of each point permutation on each layer (lifted to integers)."""
    N, n = P.shape
    assert N * (p - 1) ** 2 < 2 ** 63
    Y = [P[:, i].astype(np.int64) % p for i in range(n)]
    E = np.ones((1, N), dtype=np.int64)
    piv = [0]
    C = E.copy()
    dims = [1]
    prev = [1] * len(imgs)
    tr_layers = [[1] * len(imgs)]
    while E.shape[0] < N:
        cand = np.vstack([(C * Y[i]) % p for i in range(n)])
        cand = (cand - (cand[:, piv] @ E) % p) % p
        new, newpiv = rref_modp(cand, p)
        if new.shape[0] == 0:
            raise RuntimeError("filtration stalled before saturation")
        E = (E - (E[:, newpiv] @ new) % p) % p
        E = np.vstack([E, new])
        piv = piv + newpiv
        C = new
        dims.append(int(new.shape[0]))
        pv = np.array(piv)
        cur = []
        for img in imgs:
            t = int(E[np.arange(len(piv)), img[pv]].sum() % p)
            cur.append(t if t <= p // 2 else t - p)
        tr_layers.append([a - b for a, b in zip(cur, prev)])
        prev = cur
    return dims, tr_layers


def perm_rep(rho: tuple[int, ...], sig: tuple[int, ...], k: int, n: int) -> list[int]:
    g = list(range(n))
    s = 0
    for part in rho:
        for j in range(part):
            g[s + j] = s + (j + 1) % part
        s += part
    s = k
    for part in sig:
        for j in range(part):
            g[s + j] = s + (j + 1) % part
        s += part
    return g


def t2_character(x0: np.ndarray) -> tuple[dict, dict]:
    """Proposition T2: graded multiplicity of each (alpha; beta) in R_X, from the squared point sets Y_[k], exactly mod two
    primes. Returns {(alpha, beta): [mult by degree]} and diagnostics."""
    n = len(x0)
    sq = np.rint(x0 ** 2).astype(np.int64)                     # x^2 = 2 c^2: integers for the sqrt2-scaled corners
    Y = np.array(sorted(set(itertools.permutations(sq.tolist()))), dtype=np.int64)
    out, diag = {}, {"Y": len(Y), "k": {}}
    for k in range(n + 1):
        Yk = Y[(Y[:, :k] != 0).all(axis=1)] if k else Y
        if len(Yk) == 0:
            continue
        index = {tuple(r): i for i, r in enumerate(Yk.tolist())}
        classes = [(rho, sig) for rho in partitions(k) for sig in partitions(n - k)]
        imgs = []
        for rho, sig in classes:
            g = perm_rep(rho, sig, k, n)
            moved = np.empty_like(Yk)
            moved[:, g] = Yk                                       # coordinate i moves to position g[i]
            imgs.append(np.array([index[tuple(r)] for r in moved.tolist()]))
        res = [graded_traces(Yk, imgs, p) for p in PRIMES]
        assert res[0] == res[1], "the two primes disagree"
        dims, trs = res[0]
        assert sum(dims) == len(Yk)
        diag["k"][k] = {"points": len(Yk), "layer_dims": dims}
        for d, tr in enumerate(trs):
            assert tr[classes.index(((1,) * k, (1,) * (n - k)))] == dims[d]
            for lam in partitions(k):                              # sign-twisted factor: beta
                for mu in partitions(n - k):                       # untwisted factor: alpha
                    m = sum(character(lam, rho) * character(mu, sig) * t / (z(rho) * z(sig))
                            for (rho, sig), t in zip(classes, tr))
                    mi = round(m)
                    assert abs(m - mi) < 1e-6 and mi >= 0, (m, lam, mu, d)
                    if mi:
                        v = out.setdefault((mu, lam), [])
                        deg = k + 2 * d
                        v.extend([0] * (deg + 1 - len(v)))
                        v[deg] += mi
    return out, diag


def d3() -> None:
    import pyarrow.parquet as pq
    from scipy.spatial import cKDTree
    from exotic_characters import base_corner, class_matrix, orbit
    from ladder_data import CAP, layers
    t0 = time.time()
    print("primes", PRIMES, flush=True)
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    res = []
    t2cache = {}
    for n in range(3, 7):
        names = ex[f"B{n}"]["charnames"]
        for ring in itertools.product("01", repeat=n):
            if ring[0] != "0" or "1" not in ring:                  # ring[0] is Bourbaki node n (short); zero block iff unringed
                continue
            cons = f"B{n}:" + "".join(ring)
            sizes, zero = blocks(cons)
            assert zero > 0
            xi = rule(sizes, zero)
            i = names.index(xi)
            pred, diag = t2_character(base_corner(cons))
            t2cache[cons] = pred
            bad = []
            for j, nm in enumerate(names):
                a, b = nm.split(".")
                key = (tuple(int(c) for c in a), tuple(int(c) for c in b))
                if trim(pred.get(key, [])) != trim(ex[f"B{n}"]["graded"][i][j]):
                    bad.append((nm, trim(pred.get(key, [])), trim(ex[f"B{n}"]["graded"][i][j])))
            res.append({"construction": cons, "blocks": sizes, "zero": zero, "xi": xi, "agree": not bad, "first": bad[:3],
                        "corners": int(2 ** (n - zero) * diag["Y"]), "diag": diag})
            print(f"{cons}: blocks {sizes} z={zero} xi={xi} corners {res[-1]['corners']}: "
                  f"{'agree' if not bad else 'DISAGREE ' + str(bad[:2])} [{time.time() - t0:.0f}s]", flush=True)
    held = len(res) == 56 and all(e["agree"] for e in res)
    # control (A2): z > 0 catalogue shapes, characters computed directly from the corners
    cl = json.loads((OUT / "exotic_classes.json").read_text())
    s2 = [r for r in pq.read_table(OUT / "ladder2_shapes.parquet").to_pylist() if str(r["construction"]).startswith("B")]
    ctrl = []
    for r in sorted(s2, key=lambda r: (r["dim"], r["corners"], r["shape"])):
        cons = r["construction"]
        sizes, zero = blocks(cons)
        g = cons.split(":")[0]
        n = int(g[1:])
        if not zero or n > 6:
            continue
        C = cl[g]
        X = orbit(base_corner(cons))
        Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
        H, _, saturated = layers(Xn, CAP[n])
        tree = cKDTree(X)
        chars = np.zeros((len(H), len(C["classnames"])))
        for c, name in enumerate(C["classnames"]):
            _, pidx = tree.query(X @ class_matrix(name, n).T)
            pinv = np.argsort(pidx)
            for k, Hk in enumerate(H):
                chars[k, c] = float((Hk * Hk[pinv]).sum())
        mult = np.round(chars @ (np.array(C["irr"], float) / np.array(C["centralizers"], float)).T).astype(int)
        pred = t2cache[cons]
        ok = True
        for j, nm in enumerate(C["charnames"]):
            a, b = nm.split(".")
            key = (tuple(int(x) for x in a), tuple(int(x) for x in b))
            pv = pred.get(key, []) + [0] * len(H)
            meas = [int(mult[k, j]) for k in range(len(H))]
            if (trim(pv) != trim(meas)) if saturated else (pv[:len(H)] != meas):
                ok = False
        ctrl.append({"shape": r["shape"], "construction": cons, "saturated": bool(saturated), "layers": len(H), "agree": ok})
    print(f"control: {len(ctrl)} catalogue shapes, {sum(not e['agree'] for e in ctrl)} disagree [{time.time() - t0:.0f}s]",
          flush=True)
    out = {"held": held, "ring_sets": len(res), "agree": sum(e["agree"] for e in res),
           "control": {"held": bool(ctrl) and all(e["agree"] for e in ctrl), "shapes": len(ctrl),
                       "saturated": sum(e["saturated"] for e in ctrl), "failures": [e for e in ctrl if not e["agree"]]},
           "primes": PRIMES, "results": res, "control_rows": ctrl, "seconds": round(time.time() - t0)}
    print(f"D3 {'HELD' if held else 'FAILED'}: {out['agree']}/{out['ring_sets']} ring sets agree; control "
          f"{'HELD' if out['control']['held'] else 'FAILED'} [{out['seconds']}s]", flush=True)
    save("D3", out)


# ---------------------------------------------------------------- D3, read (not predicted)
def kt_matrix(m):
    """K~_{alpha theta}(s) (cocharge) over partitions of m, upper triangular in partitions() order, diagonal s^{n(theta)}."""
    parts = partitions(m)
    return parts, [[ptrim(list(cocharge_kf(a, t))) for t in parts] for a in parts]


def pdiv_monomial(a, m):
    assert all(c == 0 for c in a[:m]), ("not divisible", a, m)
    return a[m:]


def solve_upper(parts, A, F):
    """Solve A G = F for G (columns independently), A upper triangular with monomial diagonal s^{n(theta)}."""
    N = len(parts)
    G = [[[] for _ in range(len(F[0]))] for _ in range(N)]
    for col in range(len(F[0])):
        for i in range(N - 1, -1, -1):
            acc = list(F[i][col])
            for k in range(i + 1, N):
                if A[i][k] and G[k][col]:
                    acc = padd(acc, pscale(pmul(A[i][k], G[k][col]), -1))
            G[i][col] = ptrim(pdiv_monomial(ptrim(acc), n_of(parts[i]))) if any(acc) else []
    return G


def ah_counts(xi_l, xi_m, q):
    """Achar-Henderson Prop 5.8(1): for (v, x) in O_(xi_l; xi_m) in normal form, count x-stable W with v in W by the
    Jordan types (type of x|_W, type of x|_{V/W})."""
    L = max(len(xi_l), len(xi_m))
    lm = list(xi_l) + [0] * (L - len(xi_l))
    nm = list(xi_m) + [0] * (L - len(xi_m))
    sizes = [a + b for a, b in zip(lm, nm)]
    n = sum(sizes)
    XT = [[0] * n for _ in range(n)]
    v = [0] * n
    s = 0
    for a, size in zip(lm, sizes):
        for j in range(1, size):
            XT[s + j][s + j - 1] = 1
        if a:
            v[s + a - 1] = 1
        s += size
    powers = [[[int(i == j) for j in range(n)] for i in range(n)]]
    for _ in range(n):
        powers.append(matmul_rows(powers[-1], XT, q))
    counts = {}
    for G in subspaces(n, q):
        k = len(G)
        if k == 0 or rank_mod(G + [v], q) != k or rank_mod(G + matmul_rows(G, XT, q), q) != k:
            continue
        rw = [k] + [rank_mod(matmul_rows(G, powers[i], q), q) for i in range(1, n + 1)]
        rq = [n - k] + [rank_mod(powers[i] + G, q) - k for i in range(1, n + 1)]
        key = (type_from_ranks(rw), type_from_ranks(rq))
        counts[key] = counts.get(key, 0) + 1
    return counts


def d3read() -> None:
    """For each zero-block ring set (n <= 6) and each k, solve K~_{(alpha;beta), xi}(t) = t^k sum_{theta, psi} G_{theta psi}(t^2)
    K~_{alpha theta}(t^2) K~_{beta psi}(t^2) for G (theta |- n-k, psi |- k), from the exotic row of xi (equal to the corners'
    ring by D3). Then: are the G polynomials with nonnegative coefficients; do they equal Achar-Henderson's counts of
    x-stable W containing v (Prop 5.8(1)) at q = 2, 3, 5; and how do they spread over the orbits of S_{n-k} x S_k on Y_[k]."""
    from exotic_characters import base_corner
    t0 = time.time()
    ex = json.loads((OUT / "exotic_springer.json").read_text())
    qs = {3: (2, 3, 5), 4: (2, 3, 5), 5: (2, 3), 6: (2,)}
    seen, out = {}, []
    for n in range(3, 7):
        names = ex[f"B{n}"]["charnames"]
        for ring in itertools.product("01", repeat=n):
            if ring[0] != "0" or "1" not in ring:
                continue
            cons = f"B{n}:" + "".join(ring)
            sizes, zero = blocks(cons)
            xi = rule(sizes, zero)
            i = names.index(xi)
            xl, xm = (tuple(int(c) for c in part) for part in xi.split("."))
            x0 = base_corner(cons)
            sq = tuple(int(v) for v in np.rint(x0 ** 2))
            Y = sorted(set(itertools.permutations(sq)))
            entry = {"construction": cons, "xi": xi, "k": {}}
            nonneg = True
            for k in range(n + 1):
                pa, A = kt_matrix(n - k)
                pb, B = kt_matrix(k)
                F = []
                for alpha in pa:
                    row = []
                    for beta in pb:
                        nm_ = "".join(map(str, alpha)) + "." + "".join(map(str, beta))
                        c = trim(ex[f"B{n}"]["graded"][i][names.index(nm_)])
                        assert all(x == 0 for d, x in enumerate(c) if (d - k) % 2 or d < k), (cons, nm_, c)
                        row.append(ptrim([c[d] for d in range(k, len(c), 2)]))
                    F.append(row)
                Gp = solve_upper(pa, A, F)                                   # A G' = F, G' = G B^T
                GT = solve_upper(pb, B, [list(r) for r in zip(*Gp)])          # B G^T = G'^T
                G = [list(r) for r in zip(*GT)]
                orbits = {}
                for y in Y:
                    if all(y[j] != 0 for j in range(k)):
                        key = (tuple(sorted(y[:k], reverse=True)), tuple(sorted(y[k:], reverse=True)))
                        orbits[key] = 1
                types = {}
                for first, last in orbits:
                    th = tuple(sorted(Counter_values(last), reverse=True))
                    ps = tuple(sorted(Counter_values(first), reverse=True))
                    types.setdefault((th, ps), []).append({"first_k": first, "last": last})
                Gd = {}
                for a_, th in enumerate(pa):
                    for b_, ps in enumerate(pb):
                        g = ptrim(G[a_][b_])
                        if g:
                            Gd[(th, ps)] = g
                            nonneg &= all(c >= 0 for c in g)
                consistent = all(sum(Gd.get(key, [])) == len(types.get(key, [])) for key in set(Gd) | set(types))
                entry["k"][k] = {"G": {f"{list(a)}|{list(b)}": g for (a, b), g in Gd.items()},
                                 "orbits": {f"{list(a)}|{list(b)}": len(o) for (a, b), o in types.items()},
                                 "G_at_1_equals_orbit_count": consistent}
            entry["G_nonneg"] = nonneg
            # Achar-Henderson counts
            cmp = []
            for q in qs[n]:
                if (xi, q) not in seen:
                    seen[(xi, q)] = ah_counts(xl, xm, q)
                cnt = seen[(xi, q)]
                pred = {}
                for k, rec in entry["k"].items():
                    for key, g in rec["G"].items():
                        th, ps = key.split("|")
                        pred[(tuple(json.loads(th)), tuple(json.loads(ps)))] = peval(g, q)
                cmp.append({"q": q, "agree": all(pred.get(key, 0) == cnt.get(key, 0) for key in set(pred) | set(cnt))})
            entry["ah_counts"] = cmp
            out.append(entry)
            print(f"{cons} xi={xi}: G nonneg {nonneg}, G(1) = orbit counts "
                  f"{all(r['G_at_1_equals_orbit_count'] for r in entry['k'].values())}, AH counts "
                  f"{[(c['q'], c['agree']) for c in cmp]} [{time.time() - t0:.0f}s]", flush=True)
    summary = {"ring_sets": len(out), "G_nonneg": sum(e["G_nonneg"] for e in out),
               "G_at_1_orbit_counts": sum(all(r["G_at_1_equals_orbit_count"] for r in e["k"].values()) for e in out),
               "ah_counts_agree": sum(all(c["agree"] for c in e["ah_counts"]) for e in out), "seconds": round(time.time() - t0)}
    print("D3 read:", summary, flush=True)
    save("D3_read", {"summary": summary, "rows": out})


def Counter_values(t):
    from collections import Counter
    return list(Counter(t).values())


if __name__ == "__main__":
    {"d1": d1, "d2": d2, "d3": d3, "d3read": d3read}[sys.argv[1]]()
