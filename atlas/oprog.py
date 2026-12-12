"""Tools for stop 49 (operations research, mathematical programming): an exact simplex method, edge graphs of
polytopes and their diameters, the assignment problem, maximum flow, shortest tours, vertex cover."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment, linprog, milp, LinearConstraint, Bounds
from scipy.sparse.csgraph import maximum_flow, shortest_path
from scipy.spatial import cKDTree


# ---------------------------------------------------------------- exact simplex (max c.x, A x <= b, x >= 0, b >= 0)
def klee_minty(d):
    c = [Fraction(10) ** (d - j) for j in range(1, d + 1)]
    A = [[Fraction(2 * 10 ** (i - j)) if j < i else (Fraction(1) if j == i else Fraction(0)) for j in range(1, d + 1)] for i in range(1, d + 1)]
    b = [Fraction(100) ** (i - 1) for i in range(1, d + 1)]
    return c, A, b


def simplex(c, A, b, rule="dantzig", limit=100000):
    """Tableau simplex from the origin (slack basis). rule 'dantzig': entering = largest reduced cost (ties: lowest index);
    'bland': lowest index with positive reduced cost. Leaving: least ratio, ties to the lowest basic index.
    Returns (pivots, path of x, optimum value)."""
    m, n = len(A), len(c)
    T = [list(A[i]) + [Fraction(1) if k == i else Fraction(0) for k in range(m)] + [b[i]] for i in range(m)]
    z = [ci for ci in c] + [Fraction(0)] * m + [Fraction(0)]           # reduced costs, value in the last place (negated)
    basis = [n + i for i in range(m)]
    xs = lambda: tuple(next((T[r][-1] for r in range(m) if basis[r] == j), Fraction(0)) for j in range(n))
    path, pivots = [xs()], 0
    while pivots < limit:
        cand = [j for j in range(n + m) if z[j] > 0]
        if not cand:
            break
        e = max(cand, key=lambda j: (z[j], -j)) if rule == "dantzig" else min(cand)
        rows = [r for r in range(m) if T[r][e] > 0]
        assert rows, "unbounded"
        best = min(T[r][-1] / T[r][e] for r in rows)
        r = min((r for r in rows if T[r][-1] / T[r][e] == best), key=lambda r: basis[r])
        piv = T[r][e]
        T[r] = [v / piv for v in T[r]]
        for k in range(m):
            if k != r and T[k][e] != 0:
                f = T[k][e]
                T[k] = [a - f * bb for a, bb in zip(T[k], T[r])]
        f = z[e]
        z = [a - f * bb for a, bb in zip(z, T[r])]
        basis[r] = e
        pivots += 1
        path.append(xs())
    return pivots, path, -z[-1]


# ---------------------------------------------------------------- edge graphs
def edge_graph(X, rel=1e-6):
    tree = cKDTree(X)
    dist, _ = tree.query(X, k=2)
    m = float(dist[:, 1].min())
    pairs = tree.query_pairs(m * (1 + rel), output_type="ndarray")
    return pairs, m


def adjacency(n, pairs):
    A = sp.coo_matrix((np.ones(2 * len(pairs)), (np.r_[pairs[:, 0], pairs[:, 1]], np.r_[pairs[:, 1], pairs[:, 0]])), shape=(n, n)).tocsr()
    return A


def distances_from(A, s=0):
    return shortest_path(A, method="D", unweighted=True, indices=s)


def bipartite(A):
    d = distances_from(A, 0)
    coo = A.tocoo()
    return bool(np.all((d[coo.row] + d[coo.col]) % 2 == 1))


# ---------------------------------------------------------------- assignment
def assignment_lp(C):
    n = len(C)
    rows = []
    for i in range(n):
        r = np.zeros(n * n); r[i * n:(i + 1) * n] = 1; rows.append(r)
    for j in range(n):
        r = np.zeros(n * n); r[j::n] = 1; rows.append(r)
    Aeq, beq = np.array(rows), np.ones(2 * n)
    res = linprog(C.ravel(), A_eq=Aeq, b_eq=beq, bounds=(0, None), method="highs-ds")
    assert res.status == 0
    return res.x.reshape(n, n), float(res.fun), float(res.eqlin.marginals @ beq)


def brute_force_assignment(C):
    n = len(C)
    P = np.array(list(itertools.permutations(range(n))))
    return float(C[np.arange(n)[None, :], P].sum(axis=1).min())


def hungarian(C):
    r, c = linear_sum_assignment(C)
    return float(C[r, c].sum())


# ---------------------------------------------------------------- flows
def edge_flow(n, pairs, s, t):
    A = sp.coo_matrix((np.ones(2 * len(pairs), dtype=np.int32), (np.r_[pairs[:, 0], pairs[:, 1]], np.r_[pairs[:, 1], pairs[:, 0]])), shape=(n, n)).tocsr()
    return int(maximum_flow(A, s, t).flow_value)


def vertex_paths(n, pairs, s, t):
    """Internally corner-disjoint s-t paths: corner v split into v (in) and n + v (out) joined with capacity 1 (n for s, t)."""
    rows, cols, cap = [], [], []
    for v in range(n):
        rows.append(v); cols.append(n + v); cap.append(n if v in (s, t) else 1)
    for a, b in pairs:
        rows += [n + a, n + b]; cols += [b, a]; cap += [1, 1]
    A = sp.coo_matrix((np.array(cap, dtype=np.int32), (rows, cols)), shape=(2 * n, 2 * n)).tocsr()
    return int(maximum_flow(A, s, n + t).flow_value)


# ---------------------------------------------------------------- tours
def held_karp(D):
    n = len(D)
    full = 1 << n
    dp = np.full((full, n), np.inf)
    dp[1, 0] = 0.0
    for mask in range(1, full):
        if not mask & 1:
            continue
        row = dp[mask]
        for j in np.nonzero(np.isfinite(row))[0]:
            new = row[j] + D[j]
            for k in range(n):
                if not (mask >> k) & 1:
                    nm = mask | (1 << k)
                    if new[k] < dp[nm, k]:
                        dp[nm, k] = new[k]
    return float((dp[full - 1] + D[:, 0]).min())


def hamiltonian_cycle(n, pairs, rng, attempts=20, limit=200000):
    """Depth-first search for a cycle through every corner along edges, next corner by fewest onward choices
    (Warnsdorff), ties at random, with backtracking up to a step limit per attempt. Returns (cycle or None, steps)."""
    nb = [[] for _ in range(n)]
    for a, b in pairs:
        nb[a].append(int(b)); nb[b].append(int(a))
    total = 0
    for _ in range(attempts):
        seen = np.zeros(n, dtype=bool)
        free = np.array([len(x) for x in nb])
        path = [0]; seen[0] = True
        for w in nb[0]:
            free[w] -= 1
        stack = []
        def options(v):
            c = [w for w in nb[v] if not seen[w]]
            rng.shuffle(c)
            return sorted(c, key=lambda w: free[w])
        stack.append(options(0))
        steps = 0
        while stack and steps < limit:
            steps += 1
            if len(path) == n:
                if 0 in nb[path[-1]]:
                    return path, total + steps
            if stack[-1]:
                w = stack[-1].pop(0)
                seen[w] = True; path.append(w)
                for u in nb[w]:
                    free[u] -= 1
                stack.append(options(w) if len(path) < n else [])
            else:
                stack.pop()
                w = path.pop(); seen[w] = False
                for u in nb[w]:
                    free[u] += 1
        total += steps
    return None, total


# ---------------------------------------------------------------- vertex cover
def cover_lp(n, pairs):
    A = np.zeros((len(pairs), n))
    A[np.arange(len(pairs)), pairs[:, 0]] = -1
    A[np.arange(len(pairs)), pairs[:, 1]] = -1
    res = linprog(np.ones(n), A_ub=sp.csr_matrix(A), b_ub=-np.ones(len(pairs)), bounds=(0, 1), method="highs-ds")
    assert res.status == 0
    return float(res.fun), res.x


def cover_ip(n, pairs, time_limit=120):
    A = sp.coo_matrix((np.ones(2 * len(pairs)), (np.r_[np.arange(len(pairs)), np.arange(len(pairs))], np.r_[pairs[:, 0], pairs[:, 1]])), shape=(len(pairs), n)).tocsr()
    res = milp(np.ones(n), constraints=LinearConstraint(A, lb=1, ub=np.inf), integrality=np.ones(n), bounds=Bounds(0, 1), options={"time_limit": time_limit})
    return (float(round(res.fun)) if res.x is not None else None), int(res.status), float(res.mip_gap) if res.mip_gap is not None else None


def hamiltonian_pruned(n, pairs, rng, attempts=10, limit=2_000_000):
    """Amendment 1: depth-first search from corner 0 with three prunings after each step: (1) every corner off the path
    keeps at least two usable neighbours (off the path, or one of the path's two ends); (2) the corners off the path,
    with the new end, stay connected and can still reach the start; (3) a neighbour of the end left with exactly two
    usable neighbours is taken next (two such: go back). Otherwise next by fewest onward choices, ties at random.
    Returns (cycle or None, steps used in all attempts)."""
    nb = [[] for _ in range(n)]
    for a, b in pairs:
        nb[int(a)].append(int(b)); nb[int(b)].append(int(a))
    nbs = [set(x) for x in nb]
    start, total = 0, 0
    for _ in range(attempts):
        on = [False] * n
        free = [len(x) for x in nb]
        path = [start]
        on[start] = True
        for x in nb[start]:
            free[x] -= 1

        def usable(u, end):
            return free[u] + (end in nbs[u]) + (start != end and start in nbs[u])

        def choices(end):
            off = [u for u in nb[end] if not on[u]]
            forced = [u for u in off if usable(u, end) == 2]
            if len(forced) > 1 and len(path) < n - 1:
                return []
            if forced:
                return forced[:1]
            rng.shuffle(off)
            return sorted(off, key=lambda u: free[u])

        def valid(prev, end):
            if len(path) == n:
                return start in nbs[end]
            for u in nb[prev]:
                if not on[u] and usable(u, end) < 2:
                    return False
            seen, todo, reach_start = {end}, [end], start in nbs[end]
            while todo:
                v = todo.pop()
                for u in nb[v]:
                    if not on[u] and u not in seen:
                        seen.add(u); todo.append(u)
                        reach_start = reach_start or start in nbs[u]
            return len(seen) - 1 == n - len(path) and reach_start

        stack = [choices(start)]
        steps = 0
        while stack and steps < limit:
            if not stack[-1]:
                stack.pop()
                if len(path) > 1:
                    w = path.pop(); on[w] = False
                    for x in nb[w]:
                        free[x] += 1
                continue
            w = stack[-1].pop(0)
            steps += 1
            prev = path[-1]
            path.append(w); on[w] = True
            for x in nb[w]:
                free[x] -= 1
            if valid(prev, w):
                if len(path) == n:
                    return path, total + steps
                stack.append(choices(w))
            else:
                path.pop(); on[w] = False
                for x in nb[w]:
                    free[x] += 1
        total += steps
    return None, total
