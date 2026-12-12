"""Tools for stop 42 (game theory, economics, finance): the value of a zero-sum game by linear programming, Nash
equilibria by support enumeration, Condorcet counts over all profiles, Shapley-Shubik indices, binomial option trees."""
from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog


def game_value(A):
    """Value and an optimal mixed strategy of the row player (maximiser) of the matrix game A."""
    m, n = A.shape
    shift = A.min() - 1.0
    B = A - shift                                                       # positive payoffs
    res = linprog(np.ones(m), A_ub=-B.T, b_ub=-np.ones(n), bounds=[(0, None)] * m, method="highs")
    x = res.x / res.x.sum()
    return 1 / res.x.sum() + shift, x


def column_value(A):
    """Value from the column player's side (minimiser), for checking minimax."""
    v, y = game_value(-A.T)
    return -v, y


def support_equilibria(A, B, tol=1e-10):
    """All Nash equilibria of the bimatrix game (A, B) with supports of equal size (a nondegenerate game has no others)."""
    m, n = A.shape
    out = []
    for k in range(1, min(m, n) + 1):
        for I in itertools.combinations(range(m), k):
            for J in itertools.combinations(range(n), k):
                # column mix y on J makes rows in I indifferent; row mix x on I makes columns in J indifferent
                M = np.zeros((k + 1, k + 1))
                M[:k, :k] = A[np.ix_(I, J)]
                M[:k, k] = -1
                M[k, :k] = 1
                rhs = np.zeros(k + 1)
                rhs[k] = 1
                N_ = np.zeros((k + 1, k + 1))
                N_[:k, :k] = B[np.ix_(I, J)].T
                N_[:k, k] = -1
                N_[k, :k] = 1
                try:
                    sy = np.linalg.solve(M, rhs)
                    sx = np.linalg.solve(N_, rhs)
                except np.linalg.LinAlgError:
                    continue
                y_s, u = sy[:k], sy[k]
                x_s, v = sx[:k], sx[k]
                if (y_s < -tol).any() or (x_s < -tol).any():
                    continue
                x = np.zeros(m); x[list(I)] = x_s
                y = np.zeros(n); y[list(J)] = y_s
                if (A @ y).max() > u + tol or (x @ B).max() > v + tol:
                    continue
                out.append((x, y))
    return out


def condorcet_cycle_probability(n):
    """Exact chance (a fraction) that three candidates have no majority winner when n voters (odd) pick uniformly among the
    6 orders: sums over all compositions of n into the 6 orders, with multinomial weights."""
    orders = list(itertools.permutations(range(3)))
    prefers = [[[o.index(a) < o.index(b) for o in orders] for b in range(3)] for a in range(3)]
    total, cyc = 0, 0
    fact = [math.factorial(i) for i in range(n + 1)]
    for c in itertools.combinations(range(n + 5), 5):
        counts = [c[0]] + [c[i] - c[i - 1] - 1 for i in range(1, 5)] + [n + 4 - c[4]]
        w = fact[n]
        for k in counts:
            w //= fact[k]
        beats = lambda a, b: sum(k for k, p in zip(counts, prefers[a][b]) if p) * 2 > n
        winner = any(all(beats(a, b) for b in range(3) if b != a) for a in range(3))
        total += w
        cyc += 0 if winner else w
    return Fraction(cyc, total)


def shapley_shubik(weights, quota):
    """Shapley-Shubik indices of a weighted vote, exactly, by counting coalitions in which each player is pivotal."""
    n = len(weights)
    out = []
    for i in range(n):
        others = [w for j, w in enumerate(weights) if j != i]
        # number of coalitions of size s of the others with total weight t: dynamic programming
        table = {(0, 0): 1}
        for w in others:
            nxt = dict(table)
            for (s, t), c in table.items():
                nxt[(s + 1, t + w)] = nxt.get((s + 1, t + w), 0) + c
            table = nxt
        val = Fraction(0)
        for (s, t), c in table.items():
            if t < quota <= t + weights[i]:
                val += Fraction(c * math.factorial(s) * math.factorial(n - 1 - s), math.factorial(n))
        out.append(val)
    return out


def binomial_tree(S, K, r, sigma, T, N, kind="call", american=False):
    dt = T / N
    u = math.exp(sigma * math.sqrt(dt))
    d = 1 / u
    p = (math.exp(r * dt) - d) / (u - d)
    disc = math.exp(-r * dt)
    j = np.arange(N + 1)
    prices = S * u ** (N - j) * d ** j
    pay = (lambda s: np.maximum(s - K, 0.0)) if kind == "call" else (lambda s: np.maximum(K - s, 0.0))
    V = pay(prices)
    for step in range(N - 1, -1, -1):
        prices = prices[:-1] * d
        V = disc * (p * V[:-1] + (1 - p) * V[1:])
        if american:
            V = np.maximum(V, pay(prices))
    return float(V[0])
