"""Tools for stop 33 (difference and functional equations): walks and recurrences, friezes and triangulations,
recurrences that repeat, Rogers's dilogarithm, the pentagram map, power series for Schroeder's equation, Chebyshev's
polynomials, Bernoulli's and Stirling's numbers."""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
from scipy.special import spence


# ---------------------------------------------------------------- walks and linear recurrences
def edge_graph(X):
    """Adjacency matrix (whole numbers) of the corners of a polytope: joined when at the smallest distance."""
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=2)
    d = D[D > 1e-9].min()
    return (np.abs(D - d) < 1e-6).astype(int).astype(object)


def closed_walks(A, steps):
    """diag(A^t) for t = 0 .. steps, with exact whole numbers."""
    n = len(A)
    P = np.array([[int(i == j) for j in range(n)] for i in range(n)], dtype=object)
    out = []
    for _ in range(steps + 1):
        out.append([int(P[i, i]) for i in range(n)])
        P = P.dot(A)
    return out


def exact_rank(M):
    """Rank of a matrix of fractions, and the reduced rows."""
    M = [[Fraction(x) for x in r] for r in M]
    rank, col, rows, cols = 0, 0, len(M), len(M[0])
    while rank < rows and col < cols:
        piv = next((r for r in range(rank, rows) if M[r][col] != 0), None)
        if piv is None:
            col += 1
            continue
        M[rank], M[piv] = M[piv], M[rank]
        M[rank] = [x / M[rank][col] for x in M[rank]]
        for r in range(rows):
            if r != rank and M[r][col] != 0:
                M[r] = [x - M[r][col] * y for x, y in zip(M[r], M[rank])]
        rank += 1
        col += 1
    return rank


def shortest_recurrence(w):
    """The least r with w(t + r) = c_0 w(t) + ... + c_(r-1) w(t + r - 1) for all t available, and the c's (fractions)."""
    m = (len(w) + 1) // 2
    r = exact_rank([[w[i + j] for j in range(m)] for i in range(m)])
    # solve the r by r system
    Aug = [[Fraction(w[i + j]) for j in range(r)] + [Fraction(w[i + r])] for i in range(r)]
    for c in range(r):
        p = next(k for k in range(c, r) if Aug[k][c] != 0)
        Aug[c], Aug[p] = Aug[p], Aug[c]
        Aug[c] = [x / Aug[c][c] for x in Aug[c]]
        for k in range(r):
            if k != c and Aug[k][c] != 0:
                Aug[k] = [x - Aug[k][c] * y for x, y in zip(Aug[k], Aug[c])]
    coeff = [Aug[i][r] for i in range(r)]
    holds = all(w[t + r] == sum(c * w[t + i] for i, c in enumerate(coeff)) for t in range(len(w) - r))
    return r, coeff, holds


# ---------------------------------------------------------------- friezes and triangulations
def triangulations(n):
    """Every triangulation of the polygon with corners 0 .. n-1, as a list of triangles."""
    def tri(vs):
        if len(vs) < 3:
            return [[]]
        out = []
        for k in range(1, len(vs) - 1):
            for left in tri(vs[:k + 1]):
                for right in tri(vs[k:]):
                    out.append(left + [(vs[0], vs[k], vs[-1])] + right)
        return out
    return tri(list(range(n)))


def frieze_rows(a, rows=None):
    """row(0) = 1, row(1)(i) = a_i, row(k+1)(i) = a_(i+k) row(k)(i) - row(k-1)(i), for k up to n - 1 (or `rows`)."""
    n = len(a)
    out = [[0] * n, [1] * n]                                           # row(-1), row(0)
    for k in range(rows if rows is not None else n - 1):
        out.append([a[(i + k) % n] * out[-1][i] - out[-2][i] for i in range(n)])
    return out[1:]                                                     # rows 0 .. n-1


def closes(a):
    """Rows 1 .. n-3 positive, row n-2 all 1, row n-1 all 0."""
    n = len(a)
    R = frieze_rows(a)
    return all(x > 0 for r in R[1:n - 2] for x in r) and all(x == 1 for x in R[n - 2]) and all(x == 0 for x in R[n - 1])


def monodromy(a):
    """The product of the matrices [[a_i, -1], [1, 0]]: every solution of V(j+1) = a_j V(j) - V(j-1) is carried by it
    over one turn of the sequence."""
    M = [[1, 0], [0, 1]]
    for x in a:
        M = [[x * M[0][0] - M[1][0], x * M[0][1] - M[1][1]], [M[0][0], M[0][1]]]
    return M


def necklace(a):
    """The smallest of the sequence's rotations and reflections."""
    n = len(a)
    return min(tuple(s[(i + k) % n] for i in range(n)) for s in (list(a), list(a)[::-1]) for k in range(n))


# ---------------------------------------------------------------- recurrences that repeat; Rogers's dilogarithm
def run(rule, start, steps):
    """The sequence started with `start` and continued by rule(last terms) for `steps` more terms."""
    xs = list(start)
    for _ in range(steps):
        xs.append(rule(xs))
    return xs


def period_of(xs, order, longest=60):
    """The least p with the first `order` terms repeating after p and after 2p steps; None if there is none up to `longest`."""
    for p in range(1, longest + 1):
        if len(xs) >= 2 * p + order and xs[p:p + order] == xs[:order] and xs[2 * p:2 * p + order] == xs[:order]:
            return p
    return None


def rogers(x):
    """L(x) = Li2(x) + (1/2) log x log(1 - x) for 0 < x < 1; L(0) = 0, L(1) = pi^2/6."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return math.pi ** 2 / 6
    return float(spence(1 - x)) + 0.5 * math.log(x) * math.log(1 - x)


# ---------------------------------------------------------------- the pentagram map
def pentagram(P):
    """Corner i of the image = the crossing of the lines v_(i-1) v_(i+1) and v_i v_(i+2)."""
    n = len(P)
    H = np.hstack([P, np.ones((n, 1))])
    out = []
    for i in range(n):
        p = np.cross(np.cross(H[i - 1], H[(i + 1) % n]), np.cross(H[i], H[(i + 2) % n]))
        out.append(p[:2] / p[2])
    return np.array(out)


def projective_map(src, dst):
    """The 3 by 3 matrix carrying four points of the plane to four others (no three on a line)."""
    def frame(pts):
        H = np.hstack([pts, np.ones((4, 1))])
        lam = np.linalg.solve(H[:3].T, H[3])
        return H[:3].T * lam[None, :]
    return frame(dst) @ np.linalg.inv(frame(src))


def projective_distance(P, Q):
    """The least, over rotations and reflections of the labels of Q, of the largest distance between M(P_i) and Q_i,
    M being the projective map fixed by the first four corners; with the relabelling that gives it. Distances are
    in units of the size of Q."""
    n = len(P)
    size = np.linalg.norm(Q - Q.mean(axis=0), axis=1).max()
    HP = np.hstack([P, np.ones((n, 1))])
    best = (math.inf, None)
    for flip in (False, True):
        for k in range(n):
            idx = [(k - i) % n if flip else (k + i) % n for i in range(n)]
            R = Q[idx]
            try:
                M = projective_map(P[:4], R[:4])
            except np.linalg.LinAlgError:
                continue
            img = HP @ M.T
            if np.abs(img[:, 2]).min() < 1e-12:
                continue
            err = float(np.linalg.norm(img[:, :2] / img[:, 2:3] - R, axis=1).max() / size)
            if err < best[0]:
                best = (err, ("reflection" if flip else "rotation", k))
    return best


def random_convex_polygon(n, rng):
    """Corners at sorted random angles and radii between 0.7 and 1.3, redrawn until convex."""
    while True:
        ang = np.sort(rng.uniform(0, 2 * math.pi, n))
        P = np.stack([np.cos(ang), np.sin(ang)], axis=1) * rng.uniform(0.7, 1.3, n)[:, None]
        e1, e2 = np.roll(P, -1, axis=0) - P, np.roll(P, -2, axis=0) - np.roll(P, -1, axis=0)
        if (e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0] > 0.05).all():
            return P


def cross_ratio(a, b, c, d):
    """(a - b)(c - d) / ((a - c)(b - d)) for four points on one line, measured along it."""
    u = (d - a) / np.linalg.norm(d - a) if np.linalg.norm(d - a) > 1e-12 else (c - a) / np.linalg.norm(c - a)
    ta, tb, tc, td = (float(p @ u) for p in (a, b, c, d))
    return (ta - tb) * (tc - td) / ((ta - tc) * (tb - td))


def corner_invariants(P):
    """Two cross ratios per corner, after Schwartz (as I recall them): on the line v_(i-2) v_(i-1), the points v_(i-2),
    v_(i-1) and the crossings with the lines v_i v_(i+1) and v_(i+1) v_(i+2); on the line v_(i+2) v_(i+1), the
    crossings with v_(i-2) v_(i-1) and v_(i-1) v_i and the points v_(i+1), v_(i+2)."""
    n = len(P)
    H = np.hstack([P, np.ones((n, 1))])
    line = lambda i, j: np.cross(H[i % n], H[j % n])

    def meet(l1, l2):
        p = np.cross(l1, l2)
        return p[:2] / p[2]

    xs, ys = [], []
    for i in range(n):
        L1, L2 = line(i - 2, i - 1), line(i + 2, i + 1)
        xs.append(cross_ratio(P[(i - 2) % n], P[(i - 1) % n], meet(L1, line(i, i + 1)), meet(L1, L2)))
        ys.append(cross_ratio(meet(L2, L1), meet(L2, line(i - 1, i)), P[(i + 1) % n], P[(i + 2) % n]))
    return xs, ys


# ---------------------------------------------------------------- power series, Chebyshev
def series_compose(outer, inner, degree):
    """outer(inner(x)) up to x^degree; both lists of fractions from the constant term; inner has no constant term."""
    out = [Fraction(0)] * (degree + 1)
    power = [Fraction(1)] + [Fraction(0)] * degree
    for c in outer:
        for k in range(degree + 1):
            out[k] += c * power[k]
        nxt = [Fraction(0)] * (degree + 1)
        for i, a in enumerate(power):
            if a:
                for j, b in enumerate(inner):
                    if i + j <= degree:
                        nxt[i + j] += a * b
        power = nxt
    return out


def schroeder_series(f, multiplier, degree):
    """The series s = x + c_2 x^2 + ... with s(f(x)) = multiplier s(x), found one coefficient at a time."""
    s = [Fraction(0), Fraction(1)]
    for d in range(2, degree + 1):
        trial = s + [Fraction(0)]
        lhs = series_compose(trial, f, d)[d]                           # the coefficient of x^d without c_d
        # adding c_d x^d to s adds c_d f'(0)^d x^d on the left and multiplier c_d on the right
        s.append(lhs / (multiplier - Fraction(f[1]) ** d))
    return s


def chebyshev(n):
    """Coefficients of T_n from the constant term up, whole numbers."""
    a, b = [1], [0, 1]
    if n == 0:
        return a
    for _ in range(n - 1):
        c = [0] + [2 * x for x in b]
        for i, x in enumerate(a):
            c[i] -= x
        a, b = b, c
    return b


def poly_compose(p, q):
    """p(q(x)) for whole-number coefficient lists."""
    out, power = [0], [1]
    for c in p:
        out = [x + c * y for x, y in zip(out + [0] * (len(power) - len(out)), power)]
        nxt = [0] * (len(power) + len(q) - 1)
        for i, a in enumerate(power):
            for j, b in enumerate(q):
                nxt[i + j] += a * b
        power = nxt
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


# ---------------------------------------------------------------- difference calculus
def bernoulli(top):
    """B_0 .. B_top with B_1 = -1/2, from sum over j < m of C(m+1, j) B_j = -(m+1) B_m."""
    B = [Fraction(1)]
    for m in range(1, top + 1):
        B.append(-sum(math.comb(m + 1, j) * B[j] for j in range(m)) / (m + 1))
    return B


def stirling_by_differences(n, k):
    """The k-th forward difference of x^n at 0, over k!."""
    return Fraction(sum((-1) ** (k - j) * math.comb(k, j) * j ** n for j in range(k + 1)), math.factorial(k))
