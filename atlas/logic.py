"""Tools for stop 56 (mathematical logic and foundations): exact characteristic polynomials and Sturm sequences, a DPLL
solver with model counting, busy-beaver enumeration, Ehrenfeucht-Fraisse games on linear orders, random 3-SAT, extension
axioms of random graphs."""
from __future__ import annotations

import sys
from fractions import Fraction
from functools import lru_cache

import numpy as np


# ---------------------------------------------------------------- polynomials (coefficients highest first)
def charpoly(A):
    """Faddeev-LeVerrier in exact integers: det(x I - A)."""
    n = len(A)
    A = [[int(v) for v in row] for row in A]
    c = [0] * (n + 1)
    c[0] = 1
    M = [[0] * n for _ in range(n)]
    for k in range(1, n + 1):
        AM = [[sum(A[i][t] * M[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        M = [[AM[i][j] + (c[k - 1] if i == j else 0) for j in range(n)] for i in range(n)]
        AM = [[sum(A[i][t] * M[t][j] for t in range(n)) for j in range(n)] for i in range(n)]
        tr = sum(AM[i][i] for i in range(n))
        assert tr % k == 0
        c[k] = -tr // k
    return c


def trim(p):
    p = list(p)
    while len(p) > 1 and p[0] == 0:
        p.pop(0)
    return p


def deriv(p):
    n = len(p) - 1
    return trim([p[i] * (n - i) for i in range(n)]) if n > 0 else [Fraction(0)]


def divmod_poly(a, b):
    a = [Fraction(x) for x in a]
    b = [Fraction(x) for x in trim(b)]
    q = []
    while len(a) >= len(b):                     # first run also stopped when the remainder hit 0, dropping trailing zeros of the quotient
        f = a[0] / b[0]
        q.append(f)
        a = [x - f * y for x, y in zip(a, b + [Fraction(0)] * (len(a) - len(b)))][1:]
    return q, trim(a) if a else [Fraction(0)]


def gcd_poly(a, b):
    a, b = trim([Fraction(x) for x in a]), trim([Fraction(x) for x in b])
    while any(b):
        _, r = divmod_poly(a, b)
        a, b = b, r
    return [x / a[0] for x in a]


def sturm_distinct_real_roots(p):
    p = trim([Fraction(x) for x in p])
    g = gcd_poly(p, deriv(p))
    sf, _ = divmod_poly(p, g)
    seq = [sf, deriv(sf)]
    while len(seq[-1]) > 1 or seq[-1][0] != 0:
        _, r = divmod_poly(seq[-2], seq[-1])
        if not any(r):
            break
        seq.append([-x for x in r])
    def variations(signs):
        s = [x for x in signs if x != 0]
        return sum(1 for u, v in zip(s, s[1:]) if u * v < 0)
    at_inf = [1 if q[0] > 0 else -1 for q in seq]
    at_minf = [(1 if q[0] > 0 else -1) * (-1) ** (len(q) - 1) for q in seq]
    at_zero = [q[-1] for q in seq]
    positive = variations(at_zero) - variations(at_inf)
    return variations(at_minf) - variations(at_inf), positive, len(sf) - 1


# ---------------------------------------------------------------- DPLL with model counting
class DPLL:
    def __init__(self, nvars, clauses):
        self.n = nvars
        self.clauses = [list(c) for c in clauses]
        self.occ = {}
        for i, c in enumerate(self.clauses):
            for l in c:
                self.occ.setdefault(l, []).append(i)
        self.val = [0] * (nvars + 1)
        self.unassigned = [len(c) for c in self.clauses]
        self.satisfied = [0] * len(self.clauses)
        self.trail = []
        self.nodes = 0
        sys.setrecursionlimit(max(10000, 4 * nvars + 100))

    def assign(self, lit):
        """Set lit true and propagate units; returns False on conflict (assignments stay on the trail)."""
        queue = [lit]
        while queue:
            l = queue.pop()
            v = abs(l)
            if self.val[v] != 0:
                if self.val[v] != (1 if l > 0 else -1):
                    return False
                continue
            self.val[v] = 1 if l > 0 else -1
            self.trail.append(l)
            for i in self.occ.get(l, ()):
                self.satisfied[i] += 1
            conflict = False
            for i in self.occ.get(-l, ()):
                self.unassigned[i] -= 1
                if self.satisfied[i] == 0:
                    if self.unassigned[i] == 0:
                        conflict = True
                    elif self.unassigned[i] == 1:
                        for x in self.clauses[i]:
                            if self.val[abs(x)] == 0:
                                queue.append(x)
                                break
            if conflict:
                return False
        return True

    def undo(self, mark):
        while len(self.trail) > mark:
            l = self.trail.pop()
            self.val[abs(l)] = 0
            for i in self.occ.get(l, ()):
                self.satisfied[i] -= 1
            for i in self.occ.get(-l, ()):
                self.unassigned[i] += 1

    def start(self):
        for c in self.clauses:
            if len(c) == 1 and not self.assign(c[0]):
                return False
        return not any(self.unassigned[i] == 0 and self.satisfied[i] == 0 for i in range(len(self.clauses)))

    def search(self, count_all, order):
        self.nodes += 1
        v = next((x for x in order if self.val[x] == 0), None)
        if v is None:
            return 1
        total = 0
        for lit in (v, -v):
            mark = len(self.trail)
            if self.assign(lit):
                r = self.search(count_all, order)
                total += r
                if r and not count_all:
                    self.undo(mark)
                    return total
            self.undo(mark)
        return total


def colouring_cnf(n, pairs, k):
    var = lambda v, c: v * k + c + 1
    cl = [[var(v, c) for c in range(k)] for v in range(n)]
    cl += [[-var(v, a), -var(v, b)] for v in range(n) for a in range(k) for b in range(a + 1, k)]
    cl += [[-var(int(a), c), -var(int(b), c)] for a, b in pairs for c in range(k)]
    return n * k, cl


# ---------------------------------------------------------------- busy beavers (tree normal form)
def busy_beavers(states, cap):
    best_steps, best_ones, halting, capped = 0, 0, 0, 0
    sys.setrecursionlimit(100000)

    def run(table, tape, head, state, steps, used):
        nonlocal best_steps, best_ones, halting, capped
        while True:
            if steps >= cap:
                capped += 1
                return
            sym = tape.get(head, 0)
            key = (state, sym)
            if key not in table:
                for nxt in range(min(used + 1, states)):
                    for w in (0, 1):
                        for mv in (-1, 1):
                            if steps == 0 and mv == -1:
                                continue                     # mirror images: first move to the right
                            t2 = dict(table); t2[key] = (w, mv, nxt)
                            tp = dict(tape); tp[head] = w
                            run(t2, tp, head + mv, nxt, steps + 1, max(used, nxt + 1))
                tp = dict(tape); tp[head] = 1                # the halting transition writes 1
                ones = sum(tp.values())
                halting += 1
                best_steps, best_ones = max(best_steps, steps + 1), max(best_ones, ones)
                return
            w, mv, nxt = table[key]
            tape[head] = w
            head, state, steps = head + mv, nxt, steps + 1
    run({}, {}, 0, 0, 0, 1)
    return best_steps, best_ones, halting, capped


# ---------------------------------------------------------------- Ehrenfeucht-Fraisse on linear orders
def duplicator_wins(m, n, k):
    @lru_cache(maxsize=None)
    def win(r, pairs):
        if r == 0:
            return True
        for side in (0, 1):
            for x in range(m if side == 0 else n):
                ok = False
                for y in range(n if side == 0 else m):
                    a, b = (x, y) if side == 0 else (y, x)
                    if all((a < p) == (b < q) and (a == p) == (b == q) for p, q in pairs):
                        if win(r - 1, tuple(sorted(set(pairs + ((a, b),))))):
                            ok = True
                            break
                if not ok:
                    return False
        return True
    return win(k, ())


# ---------------------------------------------------------------- random 3-SAT and the extension axiom
def random_3sat(n, m, rng):
    cl = []
    for _ in range(m):
        vs = rng.choice(n, size=3, replace=False) + 1
        signs = rng.integers(0, 2, size=3) * 2 - 1
        cl.append([int(v * s) for v, s in zip(vs, signs)])
    return cl


def fails_extension_axiom(A):
    C = A @ (1 - A).T - A          # w joined to u and not to v, minus w = v
    np.fill_diagonal(C, 1)
    return bool((C == 0).any())
