"""The mirrors of a finite reflection group as an arrangement of hyperplanes: all the subspaces they
cut out (flats), the Moebius numbers, the characteristic polynomial, and the number of bases.

A flat is held as the set of mirrors that contain it (a bit mask) together with an orthonormal basis
of the span of their normals. Floating point with wide margins: a mirror is in a flat when its normal
lies in that span to within 1e-6.
"""
from __future__ import annotations

import itertools

import numpy as np

from atlas.coxeter import orbit, ring_of, to_float


def mirror_normals(M):
    """One unit normal per mirror, (N, n)."""
    M = np.asarray(M)
    n = len(M)
    if ring_of(M) is None:
        p = int(M[0, 1])
        ang = np.arange(p) * np.pi / p
        return np.stack([np.cos(ang), np.sin(ang)], axis=1)
    rows = {}
    for k in range(n):
        y = np.zeros((n, 2), dtype=np.int64)
        for j in range(n):
            if j == k:
                y[j, 0] = 2
            elif M[k, j] == 3:
                y[j, 0] = -1
            elif M[k, j] > 3:
                y[j, 1] = -1
        for row in orbit(M, y):
            rows[row.tobytes()] = row
    X = to_float(M, np.array(list(rows.values())))
    X = X / np.linalg.norm(X, axis=1, keepdims=True)
    keep = {}
    for v in X:
        lead = next(c for c in v if abs(c) > 1e-9)
        w = v if lead > 0 else -v
        keep[tuple(np.round(w, 7))] = w
    return np.array(list(keep.values()))


def flats(normals, cap=30_000):
    """All flats by rank. Returns (masks, ranks, lower_covers) with ids in order of discovery, or None past the cap."""
    N, n = normals.shape
    masks, ranks, lower, index = [0], [0], [set()], {0: 0}
    level = [(0, np.zeros((0, n)))]
    rank = 0
    while level:
        rank += 1
        nxt = {}
        for mask, Q in level:
            done, src = mask, index[mask]
            for h in range(N):
                if done >> h & 1:
                    continue
                v = normals[h] - Q.T @ (Q @ normals[h])
                Q2 = np.vstack([Q, v / np.linalg.norm(v)])
                R = normals - (normals @ Q2.T) @ Q2
                m2 = 0
                for i in np.where((R * R).sum(axis=1) < 1e-12)[0]:
                    m2 |= 1 << int(i)
                done |= m2
                if m2 not in index:
                    index[m2] = len(masks)
                    masks.append(m2)
                    ranks.append(rank)
                    lower.append(set())
                    nxt[m2] = Q2
                    if len(masks) > cap:
                        return None
                lower[index[m2]].add(src)
        level = list(nxt.items())
    return masks, ranks, lower


def moebius(ranks, lower):
    """Moebius numbers mu(bottom, X) for every flat, from the cover relations."""
    F = len(ranks)
    mu = np.zeros(F, dtype=np.int64)
    mu[0] = 1
    nbytes = (F + 7) // 8
    down = {0: 1}                                    # flat id -> bit set of all flats below or equal
    by_rank = {}
    for i, r in enumerate(ranks):
        by_rank.setdefault(r, []).append(i)
    for r in sorted(by_rank):
        if r == 0:
            continue
        new_down = {}
        for x in by_rank[r]:
            u = 0
            for y in lower[x]:
                u |= down[y]
            bits = np.unpackbits(np.frombuffer(u.to_bytes(nbytes, "little"), dtype=np.uint8), bitorder="little")[:F]
            mu[x] = -int(mu[bits.astype(bool)].sum())
            new_down[x] = u | (1 << x)
        down = new_down
    return mu


def count_bases(normals, cap=3_000_000):
    """Number of sets of n mirrors with independent normals, or None if there are too many subsets to test."""
    N, n = normals.shape
    total = 1
    for i in range(n):
        total = total * (N - i) // (i + 1)
    if total > cap:
        return None
    count = 0
    it = itertools.combinations(range(N), n)
    while True:
        block = list(itertools.islice(it, 200_000))
        if not block:
            break
        d = np.linalg.det(normals[np.array(block)])
        count += int((np.abs(d) > 1e-9).sum())
    return count
