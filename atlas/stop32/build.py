"""Stop 32 build: general topology. Writes data/gentopology/."""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.optimize import minimize_scalar

from atlas.functional import facets_of
from atlas.gentopology import (beat_points, bits, canonical_codes, cantor_numerators, chain_betti, closure_chain, consequences, core,
                               count_up_sets, extension_chunks, glue, hilbert_cells, hilbert_point, in_order, kuratowski_numbers,
                               matchings, open_sets_of, point_to_polygon, poset_of_faces, properties, relation, surface_kind,
                               topologies_as_families)
from atlas.realfun import staircase_exact
from atlas.topology import faces_by_dimension, smith_invariants

OUT = Path("data/gentopology")
PIBASE = Path("data/sources/pibase/extract.json")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


# the classical subset of the line, on 14 pieces of the line
ATOMS = ["(-inf,0)", "{0}", "(0,1)", "{1}", "(1,2)", "{2}", "(2,3)", "{3}", "(3,4)", "{4}", "Q(4,5)", "I(4,5)", "{5}", "(5,inf)"]
CLOSURE = {0: [0, 1], 2: [1, 2, 3], 4: [3, 4, 5], 6: [5, 6, 7], 8: [7, 8, 9], 10: [9, 10, 11, 12], 11: [9, 10, 11, 12], 13: [12, 13]}


def line_closure(S):
    out = 0
    for x in bits(S):
        for y in CLOSURE.get(x, [x]):
            out |= 1 << y
    return out


def line_text(S):
    """The set as a union of intervals; the rationals or irrationals of (4,5) alone are named."""
    ends = {0: ("-inf", "0"), 2: ("0", "1"), 4: ("1", "2"), 6: ("2", "3"), 8: ("3", "4"), 13: ("5", "inf")}
    has = lambda i: bool(S >> i & 1)
    pieces = []            # (kind, left, right, left_closed, right_closed) in order
    for i in range(14):
        if i in (10, 11):
            if i == 10 and has(10) and has(11):
                pieces.append(["open", "4", "5"])
            elif i == 10 and has(10):
                pieces.append(["text", "rationals of (4,5)"])
            elif i == 11 and has(11) and not has(10):
                pieces.append(["text", "irrationals of (4,5)"])
            elif i == 10:
                pieces.append(None)
        elif has(i):
            pieces.append(["point", ATOMS[i][1:-1]] if i in (1, 3, 5, 7, 9, 12) else ["open", *ends[i]])
        else:
            pieces.append(None)
    runs, cur = [], []
    for p in pieces + [None]:
        if p is None or p[0] == "text":
            if cur:
                runs.append(cur)
                cur = []
            if p is not None:
                runs.append([p])
        else:
            cur.append(p)
    out = []
    for run in runs:
        if run[0][0] == "text":
            out.append(run[0][1])
        elif len(run) == 1 and run[0][0] == "point":
            out.append("{" + run[0][1] + "}")
        else:
            left = "[" + run[0][1] if run[0][0] == "point" else "(" + run[0][1]
            right = run[-1][1] + "]" if run[-1][0] == "point" else run[-1][2] + ")"
            out.append(left + "," + right)
    return " + ".join(out) if out else "empty"


def main():
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(32)
    shapes = {s["shape"]: s for s in load("data/coxeter/shapes.parquet")}
    stop10 = {r["shape"]: r for r in load("data/topology/polytope_surfaces.parquet")}
    stop12_kinds = {r["kind"] for r in load("data/manifolds/surfaces.parquet")}

    # ---- 1. every topology on 1 to 6 points
    UPS = {1: np.array([[1]], dtype=np.uint8)}
    for n in range(2, 7):
        UPS[n] = np.concatenate(list(extension_chunks(UPS[n - 1])))
    crow, orow, census, kmax_of = [], [], [], {}
    PROPS = {}
    for n in range(1, 7):
        UP = UPS[n]
        t0_, conn, sym, t1, nopen = properties(UP)
        PROPS[n] = (t0_, conn, sym, t1, nopen)
        row = {"n": n, "topologies": len(UP), "T0": int(t0_.sum()), "connected": int(conn.sum()), "every_open_set_closed": int(sym.sum()),
               "points_closed": int(t1.sum()), "up_to_relabelling": None, "T0_up_to_relabelling": None, "as_families_of_subsets": None,
               "families_are_the_up_sets": None}
        if n <= 5:
            codes = canonical_codes(UP)
            row["up_to_relabelling"] = int(len(np.unique(codes)))
            row["T0_up_to_relabelling"] = int(len(np.unique(codes[t0_])))
        if n <= 4:
            fams = set(topologies_as_families(n))
            ups = {open_sets_of(r) for r in UP}
            row["as_families_of_subsets"] = len(fams)
            row["families_are_the_up_sets"] = fams == ups and len(ups) == len(UP)
        crow.append(row)
        for k, v in sorted(Counter(nopen.tolist()).items()):
            orow.append({"n": n, "open_sets": int(k), "topologies": int(v)})
        print(f"  n = {n}: {row} [{time.time() - t0:.0f}s]", flush=True)
    write(crow, OUT / "topology_counts.parquet")
    write(orow, OUT / "open_set_counts.parquet")

    # ---- 2. Kuratowski
    krow, witness, spaces_14 = [], None, []
    for n in range(1, 8):
        dist, ident, n_top, with_14 = Counter(), True, 0, 0
        chunks = [UPS[n]] if n <= 6 else extension_chunks(UPS[6], chunk=1000)
        per_topology = []
        for UP in chunks:
            for a in range(0, len(UP), 60000):
                nums, idn = kuratowski_numbers(UP[a:a + 60000])
                ident &= bool(idn.all())
                for k, v in zip(*np.unique(nums, return_counts=True)):
                    dist[int(k)] += 2 * int(v)                       # A and its complement
                if n <= 6:
                    per_topology.append(nums.max(axis=1))
                hit = np.argwhere(nums == 14)
                with_14 += int((nums == 14).any(axis=1).sum())
                if len(hit):
                    spaces_14.append(UP[a:a + 60000][(nums == 14).any(axis=1)])
                if len(hit) and witness is None:
                    t, A = hit[0]
                    witness = {"points": n, "up_sets_of_the_points": [int(x) for x in UP[a + t]], "subset": int(A)}
            n_top += len(UP)
        if n <= 6:
            kmax_of[n] = np.concatenate(per_topology)
        top = max(dist)
        krow.append({"n": n, "topologies": n_top, "subsets_checked": n_top * 2 ** n, "largest_number_of_sets": top,
                     "pairs_reaching_it": dist[top], "topologies_with_a_14_set": with_14, "never_above_14": top <= 14,
                     "closing_a_seventh_time_gives_the_third_set": ident, "distribution": json.dumps(dict(sorted(dist.items())))})
        print(f"  Kuratowski n = {n}: {n_top} topologies, largest {top} ({dist[top]} pairs), with a 14-set {with_14} [{time.time() - t0:.0f}s]", flush=True)
    write(krow, OUT / "kuratowski.parquet")
    S14 = np.concatenate(spaces_14)
    codes14 = canonical_codes(S14)
    wrow = []
    for c in sorted(set(codes14.tolist())):
        members = np.where(codes14 == c)[0]
        up = [int(v) for v in S14[members[0]]]
        nums, _ = kuratowski_numbers(S14[members[:1]])
        sets14 = [int(A_) for A_ in np.where(nums[0] == 14)[0]]
        wrow.append({"points": 7, "labelled_topologies": len(members), "T0": bool(properties(S14[members[:1]])[0][0]),
                     "connected": bool(properties(S14[members[:1]])[1][0]), "open_sets": int(properties(S14[members[:1]])[4][0]),
                     "relations_i_below_j": json.dumps([[i, j] for i in range(7) for j in range(7) if i != j and up[i] >> j & 1]),
                     "subsets_giving_14_sets": 2 * len(sets14), "one_such_subset": json.dumps([i for i in range(7) if sets14[0] >> i & 1])})
    write(wrow, OUT / "kuratowski_seven_points.parquet")
    print(f"  spaces on 7 points with a 14-set: {len(S14)} labelled, {len(wrow)} shapes: {[(r['labelled_topologies'], r['T0'], r['connected'], r['open_sets'], r['relations_i_below_j']) for r in wrow]}", flush=True)
    log["kuratowski_witness"] = witness
    if witness:
        up = witness["up_sets_of_the_points"]
        log["kuratowski_witness"]["relations_i_below_j"] = [[i, j] for i in range(7) for j in range(7) if i != j and up[i] >> j & 1]
    full = (1 << 14) - 1
    A = sum(1 << i for i in (2, 4, 7, 10))
    words = {}
    for name, start in (("A", A), ("cA", full ^ A)):
        cur, word = start, name
        for step in range(7):
            words[word] = cur
            cur = line_closure(cur) if step % 2 == 0 else full ^ cur
            word = ("k" if step % 2 == 0 else "c") + word
    lrow = [{"word": w, "set": line_text(S), "pieces": json.dumps([ATOMS[i] for i in bits(S)])} for w, S in words.items()]
    log["line_example"] = {"different_sets": len(set(words.values())), "chain_from_A": [line_text(S) for S in closure_chain(line_closure, A, full)]}
    write(lrow, OUT / "kuratowski_line.parquet")
    print(f"  line example: {log['line_example']['different_sets']} sets; kA = {line_text(words['kA'])}; iA = {line_text(words['ckcA'])}", flush=True)

    # ---- census of the topologies on up to 5 points, up to relabelling
    for n in range(1, 6):
        UP = UPS[n]
        codes = canonical_codes(UP)
        t0_, conn, sym, t1, nopen = PROPS[n]
        order = sorted(set(codes.tolist()), key=lambda c: (int(nopen[np.argmax(codes == c)]), c))
        for cid, c in enumerate(order, 1):
            members = np.where(codes == c)[0]
            t = int(members[0])
            up = [int(x) for x in UP[t]]
            cls = sorted({frozenset(j for j in range(n) if up[i] >> j & 1 and up[j] >> i & 1) for i in range(n)}, key=min)
            m = len(cls)
            above = [sum(1 << b for b in range(m) if b != a and up[min(cls[a])] >> min(cls[b]) & 1) for a in range(m)]
            below = [sum(1 << b for b in range(m) if above[b] >> a & 1) for a in range(m)]
            betti = chain_betti(above)
            census.append({"n": n, "class": cid, "labelled_topologies": len(members),
                           "relations_i_below_j": json.dumps([[i, j] for i in range(n) for j in range(n) if i != j and up[i] >> j & 1]),
                           "open_sets": int(nopen[t]), "T0": bool(t0_[t]), "connected": bool(conn[t]), "every_open_set_closed": bool(sym[t]),
                           "discrete": bool(t1[t]), "indiscrete": int(nopen[t]) == 2, "largest_kuratowski_number": int(kmax_of[n][t]),
                           "points_after_merging_indistinguishable_points": m, "points_of_the_core": bin(core(below, above)).count("1"),
                           "betti_mod_2_of_the_chains": betti})
    write(census, OUT / "small_topologies.parquet")

    # ---- 3. polytopes as finite spaces
    regular = lambda dim, f: next(s["shape"] for s in shapes.values() if s["dim"] == dim and s["regular"] and list(s["f_vector"]) == f)
    chosen = [regular(2, [n, n]) for n in range(3, 13)] + [regular(3, f) for f in ([4, 6, 4], [8, 12, 6], [6, 12, 8], [20, 30, 12], [12, 30, 20])] + \
             [regular(4, f) for f in ([5, 10, 10, 5], [16, 32, 24, 8], [8, 24, 32, 16], [24, 96, 96, 24])]
    prow = []
    for sid in chosen:
        s = shapes[sid]
        faces = faces_by_dimension(coordinates(sid, s["dim"]))
        dims, below, above = poset_of_faces(faces)
        n = len(dims)
        allm = (1 << n) - 1
        seen, front = 1, 1
        while front:
            nxt = 0
            for x in bits(front):
                nxt |= below[x] | above[x]
            front = nxt & ~seen
            seen |= front
        _, bb, ab = poset_of_faces(faces, with_body=True)
        prow.append({"shape": sid, "name": s["name"], "dim": s["dim"], "points": n, "sum_of_stop10_f_vector": int(sum(stop10[sid]["f_vector"])),
                     "T0": len({above[x] | 1 << x for x in range(n)}) == n, "connected": seen == allm,
                     "points_removable_by_stongs_rule": len(beat_points(below, above, allm)),
                     "points_left_when_the_body_is_added": bin(core(bb, ab)).count("1"),
                     "open_sets": count_up_sets(below, above), "betti_mod_2_of_the_chains": chain_betti(above),
                     "stop10_betti_mod_2": [int(x) for x in stop10[sid]["betti_mod_2"]]})
        print(f"  {s['name']}: {n} points, open sets {prow[-1]['open_sets']}, chains {prow[-1]['betti_mod_2_of_the_chains']} [{time.time() - t0:.0f}s]", flush=True)
    write(prow, OUT / "polytope_spaces.parquet")

    mrow = []
    for n in range(1, 7):
        UP = UPS[n][PROPS[n][0]]
        b1, b2 = np.zeros(len(UP), dtype=bool), np.zeros(len(UP), dtype=bool)
        for t, r in enumerate(UP.tolist()):
            b = chain_betti([r[i] & ~(1 << i) for i in range(n)], top=2)
            b1[t] = len(b) > 1 and b[1] > 0
            b2[t] = len(b) > 2 and b[2] > 0
        shapes1 = len(np.unique(canonical_codes(UP[b1]))) if b1.any() else 0
        shapes2 = len(np.unique(canonical_codes(UP[b2]))) if b2.any() else 0
        layers = None
        if b2.any():
            R = relation(UP[b2])
            deg = (R | R.transpose(0, 2, 1)).sum(axis=2) - 1
            layers = bool((deg == 4).all() and ((R.sum(axis=(1, 2)) - n) == 12).all())
        mrow.append({"n": n, "labelled_T0_topologies": len(UP), "with_first_betti_number_above_0": int(b1.sum()), "shapes_with_first_betti_number_above_0": shapes1,
                     "with_second_betti_number_above_0": int(b2.sum()), "shapes_with_second_betti_number_above_0": shapes2,
                     "all_three_layers_of_two": layers})
        print(f"  small models n = {n}: {mrow[-1]} [{time.time() - t0:.0f}s]", flush=True)
    write(mrow, OUT / "small_models.parquet")

    # ---- 4. Cantor's set and Hilbert's curve
    C = cantor_numerators(10)
    x = np.arange(1024)
    X = x[:, None] ^ x[None, :]
    iu = np.triu_indices(1024, 1)
    low = (X & -X)[iu]
    kk = np.round(np.log2(low)).astype(int)
    diff = np.abs(C[:, None] - C[None, :])[iu]
    arow = []
    for k in range(10):
        d = diff[kk == k]
        arow.append({"k": k, "pairs": int(len(d)), "smallest_distance_times_3_to_the_k": float(d.min() / 3 ** (10 - k)),
                     "largest_distance_times_3_to_the_k": float(d.max() / 3 ** (10 - k)),
                     "all_strictly_between_one_third_and_1": bool((d > 3 ** (9 - k)).all() and (d < 3 ** (10 - k)).all())})
    tri = np.array(list(itertools.combinations(range(64), 3)))
    val = lambda a, b: np.round(np.log2((a ^ b) & -(a ^ b))).astype(int)
    ks = np.sort(np.stack([val(tri[:, 0], tri[:, 1]), val(tri[:, 1], tri[:, 2]), val(tri[:, 0], tri[:, 2])], axis=1), axis=1)
    log["two_adic"] = {"triples": int(len(tri)), "two_largest_distances_equal": bool((ks[:, 0] == ks[:, 1]).all())}
    write(arow, OUT / "cantor_two_adic.parquet")
    U = sum(2 * ((x >> (2 * m)) & 1) * 3 ** (4 - m) for m in range(5))
    V = sum(2 * ((x >> (2 * m + 1)) & 1) * 3 ** (4 - m) for m in range(5))
    D = np.maximum(np.abs(U[:, None] - U[None, :]), np.abs(V[:, None] - V[None, :]))[iu]
    ratio = D.astype(float) ** 2 / diff
    srow = []
    for k in range(1, 6):
        idx = np.arange(4 ** k)
        u = sum(((idx >> (2 * m)) & 1) << m for m in range(k))
        v = sum(((idx >> (2 * m + 1)) & 1) << m for m in range(k))
        srow.append({"k": k, "intervals_of_step_2k": 4 ** k, "different_pairs_of_intervals_of_step_k": int(len(set(zip(u.tolist(), v.tolist())))),
                     "smallest_ratio_of_squared_distance_to_distance": float(ratio.min()) if k == 5 else None,
                     "largest_ratio_of_squared_distance_to_distance": float(ratio.max()) if k == 5 else None})
    log["cantor_square"] = {"pairs": int(len(diff)), "inside_one_ninth_and_9": bool((9 * D ** 2 >= diff).all() and (D ** 2 <= 9 * diff).all())}
    write(srow, OUT / "cantor_square.parquet")
    erow = []
    for n in range(1, 13):
        i = np.arange(2 ** n)
        left = sum(2 * ((i >> (n - 1 - m)) & 1) * 3 ** (n - 1 - m) for m in range(n))
        vals = np.concatenate([staircase_exact(left, n), staircase_exact(left + 1, n)])
        cnt = np.bincount(vals, minlength=2 ** n + 1)
        erow.append({"n": n, "ends": int(len(vals)), "values_hit": int((cnt > 0).sum()), "fractions_k_over_2_to_the_n": 2 ** n + 1,
                     "inner_ones_hit_twice": bool((cnt[1:-1] == 2).all()), "the_two_outer_ones_hit_once": bool(cnt[0] == 1 and cnt[-1] == 1),
                     "left_ends_go_to_their_number": bool((staircase_exact(left, n) == i).all())})
    write(erow, OUT / "staircase_ends.parquet")
    hrow = []
    for k in range(1, 9):
        P = hilbert_cells(k)
        N = len(P)
        steps = np.abs(np.diff(P, axis=0)).sum(axis=1)
        best, pair = None, None
        if k <= 6:
            best = 0.0
            for s in range(1, N):
                d2 = ((P[s:] - P[:-s]) ** 2).sum(axis=1)
                j = int(d2.argmax())
                if d2[j] / s > best:
                    best, pair = float(d2[j] / s), [j, j + s]
        hrow.append({"order": k, "cells": N, "different_cells_visited": int(len(np.unique(P[:, 0] * (1 << k) + P[:, 1]))),
                     "every_step_to_a_cell_sharing_a_side": bool((steps == 1).all()), "starts_at": P[0].tolist(), "ends_at": P[-1].tolist(),
                     "largest_squared_distance_over_steps": best, "reached_between_cells": pair})
    write(hrow, OUT / "hilbert_orders.parquet")
    exp = json.load(open("data/expected/stop-32.json"))["G4"]["hilbert_points"]
    qrow = []
    for t in exp:
        p = hilbert_point(Fraction(t))
        qrow.append({"t": t, "x": str(p[0]), "y": str(p[1])})
    write(qrow, OUT / "hilbert_points.parquet")
    k = 4
    P = hilbert_cells(k)
    inside = True
    for i in range(4 ** k):
        p = hilbert_point(Fraction(2 * i + 1, 2 * 4 ** k))
        inside &= all(Fraction(int(c), 2 ** k) <= q <= Fraction(int(c) + 1, 2 ** k) for c, q in zip(P[i], p))
    log["hilbert"] = {"midpoints_of_order_4_lie_in_their_cells": bool(inside), "ratios": [r["largest_squared_distance_over_steps"] for r in hrow]}
    print(f"  Cantor {log['two_adic']} {log['cantor_square']} ratio {ratio.min():.4f} to {ratio.max():.4f}; Hilbert ratios {log['hilbert']['ratios']}; "
          f"points {[(q['t'], q['x'], q['y']) for q in qrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 5. gluing the edges of a polygon
    grow, wrow, homology_ok, words_checked = [], [], True, 0          # (wrow is reused: the words table)
    for n in range(1, 7):
        genus, kinds = Counter(), Counter()
        for pairs in matchings(list(range(2 * n))):
            for same in (itertools.product([False, True], repeat=n) if n <= 5 else [(False,) * n]):
                cls = glue(2 * n, pairs, same)
                V = len(set(cls))
                euler, orient = V - n + 1, not any(same)
                if orient:
                    genus[(2 - euler) // 2] += 1
                if n <= 5:
                    kinds[surface_kind(euler, orient)] += 1
                    names = {c: i for i, c in enumerate(sorted(set(cls)))}
                    d1 = []
                    for (i, j) in pairs:
                        a, b = names[cls[i]], names[cls[(i + 1) % (2 * n)]]
                        d1.append({} if a == b else {b: 1, a: -1})
                    r1, _ = smith_invariants(d1)
                    r2, tors = smith_invariants([{e: 2 for e, s in enumerate(same) if s}])
                    want = ((2 - euler), []) if orient else (1 - euler, [2])
                    homology_ok &= (n - r1 - r2, tors) == want and r1 == V - 1
                    words_checked += 1
        grow.append({"n": n, "sides": 2 * n, "two_sided_gluings": sum(genus.values()), "by_genus": [genus[g] for g in range(max(genus) + 1)]})
        for kind, c in sorted(kinds.items()):
            wrow.append({"n": n, "sides": 2 * n, "surface": kind, "words": c, "kind_in_stop12": kind in stop12_kinds})
        print(f"  gluings n = {n}: {grow[-1]['by_genus']} {dict(kinds) if n <= 2 else ''} [{time.time() - t0:.0f}s]", flush=True)
    log["gluings"] = {"words_checked": words_checked, "first_homology_as_classified": bool(homology_ok)}
    write(grow, OUT / "gluings_by_genus.parquet")
    write(wrow, OUT / "gluings_all.parquet")
    trow = []
    for n in range(2, 13):
        sid = regular(2, [2 * n, 2 * n])
        P = in_order(coordinates(sid, 2))
        P = P - P.mean(axis=0)
        m = 2 * n
        find = lambda q: int(np.argmin(np.linalg.norm(P - q, axis=1)))
        parent = list(range(m))

        def root(a):
            while parent[a] != a:
                a = parent[a]
            return a

        exact = True
        for i in range(n):
            t = P[(i + n + 1) % m] - P[i]
            for a in (i, i + 1):
                b = find(P[a] + t)
                exact &= bool(np.linalg.norm(P[a] + t - P[b]) < 1e-9)
                parent[root(a)] = root(b)
            exact &= find(P[i] + t) == (i + n + 1) % m and find(P[i + 1] + t) == (i + n) % m
        cls = [root(a) for a in range(m)]
        angle = lambda a: math.acos(float((P[a - 1] - P[a]) @ (P[(a + 1) % m] - P[a])) / float(np.linalg.norm(P[a - 1] - P[a]) * np.linalg.norm(P[(a + 1) % m] - P[a])))
        sums = sorted(round(sum(angle(a) for a in range(m) if cls[a] == c) / math.pi, 9) for c in set(cls))
        euler = len(set(cls)) - n + 1
        half = glue(m, [(i, i + n) for i in range(n)], [True] * n)
        half_exact = all(np.linalg.norm(P[i] + P[(i + n) % m]) < 1e-9 for i in range(m))
        trow.append({"n": n, "sides": m, "stop1_shape": sid, "translations_carry_sides_to_opposite_sides": bool(exact), "corner_classes": len(set(cls)),
                     "angle_sums_over_pi": sums, "euler_characteristic": euler, "surface": surface_kind(euler, True), "genus": (2 - euler) // 2,
                     "half_turn_carries_corners_to_opposite_corners": bool(half_exact), "half_turn_corner_classes": len(set(half)),
                     "half_turn_surface": surface_kind(len(set(half)) - n + 1, False)})
    write(trow, OUT / "polygon_gluings.parquet")
    print(f"  translation gluings: {[(r['n'], r['genus'], r['corner_classes'], r['angle_sums_over_pi']) for r in trow]} half turn {set(r['half_turn_surface'] for r in trow)}", flush=True)

    # ---- 6. Hausdorff's distance
    drow = []
    polys = {}
    for n in range(3, 13):
        sid = regular(2, [n, n])
        P = in_order(coordinates(sid, 2))
        P = (P - P.mean(axis=0))
        P = P / np.linalg.norm(P, axis=1).max()
        polys[n] = P
        h = lambda th: float((P @ np.array([math.cos(th), math.sin(th)])).max())
        grid = np.linspace(0, 2 * math.pi, 720 * n, endpoint=False)
        g = int(np.argmin([h(t) for t in grid]))
        res = minimize_scalar(h, bounds=(grid[g] - grid[1], grid[g] + grid[1]), method="bounded", options={"xatol": 1e-13})
        far = lambda th: -point_to_polygon(np.array([math.cos(th), math.sin(th)]), P)
        g2 = int(np.argmin([far(t) for t in grid]))
        res2 = minimize_scalar(far, bounds=(grid[g2] - grid[1], grid[g2] + grid[1]), method="bounded", options={"xatol": 1e-13})
        drow.append({"shape": shapes[sid]["name"], "stop1_shape": sid, "round_body": "circle", "distance_from_support_functions": 1 - float(res.fun),
                     "distance_from_points": -float(res2.fun)})
    for f in ([4, 6, 4], [8, 12, 6], [6, 12, 8], [20, 30, 12], [12, 30, 20]):
        sid = regular(3, f)
        Xs = coordinates(sid, 3)
        Xs = Xs / np.linalg.norm(Xs, axis=1).max()
        a, b, _ = facets_of(Xs)
        u = rng.normal(size=(20000, 3))
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        sampled = float((1 - (u @ Xs.T).max(axis=1)).max())
        j = int(np.argmin(b))
        top, foot = a[j], b[j] * a[j]                                    # the point of the sphere over a facet, and the point of the plane under it
        in_body = bool((a @ foot <= b + 1e-12).all())                    # then the foot is the nearest point of the solid
        drow.append({"shape": shapes[sid]["name"], "stop1_shape": sid, "round_body": "sphere", "distance_from_support_functions": 1 - float(b.min()),
                     "distance_from_points": float(np.linalg.norm(top - foot)) if in_body else float("nan")})
        log.setdefault("hausdorff_sampled", {})[shapes[sid]["name"]] = sampled
    write(drow, OUT / "hausdorff.parquet")
    hp = []
    for na, nb in ((3, 4), (4, 5), (5, 6)):
        A_, B_ = polys[na], polys[nb]
        f = lambda th: -abs(float((A_ @ np.array([math.cos(th), math.sin(th)])).max()) - float((B_ @ np.array([math.cos(th), math.sin(th)])).max()))
        grid = np.linspace(0, 2 * math.pi, 100000, endpoint=False)
        ua = np.stack([np.cos(grid), np.sin(grid)], axis=1)
        vals = np.abs((ua @ A_.T).max(axis=1) - (ua @ B_.T).max(axis=1))
        best = 0.0
        for g in np.argsort(vals)[-40:]:
            res = minimize_scalar(f, bounds=(grid[g] - grid[1], grid[g] + grid[1]), method="bounded", options={"xatol": 1e-13})
            best = max(best, -float(res.fun))
        corners = max(max(point_to_polygon(p, B_) for p in A_), max(point_to_polygon(p, A_) for p in B_))
        hp.append({"A": f"regular {na}-gon", "B": f"regular {nb}-gon", "distance_from_support_functions": best, "distance_from_corners": corners})
    write(hp, OUT / "hausdorff_pairs.parquet")
    print(f"  Hausdorff: {[(r['shape'], round(r['distance_from_support_functions'], 6), round(r['distance_from_points'], 6)) for r in drow]}; pairs {[(r['A'], r['B'], round(r['distance_from_support_functions'], 7), round(r['distance_from_corners'], 7)) for r in hp]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 7. the table of spaces, against pi-base
    exp7 = json.load(open("data/expected/stop-32.json"))["G7"]
    props, table = exp7["properties"], exp7["table"]
    brow = []
    if PIBASE.exists():
        pb = json.load(open(PIBASE))
        fm = lambda f: ("atom", f[1], f[2]) if f[0] == "atom" else (f[0], [fm(g) for g in f[1]])
        theorems = [(fm(t["if"]), fm(t["then"]), t["uid"]) for t in pb["theorems"]]
        todo = [(name, pb["space_for"].get(name), "by name") for name in table] + \
               [(name, sid, "by definition (amendment 1)") for name, sid in pb.get("space_for_by_definition", {}).items()]
        for name, sid, matching in todo:
            row = table[name]
            known, source = consequences(pb["traits"].get(sid, {}), theorems) if sid else ({}, {})
            for i, p in enumerate(props):
                pid = pb["property_for"].get(p)
                value = known.get(pid) if pid else None
                brow.append({"space": name, "matching": matching, "pibase_space": sid, "pibase_name": pb["space_names"].get(sid) if sid else None, "property": p,
                             "pibase_property": pid, "from_memory": row[i] == "1", "pibase": value, "pibase_source": source.get(pid) if pid else None,
                             "agree": None if value is None else value == (row[i] == "1")})
        log["pibase"] = {"version": pb["version"], "spaces": len(pb["space_names"]), "theorems": len(theorems)}
    else:
        for name, row in table.items():
            for i, p in enumerate(props):
                brow.append({"space": name, "matching": "by name", "pibase_space": None, "pibase_name": None, "property": p, "pibase_property": None,
                             "from_memory": row[i] == "1", "pibase": None, "pibase_source": None, "agree": None})
        log["pibase"] = None
    write(brow, OUT / "spaces_and_properties.parquet")
    for matching in ("by name", "by definition (amendment 1)"):
        decided = [r for r in brow if r["agree"] is not None and r["matching"] == matching]
        print(f"  pi-base, {matching}: {len(decided)} cells decided, {sum(not r['agree'] for r in decided)} disagree: "
              f"{[(r['space'], r['property'], r['pibase_source']) for r in decided if not r['agree']]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")



if __name__ == "__main__":
    main()
