"""Stop 1 check by geometry, independent of the coset rule.

  uv run python -m atlas.stop01.geomcheck

For each construction small enough: build the vertices, then
  - count them;
  - count edges as pairs at the smallest distance (should be 2, same number at every vertex);
  - take the convex hull and count facets and their sizes;
  - on the small ones, list every face as an intersection of facets and count by dimension;
  - record the distances from one vertex to all others as a second fingerprint.
Writes data/coxeter/geomcheck.parquet.
"""
import hashlib
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.spatial import ConvexHull, cKDTree

from atlas.coxeter import coords

OUT = Path("data/coxeter")
LIMIT_V = {1: 10, 2: 100, 3: 10**6, 4: 15_000, 5: 4_000, 6: 2_000, 7: 700, 8: 400}
LATTICE_FACES, LATTICE_WORK, DIST_V = 60_000, 2e7, 3_000


def facets_from_hull(X):
    hull = ConvexHull(X)
    # one representative per distinct plane; the unrounded plane is used for the point test
    _, first = np.unique(np.round(hull.equations, 6), axis=0, return_index=True)
    masks = set()
    for row in hull.equations[first]:
        side = X @ row[:-1] + row[-1]
        if side.max() > 1e-7:
            raise RuntimeError("hull plane is not a supporting plane")
        on = np.where(np.abs(side) < 1e-7)[0]
        if len(on) < X.shape[1]:
            raise RuntimeError("hull plane holds too few points")
        m = 0
        for i in on:
            m |= 1 << int(i)
        masks.add(m)
    return len(hull.vertices), sorted(masks)


def bits(m):
    out, i = [], 0
    while m:
        if m & 1:
            out.append(i)
        m >>= 1
        i += 1
    return out


def face_lattice(X, facet_masks):
    faces, stack = set(facet_masks), list(facet_masks)
    while stack:
        x = stack.pop()
        for h in facet_masks:
            y = x & h
            if y and y not in faces:
                faces.add(y)
                stack.append(y)
    f = Counter()
    for m in faces:
        idx = bits(m)
        d = 0 if len(idx) == 1 else int(np.linalg.matrix_rank(X[idx[1:]] - X[idx[0]], tol=1e-6))
        f[d] += 1
    return [f[k] for k in range(X.shape[1])]


def main():
    cons = pq.read_table(OUT / "constructions.parquet").to_pylist()
    groups = {g["group"]: np.array(json.loads(g["matrix"])) for g in pq.read_table(OUT / "groups.parquet").to_pylist()}
    cons.sort(key=lambda c: (c["dim"], c["vertices"]))
    rows, t0 = [], time.time()
    for c in cons:
        d, V, f = c["dim"], c["vertices"], c["f_vector"]
        if V > LIMIT_V[d]:
            continue
        t = time.time()
        r = {"construction": c["construction"], "shape": c["shape"], "dim": d, "vertices": V, "error": None}
        try:
            X = coords(groups[c["group"]], [i for i, ch in enumerate(c["rings"]) if ch == "1"])
            r["vertices_geom"] = len(X)
            if d >= 2:
                tree = cKDTree(X)
                r["pairs_closer_than_edge"] = len(tree.query_pairs(2 - 1e-6))
                pairs = tree.query_pairs(2 + 1e-6, output_type="ndarray")
                r["edges_geom"] = len(pairs)
                deg = np.bincount(pairs.ravel(), minlength=len(X))
                r["degree_uniform"] = bool(deg.min() == deg.max())
                n_hull, masks = facets_from_hull(X)
                r["all_on_hull"] = n_hull == len(X)
                r["facets_geom"] = len(masks)
                sizes = Counter(bin(m).count("1") for m in masks)
                want = Counter()
                for a in json.loads(c["facet_types"]):
                    want[a["vertices"]] += a["count"]
                r["facet_sizes_ok"] = sizes == want
                if sum(f) <= LATTICE_FACES and sum(f) * f[-1] <= LATTICE_WORK:
                    r["lattice_f"] = face_lattice(X, masks)
            if V <= DIST_V:
                d2 = np.round(((X - X[0]) ** 2).sum(1), 5)
                vals, cnt = np.unique(d2, return_counts=True)
                r["distance_fingerprint"] = hashlib.sha1(repr((d, list(zip(vals.tolist(), cnt.tolist())))).encode()).hexdigest()[:16]
        except Exception as e:  # reported, never hidden
            r["error"] = f"{type(e).__name__}: {str(e)[:200]}"
        r["seconds"] = round(time.time() - t, 2)
        rows.append(r)
        if r["seconds"] > 5 or r["error"]:
            print(f'  {c["construction"]} V={V} {r["seconds"]}s {r["error"] or ""}', flush=True)
    keys = ["construction", "shape", "dim", "vertices", "vertices_geom", "pairs_closer_than_edge", "edges_geom",
            "degree_uniform", "all_on_hull", "facets_geom", "facet_sizes_ok", "lattice_f", "distance_fingerprint",
            "seconds", "error"]
    pq.write_table(pa.Table.from_pylist([{k: r.get(k) for k in keys} for r in rows]), OUT / "geomcheck.parquet", compression="zstd")
    print(f"checked {len(rows)} of {len(cons)} constructions in {time.time() - t0:.0f} s; errors: {sum(1 for r in rows if r['error'])}")
    print("per dim:", dict(sorted(Counter(r["dim"] for r in rows).items())))
    print("with full face count:", sum(1 for r in rows if r.get("lattice_f") is not None))


if __name__ == "__main__":
    main()
