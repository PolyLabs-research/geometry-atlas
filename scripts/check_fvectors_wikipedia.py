"""Compare the face counts of every shape in data/coxeter/shapes.parquet (dimension 4 to 8) with the
tables in the local Wikipedia's "Uniform n-polytope" pages.

  uv run python scripts/check_fvectors_wikipedia.py

A table row counts if it ends in a run of exactly n whole-number cells (facets first, vertices last).
Rows that break Euler's relation are set aside as misprints. Writes data/sources/fvector_check.json.
"""
import json, re, sys
from collections import Counter
import pyarrow.parquet as pq
from libzim.reader import Archive
sys.path.insert(0, "scripts")
from zim import ZIM, find, text_of

a = Archive(ZIM)
shapes = pq.read_table("data/coxeter/shapes.parquet").to_pylist()
geom = {k["shape"] for k in pq.read_table("data/coxeter/geomcheck.parquet").to_pylist()}
out = {}
for n in (4, 5, 6, 7, 8):
    title, lines = text_of(a, find(a, f"Uniform {n}-polytope"))
    rows = []
    for ln in lines:
        cells = [c.strip().replace(",", "") for c in ln.split("|")]
        while cells and cells[-1] == "":
            cells.pop()
        run = []
        for c in reversed(cells):
            if re.fullmatch(r"\d+", c):
                run.append(int(c))
            else:
                break
        if len(run) == n:                       # run is vertices..facets after reversing
            rows.append(tuple(run))             # so this is f_0 .. f_(n-1)
    euler = lambda f: sum((-1) ** k * x for k, x in enumerate(f)) == 1 - (-1) ** n
    good = [r for r in rows if euler(r)]
    bad = [r for r in rows if not euler(r)]
    W = set(good)
    mine = {s["shape"]: tuple(s["f_vector"]) for s in shapes if s["dim"] == n}
    M = set(mine.values())
    matched = [sid for sid, f in mine.items() if f in W]
    unmatched = [sid for sid, f in mine.items() if f not in W]
    not_geom = [sid for sid in mine if sid not in geom]
    out[n] = {"page": title, "rows_with_n_counts": len(rows), "rows_breaking_euler": len(bad), "distinct_wikipedia_vectors": len(W),
              "my_shapes": len(mine), "my_distinct_vectors": len(M), "my_shapes_found": len(matched),
              "my_shapes_not_found": unmatched, "wikipedia_vectors_not_mine": len(W - M),
              "found_among_shapes_never_checked_by_geometry": sum(1 for s in matched if s in set(not_geom)),
              "shapes_never_checked_by_geometry": len(not_geom), "euler_breaking_rows": [list(r) for r in bad[:6]]}
    print(f"{n}D: page rows {len(rows)} ({len(bad)} break Euler), distinct {len(W)} | my shapes {len(mine)} (distinct vectors {len(M)}): "
          f"found {len(matched)}, not found {len(unmatched)} | Wikipedia vectors not mine {len(W - M)} | "
          f"of the {len(not_geom)} never checked by geometry, found {out[n]['found_among_shapes_never_checked_by_geometry']}")
json.dump(out, open("data/sources/fvector_check.json", "w"), indent=1)
