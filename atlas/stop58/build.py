"""Stop 58 build: general algebraic systems. Writes data/algebras/."""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from atlas.algebras import (chain_order, count_semigroups, coxeter_relators, free_distributive, lengths_from_table, poincare, reduced_latin,
                            steiner_quasigroups, todd_coxeter)

OUT = Path("data/algebras")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)
    exp = json.load(open("data/expected/stop-58.json"))
    groups = {r["group"]: r for r in pq.read_table("data/coxeter/groups.parquet").to_pylist() if r["kind"] == "finite" and 2 <= r["rank"] <= 6}

    # ---- 1 and 5. Todd-Coxeter
    crow = []
    for g in exp["G1"]["chain_orders_stop1"]:
        M = json.loads(groups[g]["matrix"]) if isinstance(groups[g]["matrix"], str) else groups[g]["matrix"]
        t1 = time.time()
        order, steps = chain_order(M)
        row = {"group": g, "rank": len(M), "chain_order": order, "chain_indices": json.dumps(steps), "trivial_order": None, "cosets_defined": None,
               "lengths": None, "poincare_from_degrees": None, "stop1_order": groups[g]["order"], "seconds": None}
        if g in exp["G1"]["trivial_orders_stop1"]:
            idx, table, defined = todd_coxeter(len(M), coxeter_relators(M), [])
            row.update({"trivial_order": idx, "cosets_defined": defined, "lengths": json.dumps(lengths_from_table(table)),
                        "poincare_from_degrees": json.dumps(poincare(groups[g]["degrees"]))})
        row["seconds"] = time.time() - t1
        crow.append(row)
        print(f"    {g}: chain {order} {steps}, trivial {row['trivial_order']} (defined {row['cosets_defined']}) [{time.time() - t0:.0f}s]", flush=True)
    write(crow, OUT / "todd_coxeter.parquet")

    # ---- 2. Latin squares
    lrow = []
    for n in range(1, 7):
        r = reduced_latin(n)
        lrow.append({"n": n, "reduced": r, "all": math.factorial(n) * math.factorial(n - 1) * r})
    write(lrow, OUT / "latin_squares.parquet")
    print(f"  Latin {[(r['n'], r['reduced']) for r in lrow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. semigroups
    srow = []
    for n in range(1, 5):
        t1 = time.time()
        srow.append({"n": n, "labelled_semigroups": count_semigroups(n), "seconds": time.time() - t1})
        print(f"    semigroups {n}: {srow[-1]['labelled_semigroups']} [{time.time() - t0:.0f}s]", flush=True)
    write(srow, OUT / "semigroups.parquet")

    # ---- 4. free distributive lattices
    frow = []
    for n in range(1, 6):
        t1 = time.time()
        frow.append({"n": n, "elements": free_distributive(n), "seconds": time.time() - t1})
        print(f"    free distributive {n}: {frow[-1]['elements']} [{time.time() - t0:.0f}s]", flush=True)
    write(frow, OUT / "free_distributive.parquet")

    # ---- 6. Steiner quasigroups
    qrow = []
    for v in (7, 9):
        c, ok = steiner_quasigroups(v)
        qrow.append({"points": v, "steiner_quasigroups": c, "all_latin": ok})
    write(qrow, OUT / "steiner_quasigroups.parquet")
    print(f"  Steiner {qrow} [{time.time() - t0:.0f}s]", flush=True)

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
