"""Stop 58 judge: every prediction of docs/stop-58-predictions.md against data/algebras/."""
from __future__ import annotations

import json
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/algebras")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-58.json"))

    t = {r["group"]: r for r in load("todd_coxeter")}
    e = exp["G1"]
    ok = len(t) == len(e["chain_orders_stop1"]) and all(t[g]["chain_order"] == o == t[g]["stop1_order"] for g, o in e["chain_orders_stop1"].items()) \
        and all(t[g]["trivial_order"] == o for g, o in e["trivial_orders_stop1"].items())
    judge("G1", ok, f"{len(t)} chain orders = stop 1's (largest E6 {t['E6']['chain_order']}, indices {t['E6']['chain_indices']}); {len(e['trivial_orders_stop1'])} trivial-subgroup enumerations agree", len(t))

    l = {str(r["n"]): r for r in load("latin_squares")}
    ok = all(l[n]["reduced"] == v for n, v in exp["G2"]["reduced"].items()) and all(l[n]["all"] == v for n, v in exp["G2"]["latin"].items())
    judge("G2", ok, f"reduced {[l[n]['reduced'] for n in sorted(l)]}, all {[l[n]['all'] for n in sorted(l)]}", len(l))

    s = {str(r["n"]): r for r in load("semigroups")}
    ok = all(s[n]["labelled_semigroups"] == v for n, v in exp["G3"]["labelled_semigroups_recalled"].items())
    judge("G3", ok, f"labelled semigroups {[s[n]['labelled_semigroups'] for n in sorted(s)]}", len(s))

    f = {str(r["n"]): r for r in load("free_distributive")}
    ok = all(f[n]["elements"] == v for n, v in exp["G4"]["free_distributive_from_stop50"].items())
    judge("G4", ok, f"free distributive lattices {[f[n]['elements'] for n in sorted(f)]} (n = 5 not predicted: {f['5']['elements']} = 7581 - 2)", len(exp["G4"]["free_distributive_from_stop50"]))

    rows = [t[g] for g in e["trivial_orders_stop1"]]
    ok = all(json.loads(r["lengths"]) == json.loads(r["poincare_from_degrees"]) for r in rows)
    judge("G5", ok, f"{len(rows)} length counts = prod (1 + ... + q^(d-1)) over stop 1's degrees (e.g. D5 {json.loads(t['D5']['lengths'])[:6]}...)", len(rows))

    q = {str(r["points"]): r for r in load("steiner_quasigroups")}
    ok = all(q[v]["steiner_quasigroups"] == n and q[v]["all_latin"] for v, n in exp["G6"]["stop5_labelled_sts"].items())
    judge("G6", ok, f"Steiner quasigroups {[(v, q[v]['steiner_quasigroups']) for v in ('7', '9')]} = stop 5's; all Latin", len(q))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
