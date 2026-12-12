"""Stop 42 build: game theory, economics, finance. Writes data/games/."""
from __future__ import annotations

import json
import math
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from atlas.control import adjacency_lists
from atlas.games import binomial_tree, column_value, condorcet_cycle_probability, game_value, shapley_shubik, support_equilibria

OUT = Path("data/games")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def coordinates(shape, dim):
    vt = pq.read_table("data/coxeter/vertices.parquet", filters=[("shape", "=", shape)]).to_pylist()
    return np.array([[v[f"x{i}"] for i in range(1, dim + 1)] for v in sorted(vt, key=lambda v: v["i"])], dtype=float)


def main():
    t0 = time.time()
    log = {}
    load = lambda p: pq.read_table(p).to_pylist()
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(42)
    exp = json.load(open("data/expected/stop-42.json"))

    # ---- 1. zero-sum games
    hrow = []
    for g in load("data/globalanalysis/graph_spectra.parquet"):
        adj = adjacency_lists(coordinates(g["shape"], g["dim"]))
        n = len(adj)
        A = np.eye(n)
        for i, nb in enumerate(adj):
            A[i, nb] = 1.0                                              # seeker's payoff: row = seeker's corner, column = hider's
        v, x = game_value(A)
        w, y = column_value(A)
        hrow.append({"graph": g["name"], "corners": n, "value": v, "value_from_the_hider": w, "expected": float(Fraction(exp["G1"]["hide_and_seek_value"][g["name"]])),
                     "largest_departure_of_the_seekers_mix_from_uniform": float(np.abs(x - 1 / n).max())})
    write(hrow, OUT / "hide_and_seek.parquet")
    strategies = [(1, 1), (1, 2), (2, 1), (2, 2)]
    M = np.zeros((4, 4))
    for i, (s1, g1) in enumerate(strategies):
        for j, (s2, g2) in enumerate(strategies):
            r_ok, c_ok = g1 == s2, g2 == s1
            M[i, j] = (s1 + s2) if (r_ok and not c_ok) else (-(s1 + s2) if (c_ok and not r_ok) else 0)
    v, _ = game_value(M)
    mrow = []
    for x in np.linspace(0, 1, 841):                                     # 1/840 steps hit 4/7 and 3/5 exactly
        mix = np.array([0, x, 1 - x, 0])
        mrow.append({"x": float(x), "worst_reply_payoff": float((mix @ M).min())})
    write(mrow, OUT / "morra.parquet")
    good = [r["x"] for r in mrow if r["worst_reply_payoff"] >= -1e-12]
    log["morra"] = {"value": v, "optimal_x_from": min(good), "optimal_x_to": max(good), "matrix": M.tolist()}
    print(f"  hide and seek {[(r['graph'], round(r['value'], 9)) for r in hrow[:6]]}; Morra {log['morra']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 2. equilibria
    named = {"battle of the sexes": (np.array([[2, 0], [0, 1.0]]), np.array([[1, 0], [0, 2.0]])),
             "prisoners dilemma": (np.array([[3, 0], [5, 1.0]]), np.array([[3, 5], [0, 1.0]])),
             "matching pennies": (np.array([[1, -1], [-1, 1.0]]), np.array([[-1, 1], [1, -1.0]])),
             "Shapley's game": (np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0.0]]), np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0.0]]))}
    erow = []
    for name, (A, B) in named.items():
        eq = support_equilibria(A, B)
        erow.append({"game": name, "equilibria": len(eq), "strategies": json.dumps([[np.round(x, 9).tolist(), np.round(y, 9).tolist()] for x, y in eq])})
    write(erow, OUT / "named_games.parquet")
    crow = []
    for size in (3, 4):
        counts = {}
        for _ in range(1000):
            A, B = rng.normal(size=(size, size)), rng.normal(size=(size, size))
            c = len(support_equilibria(A, B))
            counts[c] = counts.get(c, 0) + 1
        for c, k in sorted(counts.items()):
            crow.append({"size": size, "equilibria": c, "games": k})
    write(crow, OUT / "equilibrium_counts.parquet")
    print(f"  named {[(r['game'], r['equilibria'], r['strategies']) for r in erow]}; counts {[(r['size'], r['equilibria'], r['games']) for r in crow]} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 3. Condorcet
    vrow = []
    for n in range(3, 52, 2):
        p = condorcet_cycle_probability(n)
        vrow.append({"voters": n, "probability_of_no_winner": float(p), "as_fraction": f"{p.numerator}/{p.denominator}" if n <= 9 else None})
    N, n = 1_000_000, 1001
    counts = rng.multinomial(n, [1 / 6] * 6, size=N)
    import itertools
    orders = list(itertools.permutations(range(3)))
    def beats(a, b):
        mask = np.array([o.index(a) < o.index(b) for o in orders])
        return counts[:, mask].sum(axis=1) * 2 > n
    winner = np.zeros(N, bool)
    for a in range(3):
        winner |= np.all([beats(a, b) for b in range(3) if b != a], axis=0)
    p_mc = float((~winner).mean())
    vrow.append({"voters": n, "probability_of_no_winner": p_mc, "as_fraction": None})
    write(vrow, OUT / "condorcet.parquet")
    tet = coordinates(next(r["shape"] for r in load("data/globalanalysis/graph_spectra.parquet") if r["name"] == "tetrahedron"), 3)
    c = tet.mean(axis=0)
    n1 = np.cross(tet[1] - tet[0], tet[2] - tet[0]); n2 = np.cross(tet[1] - tet[0], tet[3] - tet[0])
    if n1 @ (tet[0] - c) < 0: n1 = -n1
    if n2 @ (tet[0] - c) < 0: n2 = -n2
    dihedral = 180 - math.degrees(math.acos(float(n1 @ n2 / np.linalg.norm(n1) / np.linalg.norm(n2))))
    log["condorcet"] = {"monte_carlo_standard_error": math.sqrt(p_mc * (1 - p_mc) / N), "tetrahedron_dihedral_from_stop1": dihedral,
                        "kelvin_from_stop37": exp["G3"]["kelvin_degrees_stop37"], "arcsin_one_third": math.degrees(math.asin(1 / 3))}
    print(f"  Condorcet {[(r['voters'], round(r['probability_of_no_winner'], 6), r['as_fraction']) for r in vrow[:5]]} ... {vrow[-2]['probability_of_no_winner']:.6f} at 51, {p_mc:.6f} at 1001; {log['condorcet']} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 4. power in the Security Council
    idx = shapley_shubik([7] * 5 + [1] * 10, 39)
    write([{"member": ("permanent " if i < 5 else "elected ") + str(i), "weight": 7 if i < 5 else 1, "index": f"{v.numerator}/{v.denominator}", "as_decimal": float(v)}
           for i, v in enumerate(idx)], OUT / "security_council.parquet")
    log["council_sum"] = str(sum(idx))

    # ---- 5. options
    S, K, r, sig, T = 100.0, 100.0, 0.05, 0.2, 1.0
    orow = []
    for N_ in (100, 1000):
        c_eu, p_eu = binomial_tree(S, K, r, sig, T, N_, "call"), binomial_tree(S, K, r, sig, T, N_, "put")
        c_am, p_am = binomial_tree(S, K, r, sig, T, N_, "call", True), binomial_tree(S, K, r, sig, T, N_, "put", True)
        orow.append({"steps": N_, "european_call": c_eu, "european_put": p_eu, "american_call": c_am, "american_put": p_am,
                     "call_less_black_scholes": c_eu - exp["G5"]["call"], "put_less_black_scholes": p_eu - exp["G5"]["put"],
                     "parity_error": c_eu - p_eu - (S - K * math.exp(-r * T))})
    write(orow, OUT / "options.parquet")
    print(f"  council {idx[0]}, {idx[5]}, sum {log['council_sum']}; options {orow} [{time.time() - t0:.0f}s]", flush=True)

    # ---- 6. Kelly
    krow = []
    wins = rng.random((10_000, 1000)) < 0.6
    for f in (0.1, 0.2, 0.3, 0.4):
        logw = np.where(wins, math.log(1 + f), math.log(1 - f)).sum(axis=1) / 1000
        krow.append({"fraction": f, "mean_log_growth_per_bet": float(logw.mean()), "standard_error": float(logw.std() / math.sqrt(len(logw))),
                     "formula": 0.6 * math.log(1 + f) + 0.4 * math.log(1 - f), "share_of_gamblers_poorer_after_1000_bets": float((logw < 0).mean())})
    write(krow, OUT / "kelly.parquet")
    print(f"  Kelly {[(r['fraction'], round(r['mean_log_growth_per_bet'], 6), round(r['formula'], 6), r['share_of_gamblers_poorer_after_1000_bets']) for r in krow]}", flush=True)

    log["seconds"] = round(time.time() - t0, 1)
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)
    print(f"done in {log['seconds']} s")


if __name__ == "__main__":
    main()
