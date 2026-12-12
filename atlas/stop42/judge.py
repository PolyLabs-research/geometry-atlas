"""Stop 42 judge: every prediction of docs/stop-42-predictions.md against data/games/."""
from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import pyarrow.parquet as pq

OUT = Path("data/games")
verdicts = []


def judge(pid, ok, detail, n_rows):
    held = bool(ok) and n_rows > 0
    verdicts.append({"prediction": pid, "held": held, "rows_checked": n_rows, "detail": detail})
    print(f"{pid:3s} {'HELD  ' if held else 'FAILED'} [{n_rows} rows] {detail}")


def main():
    load = lambda name: pq.read_table(OUT / f"{name}.parquet").to_pylist()
    exp = json.load(open("data/expected/stop-42.json"))
    log = json.load(open(OUT / "build_log.json"))

    # G1
    h = load("hide_and_seek")
    a = len(h) == 23 and all(abs(r["value"] - r["expected"]) < 1e-9 and abs(r["value_from_the_hider"] - r["expected"]) < 1e-9 for r in h)
    m = log["morra"]
    b = abs(m["value"]) < 1e-12 and abs(m["optimal_x_from"] - 4 / 7) < 1e-12 and abs(m["optimal_x_to"] - 3 / 5) < 1e-12
    judge("G1", a and b, f"(a) hide and seek: 23 values equal (degree + 1)/corners from both sides: {a}; (b) Morra value {m['value']:.0e}, optimal x from {m['optimal_x_from']:.6f} to {m['optimal_x_to']:.6f}: {b}", len(h) + len(load("morra")))

    # G2
    nm = {r["game"]: r for r in load("named_games")}
    bos = json.loads(nm["battle of the sexes"]["strategies"])
    mixed = [s for s in bos if 0 < s[0][0] < 1]
    a = nm["battle of the sexes"]["equilibria"] == 3 and len(mixed) == 1 and abs(mixed[0][0][0] - 2 / 3) < 1e-9 and abs(mixed[0][1][0] - 1 / 3) < 1e-9 \
        and nm["prisoners dilemma"]["equilibria"] == 1 and nm["matching pennies"]["equilibria"] == 1 and json.loads(nm["matching pennies"]["strategies"])[0] == [[0.5, 0.5], [0.5, 0.5]] \
        and nm["Shapley's game"]["equilibria"] == 1 and all(abs(v - 1 / 3) < 1e-9 for s in json.loads(nm["Shapley's game"]["strategies"])[0] for v in s)
    c = load("equilibrium_counts")
    b = all(r["equilibria"] % 2 == 1 for r in c) and sum(r["games"] for r in c) == 2000
    judge("G2", a and b, f"(a) named games: {a}; (b) counts {[(r['size'], r['equilibria'], r['games']) for r in c]}, all odd: {b}", len(nm) + 2000)

    # G3
    e = exp["G3"]
    v = load("condorcet")
    exact = [r for r in v if r["voters"] <= 51]
    a = exact[0]["as_fraction"] == e["three_voters"] and all(x["probability_of_no_winner"] < y["probability_of_no_winner"] for x, y in zip(exact, exact[1:])) \
        and max(r["probability_of_no_winner"] for r in exact) < e["limit"] and len(exact) == 25 and abs(v[-1]["probability_of_no_winner"] - e["limit"]) < 0.002 and v[-1]["voters"] == 1001
    cd = log["condorcet"]
    b = abs(cd["kelvin_from_stop37"] - cd["arcsin_one_third"]) < 1e-9 and abs(90 - cd["tetrahedron_dihedral_from_stop1"] - cd["arcsin_one_third"]) < 1e-9
    judge("G3", a and b, f"(a) 1/18 at 3, rising to {exact[-1]['probability_of_no_winner']:.6f} at 51; {v[-1]['probability_of_no_winner']:.6f} at 1,001 against {e['limit']:.6f}: {a}; "
          f"(b) arcsin(1/3) = Kelvin's angle = 90 less the tetrahedron's dihedral: {b}", len(v))

    # G4
    s = load("security_council")
    ok = len(s) == 15 and all(r["index"] == (exp["G4"]["permanent"] if r["weight"] == 7 else exp["G4"]["elected"]) for r in s) and log["council_sum"] == "1"
    judge("G4", ok, f"indices {s[0]['index']} and {s[5]['index']}, adding to {log['council_sum']}", len(s))

    # G5
    o = {r["steps"]: r for r in load("options")}
    ok = all(abs(o[100][k]) < 0.05 for k in ("call_less_black_scholes", "put_less_black_scholes")) and all(abs(o[1000][k]) < 0.005 for k in ("call_less_black_scholes", "put_less_black_scholes")) \
        and all(abs(r["parity_error"]) < 1e-10 and abs(r["american_call"] - r["european_call"]) < 1e-10 and r["american_put"] > r["european_put"] for r in o.values())
    judge("G5", ok, f"tree less Black-Scholes: {o[100]['call_less_black_scholes']:.4f} at 100 steps, {o[1000]['call_less_black_scholes']:.5f} at 1,000; American put {o[1000]['american_put']:.4f} "
          f"against European {o[1000]['european_put']:.4f}", len(o))

    # G6
    k = {r["fraction"]: r for r in load("kelly")}
    e = exp["G6"]
    ok = abs(e["kelly_fraction"] - 0.2) < 1e-12 and abs(k[0.2]["formula"] - e["growth_at_kelly"]) < 1e-12 and k[0.4]["formula"] < 0 and abs(k[0.4]["formula"] - e["growth_at_double"]) < 1e-12 \
        and all(abs(r["mean_log_growth_per_bet"] - r["formula"]) < 4 * r["standard_error"] for r in (k[0.2], k[0.4]))
    judge("G6", ok, f"growth at 0.2: {k[0.2]['mean_log_growth_per_bet']:.6f} (formula {k[0.2]['formula']:.6f}); at 0.4: {k[0.4]['mean_log_growth_per_bet']:.6f} ({k[0.4]['formula']:.6f})", len(k))

    json.dump(verdicts, open(OUT / "judge.json", "w"), indent=1)
    print(f"{sum(x['held'] for x in verdicts)} of {len(verdicts)} held")


if __name__ == "__main__":
    main()
