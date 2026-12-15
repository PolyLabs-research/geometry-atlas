"""Type D, stage 13: reads run after the registered checks (not registered; docs/symmetry/typeD-13-report.md).

R1: Y3's labels (Littlewood-Richardson numbers from two-variable Schur products) equal stage 10's computed labels, as sets, for
    every two-row nu with n <= 12.
R2: Y3 with planted errors, to show its parts can fail: (a) the closed-form level without its "- u"; (b) Lemma 1 without the bound
    u <= beta1 - beta2; (c) the twist with e* = e.
R3: how the labels split among the three cases of Step 3, and the fixed points of the involution, n <= 40.
Writes data/symmetry/typeD13_reads.json.
Run: .venv/bin/python scripts/typeD_stage13_reads.py
"""

from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import typeD_stage13 as s13  # noqa: E402

OUT = s13.OUT


def labels_from_lr(n):
    lr = {}
    for k in range(n + 1):
        for al in s13.two_row_parts(k):
            for be in s13.two_row_parts(n - k):
                for e, c in enumerate(s13.lr_two_variable(al, be, n)):
                    if c == 1:
                        lr.setdefault(e, []).append((al, be))
    return lr


def r1():
    d = json.loads((OUT / "typeD10.json").read_text())["per_nu"]
    same = 0
    diffs = []
    for r in d.values():
        nu = tuple(r["nu"])
        a, b = nu
        n = a + b
        lr = labels_from_lr(n)
        mine = {al + be + (e,) for e in range(b + 1) for (al, be) in lr.get(e, [])}
        theirs = {s13.pad(x["alpha"]) + s13.pad(x["beta"]) + (x["k"],) for x in r["labels"]}
        if mine == theirs:
            same += 1
        else:
            diffs.append({"nu": nu, "only_lr": sorted(mine - theirs)[:5], "only_computed": sorted(theirs - mine)[:5]})
    return {"nu": len(d), "same": same, "diffs": diffs}


def planted(nmax=12):
    out = {}
    keep = (s13.closed_level, s13.lemma1, s13.NMAX)
    try:
        s13.NMAX = nmax

        def bad_closed(nu, al, be, e):
            a, b = nu
            return (min(al[0], a - be[1]), min(al[0], b - be[1]))

        s13.closed_level = bad_closed
        r = s13.y3()
        out["closed_level_without_u"] = {"fail_ii": len(r["fail_ii"]), "held": r["held"]}
        s13.closed_level = keep[0]

        def bad_lemma1(al, be, e):
            u = e - al[1] - be[1]
            return 0 <= u <= al[0] - al[1]

        s13.lemma1 = bad_lemma1
        r = s13.y3()
        out["lemma1_without_beta_bound"] = {"fail_i": len(r["fail_i"]), "held": r["held"]}
        s13.lemma1 = keep[1]
    finally:
        s13.closed_level, s13.lemma1, s13.NMAX = keep
    # (c) the twist with e* = e, on the labels and levels of Y3's search, n <= nmax
    fails = total = 0
    for n in range(2, nmax + 1):
        lr = labels_from_lr(n)
        for b in range(1, n // 2 + 1):
            a = n - b
            nu = (a, b)
            level = {}
            for e in range(b + 1):
                for al, be in lr.get(e, []):
                    level[al + be + (e,)] = s13.closed_level(nu, al, be, e)
            for (a1, a2, b1, b2, e), (X, Y) in level.items():
                total += 1
                star = (b1, b2, a1, a2, e)
                if level.get(star) != (a - X, b - Y):
                    fails += 1
    out["twist_with_e_star_equal_e"] = {"labels": total, "failed": fails}
    return out


def r3(nmax=40):
    cases = Counter()
    fixed = Counter()
    for n in range(2, nmax + 1):
        lr = labels_from_lr(n)
        for b in range(1, n // 2 + 1):
            a = n - b
            for e in range(b + 1):
                for al, be in lr.get(e, []):
                    if al[0] <= b - be[1]:
                        cases["first (alpha1 <= b - beta2)"] += 1
                    elif al[0] <= a - be[1]:
                        cases["second"] += 1
                    else:
                        cases["third (alpha1 > a - beta2)"] += 1
                    X, Y = s13.closed_level((a, b), al, be, e)
                    if al == be and X + Y == sum(al):
                        fixed[n] += 1
    return {"nmax": nmax, "cases": dict(cases), "fixed_points_total": sum(fixed.values()),
            "fixed_points_odd_n": sum(v for k, v in fixed.items() if k % 2), "fixed_points_by_n_first": dict(sorted(fixed.items())[:6])}


def main() -> None:
    out = {"R1": r1(), "R2": planted(), "R3": r3()}
    (OUT / "typeD13_reads.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
