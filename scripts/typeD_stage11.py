"""Type D, stage 11 (docs/symmetry/typeD-11-predictions.md): the level formula H against stage 10's computed levels.

For nu = (a, b) and a label chi^(alpha; beta) at y-degree e (t = b - e):
  c = (min(alpha1, a - beta1 + t), min(alpha2 + t, b - beta2)), phi = the largest lambda' in Xi(nu) with lambda' <= c.
W1: out of sample (two-row nu with b >= 2 other than (2,2), (3,2)); W2: in sample ((a,1), (2,2), (3,2)).
Writes data/symmetry/typeD11.json.
Run: uv run python scripts/typeD_stage11.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from typeD_stage3 import candidates  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data/symmetry"


def pad(p, L=2):
    return tuple(p) + (0,) * (L - len(p))


def level_H(nu, alpha, beta, e):
    a, b = nu
    al, be = pad(alpha), pad(beta)
    t = b - e
    c = (min(al[0], a - be[0] + t), min(al[1] + t, b - be[1]))
    below = [pad(x[0]) for x in candidates(nu) if all(p <= q for p, q in zip(pad(x[0]), c))]
    if not below:
        return None
    return tuple(max(v[i] for v in below) for i in range(2))


def main() -> None:
    d = json.loads((OUT / "typeD10.json").read_text())["per_nu"]
    in_sample = {(a, 1) for a in range(1, 12)} | {(2, 2), (3, 2)}
    out = {"W1": {"labels": 0, "agree": 0, "failures": []}, "W2": {"labels": 0, "agree": 0, "failures": []}, "per_nu": {}}
    for tag, r in d.items():
        nu = tuple(r["nu"])
        key = "W2" if nu in in_sample else "W1"
        agree = 0
        for lab in r["labels"]:
            got = pad(lab["level"][0]) if lab["level"] is not None else None
            want = level_H(nu, lab["alpha"], lab["beta"], lab["k"])
            out[key]["labels"] += 1
            if got is not None and got == want:
                out[key]["agree"] += 1
                agree += 1
            elif len(out[key]["failures"]) < 20:
                out[key]["failures"].append({"nu": nu, "alpha": lab["alpha"], "beta": lab["beta"], "degree": lab["degree"],
                                             "e": lab["k"], "computed": got, "formula": want})
        out["per_nu"][tag] = {"labels": len(r["labels"]), "agree": agree, "sample": key}
    for key in ("W1", "W2"):
        out[key]["held"] = out[key]["labels"] > 0 and out[key]["agree"] == out[key]["labels"]
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "failures"} for k, v in out.items() if k != "per_nu"}, indent=1))
    print("first failures:", json.dumps(out["W1"]["failures"][:3] + out["W2"]["failures"][:3]))
    (OUT / "typeD11.json").write_text(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
