"""Predictions L2 (docs/symmetry/lean-predictions.md) and LS2 (docs/symmetry/lean-star-predictions.md): the registered Lean
statements, and the definitions they use, are unchanged since their registration commits; only proofs were added.

- Pilot group (registered 311141d, with placeholder proofs then): compares, for each theorem, the text from `theorem NAME` up
  to `:= by`.
- Star group (registered ec2de9a as Prop definitions, no proofs at all): compares the text of each definition (up to the first
  blank line), and checks that each statement is proved by a theorem whose type is exactly that definition.

    python3 -I scripts/lean_statements_check.py
"""
from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
GROUPS = [
    {
        "name": "pilot (L2)",
        "commit": "311141d",
        "files": ["Basic", "ConeVertices", "KeyInequality", "Uniqueness", "ProductForm"],
        "theorems": ["cone_coordinates", "two_le_card_supp", "extreme_point_support", "control_sign_needed", "example_A3",
                     "sub_act_eq", "key_inequality", "row_eq_zero_iff", "equal_edge_entries_iff", "T_eq", "T_products",
                     "flip_symmetry", "factor_two"],
        "defs": ["refl", "act", "supp", "coneSection", "T", "coxA4", "coxB4", "coxF4", "nu"],
        "statements": [],
    },
    {
        "name": "star theorem (LS2)",
        "commit": "ec2de9a",
        "files": ["StarSnub"],
        "theorems": [],
        "defs": ["IsStar", "starT", "starPlane", "StarLeaf", "StarCenter", "StarEigenspace", "StarMinusOne", "StarPlane",
                 "StarShift", "StarClosedForm", "SnubFactorTwo", "FoldCosine"],
        "statements": ["StarLeaf", "StarCenter", "StarEigenspace", "StarMinusOne", "StarPlane", "StarShift",
                       "StarClosedForm", "SnubFactorTwo", "FoldCosine"],
    },
    {
        "name": "exponent law (X4)",
        "commit": "09d2a00",
        "files": ["ExponentLaw"],
        "theorems": [],
        "defs": ["PowersNonsingular", "OddPowersNonsingular", "PfaffianPowersNonsingular", "ParityOrthogonal"],
        "statements": ["PowersNonsingular", "OddPowersNonsingular", "PfaffianPowersNonsingular", "ParityOrthogonal"],
    },
]

def texts(src: str, theorems: list[str], defs: list[str]) -> dict[str, str]:
    out = {}
    for name in theorems:
        m = re.search(rf"^theorem {re.escape(name)}\b.*?:= by\n", src, re.S | re.M)
        if m:
            out[name] = m.group(0)
    for name in defs:
        m = re.search(rf"^(noncomputable )?def {re.escape(name)}\b.*?(?=\n\n|\Z)", src, re.S | re.M)
        if m:
            out[name] = m.group(0)
    return out


def main() -> int:
    bad_total = 0
    for g in GROUPS:
        old, new, new_src = {}, {}, ""
        for f in g["files"]:
            path = f"lean/AtlasProofs/{f}.lean"
            old_src = subprocess.run(["git", "-C", str(ROOT), "show", f"{g['commit']}:{path}"], check=True,
                                     capture_output=True, text=True).stdout
            src = (ROOT / path).read_text()
            new_src += src
            old.update(texts(old_src, g["theorems"], g["defs"]))
            new.update(texts(src, g["theorems"], g["defs"]))
        bad = 0
        for name in g["theorems"] + g["defs"]:
            if name not in old or name not in new:
                print(f"MISSING  {name}: registered={name in old} now={name in new}")
                bad += 1
            elif old[name] != new[name]:
                print(f"CHANGED  {name}")
                bad += 1
            else:
                print(f"same     {name}")
        for st in g["statements"]:
            if re.search(rf"^theorem \w+ : {re.escape(st)} :=", new_src, re.M):
                print(f"proved   {st}")
            else:
                print(f"UNPROVED {st}")
                bad += 1
        n_items = len(g["theorems"]) + len(g["defs"])
        print(f"{g['name']}: {'HELD' if bad == 0 else 'FAILED'} ({n_items} items compared with {g['commit']}"
              f"{', ' + str(len(g['statements'])) + ' statements proved' if g['statements'] else ''}; {bad} problems)")
        bad_total += bad
    return 0 if bad_total == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
