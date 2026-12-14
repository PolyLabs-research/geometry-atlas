"""Amendment 1 of docs/symmetry/lean-predictions.md: the axiom scan L4(d) and the tamper controls T1 and T2.

They work on the export of the 13 theorems written by `leanexport` (lean4export format 3.1.0, one JSON record per line).
No Lean file is touched.

    python3 -I scripts/lean_export_tamper.py axioms EXPORT           # exit 1 unless the axioms are exactly the three standard ones
    python3 -I scripts/lean_export_tamper.py tamper EXPORT OUTDIR    # write OUTDIR/t1.ndjson and OUTDIR/t2.ndjson

T1: `factor_two` gets the proof of `T_products`, a valid proof of a different statement.
T2: a new axiom `AtlasProofs.tamperedAxiom` states `factor_two`'s statement, and `factor_two`'s proof becomes that axiom. The
new name, term and declarations go at the end of the file, so every index stays in increasing order.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
RE_IE = re.compile(r'"ie":(\d+)')


def scan(path: Path):
    """Names, the largest name and term indices, the theorems (by name index) with their line numbers, and the axioms."""
    names = {0: ""}
    max_in = max_ie = 0
    thms: dict[int, tuple[int, dict]] = {}
    axioms: list[int] = []
    with open(path) as f:
        for ln, line in enumerate(f):
            if line.startswith('{"in":'):
                d = json.loads(line)
                if "str" in d:
                    pre, part = d["str"]["pre"], d["str"]["str"]
                else:
                    pre, part = d["num"]["pre"], str(d["num"]["i"])
                names[d["in"]] = f"{names[pre]}.{part}" if names[pre] else part
                max_in = max(max_in, d["in"])
            elif line.startswith('{"thm":'):
                d = json.loads(line)["thm"]
                thms[d["name"]] = (ln, d)
            elif line.startswith('{"axiom":'):
                axioms.append(json.loads(line)["axiom"]["name"])
            else:
                m = RE_IE.search(line)
                if m:
                    max_ie = max(max_ie, int(m.group(1)))
    return names, max_in, max_ie, thms, axioms


def dump(record: dict) -> str:
    return json.dumps(record, separators=(",", ":"), ensure_ascii=False) + "\n"


def cmd_axioms(path: Path) -> int:
    names, _, _, _, axioms = scan(path)
    found = sorted(names[a] for a in axioms)
    print(f"axioms in {path.name}: {', '.join(found)}")
    others = [a for a in found if a not in ALLOWED]
    if others or set(found) != ALLOWED:
        print(f"axiom scan: FLAGGED (not allowed: {', '.join(others) or 'none'}; missing: "
              f"{', '.join(sorted(ALLOWED - set(found))) or 'none'})")
        return 1
    print("axiom scan: only propext, Classical.choice, Quot.sound")
    return 0


def cmd_tamper(path: Path, outdir: Path) -> int:
    names, max_in, max_ie, thms, _ = scan(path)
    by_name = {names[k]: v for k, v in thms.items()}
    ln_target, target = by_name["AtlasProofs.factor_two"]
    ln_donor, donor = by_name["AtlasProofs.T_products"]
    assert ln_donor < ln_target, "the donor proof must come before the target in the export"
    assert target["levelParams"] == [] and donor["levelParams"] == []
    prefix = next(k for k, v in names.items() if v == "AtlasProofs")
    t1 = dict(target, value=donor["value"])
    new_name, new_term = max_in + 1, max_ie + 1
    t2_tail = [
        {"in": new_name, "str": {"pre": prefix, "str": "tamperedAxiom"}},
        {"const": {"name": new_name, "us": []}, "ie": new_term},
        {"axiom": {"isUnsafe": False, "levelParams": [], "name": new_name, "type": target["type"]}},
        {"thm": dict(target, value=new_term)},
    ]
    outdir.mkdir(parents=True, exist_ok=True)
    with open(path) as f, open(outdir / "t1.ndjson", "w") as o1, open(outdir / "t2.ndjson", "w") as o2:
        for ln, line in enumerate(f):
            if not line.endswith("\n"):
                line += "\n"
            if ln == ln_target:
                o1.write(dump({"thm": t1}))  # T1: same place, the donor's proof
                continue  # T2: moved to the end, with the axiom
            o1.write(line)
            o2.write(line)
        for record in t2_tail:
            o2.write(dump(record))
    print(f"T1: factor_two given the proof of T_products (term {donor['value']}) -> {outdir / 't1.ndjson'}")
    print(f"T2: axiom AtlasProofs.tamperedAxiom (name {new_name}, term {new_term}) as factor_two's proof -> "
          f"{outdir / 't2.ndjson'}")
    return 0


def main() -> int:
    if len(sys.argv) == 3 and sys.argv[1] == "axioms":
        return cmd_axioms(Path(sys.argv[2]))
    if len(sys.argv) == 4 and sys.argv[1] == "tamper":
        return cmd_tamper(Path(sys.argv[2]), Path(sys.argv[3]))
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main())
