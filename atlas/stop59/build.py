"""Stop 59 build: the atlas as a collection. Writes data/collection/."""
from __future__ import annotations

import json
import os
import re
import subprocess
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

OUT = Path("data/collection")


def write(rows, path):
    assert rows, path
    keys = list(rows[0])
    assert all(list(r) == keys for r in rows), path
    pq.write_table(pa.Table.from_pylist(rows), path, compression="zstd")


def git(*args):
    return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout


def first_add(path):
    out = git("log", "--diff-filter=A", "--format=%H %ct", "--", path).strip().splitlines()
    return out[-1].split() if out else (None, None)


def judge_json_path(nn):
    src = Path(f"atlas/stop{nn}/judge.py").read_text()
    m = re.search(r'OUT = Path\("([^"]+)"\)', src)
    return (m.group(1) + "/judge.json") if m else None


def main():
    t0 = time.time()
    log = {}
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- ledger and C1
    lrow = []
    for k in range(1, 59):
        nn = f"{k:02d}"
        pc, pt = first_add(f"docs/stop-{nn}-predictions.md")
        bc, bt = first_add(f"atlas/stop{nn}/build.py")
        anc = pc is not None and bc is not None and pc != bc and subprocess.run(["git", "merge-base", "--is-ancestor", pc, bc]).returncode == 0
        files = git("show", "--name-only", "--format=", pc).split() if pc else []
        jp = judge_json_path(nn)
        verdicts = json.load(open(jp)) if jp and os.path.exists(jp) else []
        rep = Path(f"docs/stop-{nn}-report.md").read_text()
        sec = rep.split("## Result", 1)[1] if "## Result" in rep else ""
        m = re.search(r"(\d+) of (\d+)", sec)
        lrow.append({"stop": k, "predictions_commit": pc, "build_commit": bc, "predictions_before_build": anc, "expected_in_same_commit": f"data/expected/stop-{nn}.json" in files,
                     "judge_json": jp, "verdicts": len(verdicts), "held": sum(v["held"] for v in verdicts), "failed": sum(not v["held"] for v in verdicts),
                     "report_held": int(m.group(1)) if m else None, "report_of": int(m.group(2)) if m else None})
    write(lrow, OUT / "ledger.parquet")
    print(f"  ledger: predictions before build on {sum(r['predictions_before_build'] for r in lrow)} of 58 [{time.time() - t0:.0f}s]", flush=True)

    # ---- C2: re-run every judge
    rrow = []
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for r in lrow:
        nn = f"{r['stop']:02d}"
        jp = r["judge_json"]
        committed = git("show", f"HEAD:{jp}")
        t1 = time.time()
        p = subprocess.run(["nice", "-n", "10", "uv", "run", "-q", "python", "-W", "ignore", "-m", f"atlas.stop{nn}.judge"], capture_output=True, text=True, env=env, timeout=3000)
        rerun = Path(jp).read_text() if os.path.exists(jp) else ""
        same_bytes = rerun == committed
        try:
            a, b = json.loads(committed), json.loads(rerun)
            same_flags = [(v["prediction"], v["held"]) for v in a] == [(v["prediction"], v["held"]) for v in b]
        except Exception:
            same_flags = False
        if not same_bytes:
            (OUT / "reruns").mkdir(exist_ok=True)
            (OUT / "reruns" / f"stop-{nn}-judge.json").write_text(rerun)
        subprocess.run(["git", "checkout", "--", jp], check=True)
        rrow.append({"stop": r["stop"], "exit_code": p.returncode, "same_bytes": same_bytes, "same_verdicts": same_flags, "seconds": time.time() - t1})
        print(f"    stop {nn}: exit {p.returncode}, bytes {same_bytes}, verdicts {same_flags} [{time.time() - t0:.0f}s]", flush=True)
    write(rrow, OUT / "judge_reruns.parquet")

    # ---- C3: the source record
    text = Path("docs/sources.md").read_text()
    body, imp = text.split("## My imprecisions", 1)
    srow = []
    in_items = False                                  # first run counted any table row starting with a number (a comparison table too)
    for line in body.splitlines():
        if line.startswith("| # |"):
            in_items = True
        elif not line.startswith("|"):
            in_items = False
        m = re.match(r"^\| (\d+) \|(.*)\|\s*$", line)
        if m and in_items:
            cells = [c.strip() for c in line.strip().strip("|").split("|")]
            v = cells[-1]
            kind = "CONFIRMED" if v.startswith("CONFIRMED") else "PARTLY" if v.startswith("PARTLY") else "NOT FOUND" if v.startswith("NOT FOUND") else "OTHER"
            srow.append({"row": int(m.group(1)), "columns": len(cells), "verdict": kind})
    covers = []
    for m in re.finditer(r"[Rr]ows (\d+) to (\d+) cover ([^;\n]*?)\(", text):
        stops = [int(x) for x in re.findall(r"\d+", re.sub(r"\(.*", "", m.group(3)))]
        covers.append((int(m.group(1)), int(m.group(2)), stops))
    for s in srow:
        s["stops"] = json.dumps(next((c[2] for c in covers if c[0] <= s["row"] <= c[1]), []))
    write(srow, OUT / "source_rows.parquet")
    imps = [int(x) for x in re.findall(r"^(\d+)\. ", imp, flags=re.M)]
    log["imprecision_numbers"] = imps
    log["source_header"] = re.search(r"Of (\d[\d,]*) items: (\d+) confirmed, (\d+) partly, (\d+) not found", text).groups()

    # ---- C4: joins
    jrow = []
    for k in range(1, 59):
        rep = Path(f"docs/stop-{k:02d}-report.md").read_text()
        named = set()
        for m in re.finditer(r"[Ss]tops? ((?:\d+(?:, | and | to |, and )?)+)", rep):
            named |= {int(x) for x in re.findall(r"\d+", m.group(1))}
        named.discard(k)
        named = {t for t in named if 1 <= t <= 58}    # first run kept numbers that cannot be stops ("stop 37 and 90 degrees")
        for t in sorted(named):
            jrow.append({"stop": k, "names": t, "earlier": t < k})
    write(jrow, OUT / "joins.parquet")

    # ---- C5: catalogue
    crow = []
    for path in sorted(Path("data").rglob("*.parquet")):
        if path.parts[1] == "sources":
            continue
        try:
            t = pq.read_table(path)
            crow.append({"path": str(path), "rows": t.num_rows, "columns": t.num_columns, "opened": True})
        except Exception:
            crow.append({"path": str(path), "rows": -1, "columns": -1, "opened": False})
    write(crow, OUT / "catalogue.parquet")
    folders = sorted({str(p.parent) for p in Path("data").rglob("judge.json")})
    log["judge_folders"] = len(folders)
    log["judge_folders_without_readme"] = [f for f in folders if not Path(f, "README.md").exists()]

    log["seconds"] = time.time() - t0
    json.dump(log, open(OUT / "build_log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
