"""Figures for the README (docs/figures/*.svg, light and dark versions).

lattice: Xi(nu) for nu = (4,2) and (3,2,1); each orbit drawn as nu's columns, B-type or D-type; numbers = dim H^xi (stage 8).
levels:  nu = (3,1,1): copies of three labels in each orbit's module (exotic rows; stage 8 checked them without Kato).
frontier: share of cases where copies = min(m, routes), by kind of nu, n <= 10 (stage 17).
Colours: the dataviz reference palette (categorical slots 1-2; ordinal blue ramp), validated in both modes.
Run: .venv/bin/python scripts/readme_figures.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from typeD_stage3 import candidates  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "docs/figures"
DATA = ROOT / "data/symmetry"

MODES = {
    "light": {"surface": "#ffffff", "ink": "#191919", "ink2": "#666666", "rule": "#c8c8c8", "B": "#257de0", "D": "#f47230",
              "c1": "#6aabf1", "c2": "#1757ac", "on_c2": "#ffffff", "bar": "#257de0"},
    "dark": {"surface": "#191919", "ink": "#efefef", "ink2": "#9c9c9c", "rule": "#4a4a4a", "B": "#338ced", "D": "#e76624",
             "c1": "#1b64be", "c2": "#84b9f3", "on_c2": "#0b0b0b", "bar": "#338ced"},
}
FONT = "system-ui, -apple-system, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif"


def esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def svg(w, h, body, c, title):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" role="img" '
            f'aria-label="{esc(title)}" font-family="{FONT}">\n<title>{esc(title)}</title>\n'
            f'<rect width="{w}" height="{h}" rx="10" fill="{c["surface"]}"/>\n' + "\n".join(body) + "\n</svg>\n")


def text(x, y, s, c, size=13, weight=400, anchor="start", color=None):
    return (f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" text-anchor="{anchor}" '
            f'fill="{color or c["ink"]}">{esc(s)}</text>')


def conj(p):
    return tuple(sum(1 for x in p if x > i) for i in range(p[0])) if p else ()


def pname(p):
    return "".join(map(str, p)) or "∅"


def columns_coloured(nu, lam):
    """nu's columns (lengths, in nu' order), each 'D' or 'B'; among equal lengths the D-type ones come first."""
    need = {}
    for c in conj(lam):
        need[c] = need.get(c, 0) + 1
    out = []
    for c in conj(nu):
        if need.get(c, 0):
            out.append((c, "D"))
            need[c] -= 1
        else:
            out.append((c, "B"))
    return out


def diagram(x, y, cols, c, cell=11):
    """a Young diagram, top-left at (x, y), columns coloured; returns (svg parts, width, height)."""
    parts = []
    for j, (L, T) in enumerate(cols):
        for i in range(L):
            parts.append(f'<rect x="{x + j * cell:.1f}" y="{y + i * cell:.1f}" width="{cell - 2}" height="{cell - 2}" rx="2" '
                         f'fill="{c[T]}"/>')
    return parts, len(cols) * cell, max(L for L, _ in cols) * cell


def hasse(nu):
    X = [(tuple(l), tuple(m)) for l, m in candidates(nu)]
    L = len(nu)
    pad = lambda p: tuple(p) + (0,) * (L - len(p))  # noqa: E731
    le = lambda a, b: all(u <= v for u, v in zip(pad(a[0]), pad(b[0])))  # noqa: E731
    covers = [(a, b) for a in X for b in X if a != b and le(a, b)
              and not any(z not in (a, b) and le(a, z) and le(z, b) for z in X)]
    return X, covers


def lattice_panel(x0, y0, w, h, nu, dims, c, caption, sub):
    X, covers = hasse(nu)
    rank = {x: sum(x[0]) for x in X}
    R = max(rank.values())
    levels = {}
    for x in sorted(X, key=lambda x: (rank[x], x[0])):
        levels.setdefault(rank[x], []).append(x)
    pos = {}
    for r, xs in levels.items():
        for i, x in enumerate(xs):
            px = x0 + w * (i + 1) / (len(xs) + 1)
            py = y0 + 74 + (h - 128) * (1 - r / R)
            pos[x] = (px, py)
    body = [text(x0 + w / 2, y0 + 14, caption, c, 14, 600, "middle"), text(x0 + w / 2, y0 + 31, sub, c, 12, 400, "middle", c["ink2"])]
    dh_of = {x: max(L for L, _ in columns_coloured(nu, x[0])) * 11 for x in X}
    for a, b in covers:
        (xa, ya), (xb, yb) = pos[a], pos[b]
        body.append(f'<line x1="{xa:.1f}" y1="{ya - 22:.1f}" x2="{xb:.1f}" y2="{yb - 18 + dh_of[b] + 17:.1f}" stroke="{c["rule"]}" stroke-width="1.5"/>')
    for x in X:
        px, py = pos[x]
        cols = columns_coloured(nu, x[0])
        parts, dw, dh = diagram(0, 0, cols, c)
        body.append(f'<g transform="translate({px - dw / 2:.1f},{py - 18:.1f})">' + "".join(parts) + "</g>")
        body.append(text(px, py - 18 + dh + 12, f"{dims[x]:,}", c, 11, 600, "middle"))
    return body


def fig_lattice(c, mode):
    d8 = json.loads((DATA / "typeD8.json").read_text())["per_nu"]

    def dims(key):
        out = {}
        for name, rec in d8[key]["pieces"].items():
            a, b = name.split(".")
            out[(tuple(int(t) for t in a), tuple(int(t) for t in b))] = rec["H_dim"]
        return out

    W, H = 980, 560
    body = [text(24, 34, "Shoji's modules of one Jordan type form a lattice", c, 18, 700),
            text(24, 56, "Each orbit is ν's columns, each B-type (from μ′) or D-type (from λ′). Going up turns B into D; the module shrinks.",
                 c, 13, 400, color=c["ink2"]),
            text(24, 74, "Under each orbit: the dimension of its harmonics H^ξ (computed exactly, stage 8).", c, 13, 400, color=c["ink2"])]
    lx = 24
    for T, lab in (("B", "B-type column (μ′): factor Δ_B"), ("D", "D-type column (λ′): factor Δ_D")):
        body.append(f'<rect x="{lx}" y="88" width="12" height="12" rx="2" fill="{c[T]}"/>')
        body.append(text(lx + 18, 99, lab, c, 12, 400, color=c["ink2"]))
        lx += 250
    body += lattice_panel(24, 116, 450, H - 130, (4, 2), dims("4.2"), c, "ν = (4,2): two rows", "the whole law is proved (stages 10–12)")
    body += lattice_panel(506, 116, 450, H - 130, (3, 2, 1), dims("3.2.1"), c, "ν = (3,2,1): the frontier",
                          "law computed; exact counts open (stages 17–18)")
    return svg(W, H, body, c, "The lattice of Shoji's modules of one Jordan type, for nu = (4,2) and (3,2,1)")


def fig_levels(c, mode):
    import typeD_stage14 as s14
    tables, _ = s14.load_tables()
    nu, n = (3, 1, 1), 5
    X, covers = hasse(nu)
    labs = [(((2,), (3,)), 3, "χ^(2;3) in degree 3", "one copy"),
            (((3, 1), (1,)), 5, "χ^(31;1) in degree 5", "two copies"),
            (((3,), (2,)), 6, "χ^(3;2) in degree 6", "two copies")]
    W, H = 980, 430
    body = [text(24, 34, "Every copy of a label has its own place in the lattice", c, 18, 700),
            text(24, 56, "ν = (3,1,1). Each square is an orbit's module H^ξ; the number is how many copies of the label it holds.",
                 c, 13, 400, color=c["ink2"]),
            text(24, 74, "A module holds exactly the copies whose level is at or above it. Proved for every (a,1,1) (stage 16).",
                 c, 13, 400, color=c["ink2"])]
    lx = 24
    for k, lab in ((0, "no copy"), (1, "one copy"), (2, "two copies")):
        fill = c["surface"] if k == 0 else c["c1" if k == 1 else "c2"]
        body.append(f'<rect x="{lx}" y="88" width="14" height="14" rx="3" fill="{fill}" stroke="{c["rule"]}"/>')
        body.append(text(lx + 20, 100, lab, c, 12, 400, color=c["ink2"]))
        lx += 120
    rank = {x: sum(x[0]) for x in X}
    R = max(rank.values())
    lev = {}
    for x in sorted(X, key=lambda x: (rank[x], x[0])):
        lev.setdefault(rank[x], []).append(x)
    pw = 300
    for p, (chi, d, title, sub) in enumerate(labs):
        x0, y0, h = 24 + p * (pw + 16), 118, H - 130
        body.append(text(x0 + pw / 2, y0 + 14, title, c, 14, 600, "middle"))
        body.append(text(x0 + pw / 2, y0 + 31, sub + " in the bottom", c, 12, 400, "middle", c["ink2"]))
        pos = {}
        for r, xs in lev.items():
            for i, x in enumerate(xs):
                t = (tuple(x[0]) + (0, 0))[1]
                pos[x] = (x0 + pw * (1 + 1.25 * t) / 3.4, y0 + 60 + (h - 100) * (1 - r / R))
        for a, b in covers:
            (xa, ya), (xb, yb) = pos[a], pos[b]
            body.append(f'<line x1="{xa:.1f}" y1="{ya - 13:.1f}" x2="{xb:.1f}" y2="{yb + 13:.1f}" stroke="{c["rule"]}" stroke-width="1.5"/>')
        for x in X:
            k = tables[n].row(x).get((chi, d), 0)
            px, py = pos[x]
            fill = c["surface"] if k == 0 else c["c1" if k == 1 else "c2"]
            ink = c["ink"] if k < 2 else c["on_c2"]
            body.append(f'<rect x="{px - 13:.1f}" y="{py - 13:.1f}" width="26" height="26" rx="5" fill="{fill}" stroke="{c["rule"]}"/>')
            body.append(text(px, py + 5, k, c, 13, 700, "middle", ink))
            left = (tuple(x[0]) + (0, 0))[1] == 0
            body.append(text(px - 18 if left else px + 18, py + 4, f"({pname(x[0])};{pname(x[1])})", c, 10, 400,
                             "end" if left else "start", c["ink2"]))
    return svg(W, H, body, c, "Copies of three labels in the modules of nu = (3,1,1)")


def fig_frontier(c, mode):
    d17 = json.loads((DATA / "typeD17.json").read_text())
    g0, bk = d17["checks"]["G0"], d17["by_kind"]
    rows = [("Two rows and (a,1,1)", g0["ok"], g0["cases"], "proved"),
            ("One long column (hooks)", bk["hook"]["ok"], bk["hook"]["cases"], ""),
            ("Long columns of distinct lengths", bk["distinct"]["ok"], bk["distinct"]["cases"], ""),
            ("Repeated long columns", bk["repeated"]["ok"], bk["repeated"]["cases"], "")]
    W, H = 980, 300
    body = [text(24, 34, "Where the simple count stops", c, 18, 700),
            text(24, 56, "Share of (label, orbit) cases where copies = min(m, routes), for every ν with n ≤ 10 (stage 17).",
                 c, 13, 400, color=c["ink2"]),
            text(24, 74, "The route count stays an upper bound in all 1,072,340 cases; beyond two rows and (a,1,1) it is no longer exact.",
                 c, 13, 400, color=c["ink2"])]
    x0, bw, y = 280, 440, 104
    for frac in (0, 0.25, 0.5, 0.75, 1.0):
        gx = x0 + bw * frac
        body.append(f'<line x1="{gx:.1f}" y1="{y - 6}" x2="{gx:.1f}" y2="{y + 4 * 40 - 8}" stroke="{c["rule"]}" stroke-width="1" '
                    f'opacity="0.6"/>')
        body.append(text(gx, y + 4 * 40 + 8, f"{int(frac * 100)}%", c, 11, 400, "middle", c["ink2"]))
    for i, (lab, ok, n, note) in enumerate(rows):
        yy = y + i * 40
        share = ok / n
        body.append(text(x0 - 12, yy + 14, lab, c, 13, 400, "end"))
        body.append(f'<rect x="{x0}" y="{yy + 4}" width="{bw * share:.1f}" height="14" rx="4" fill="{c["bar"]}"/>')
        body.append(text(x0 + bw * share + 8, yy + 16, f"{100 * share:.1f}%  ({ok:,} of {n:,}){'  ' + note if note else ''}",
                         c, 12, 400))
    return svg(W, H, body, c, "Share of cases where copies equal min(m, routes), by kind of shape")


def main() -> None:
    FIG.mkdir(parents=True, exist_ok=True)
    for mode, c in MODES.items():
        for name, fn in (("lattice", fig_lattice), ("levels", fig_levels), ("frontier", fig_frontier)):
            (FIG / f"{name}-{mode}.svg").write_text(fn(c, mode))
    print("wrote", sorted(p.name for p in FIG.glob("*.svg")))


if __name__ == "__main__":
    main()
