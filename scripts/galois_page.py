"""Build docs/symmetry/galois-twins.html from data/symmetry/galois_drawings.json and galois_checks.json
(scripts/galois_checks.py): the 3D snubs drawn from every Galois conjugate of theta_2, side by side.

    uv run python scripts/galois_page.py
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
SYM = ROOT / "data/symmetry"
OUT = ROOT / "docs/symmetry/galois-twins.html"

PHI = (1 + math.sqrt(5)) / 2
PHIB = (1 - math.sqrt(5)) / 2
EXACT = {  # value -> (exact form, representation)
    "icosahedron": [(math.sqrt(5), "√5", "same"), (-math.sqrt(5), "−√5", "same")],
    "snub cube": [(1 + math.sqrt(7), "1 + √7", "same"), (1 - math.sqrt(7), "1 − √7", "same")],
    "snub dodecahedron": [(PHI + math.sqrt(6 + math.sqrt(5)), "φ + √(6 + √5)", "same"),
                          (PHI - math.sqrt(6 + math.sqrt(5)), "φ − √(6 + √5)", "same"),
                          (PHIB + math.sqrt(6 - math.sqrt(5)), "φ̄ + √(6 − √5)", "other"),
                          (PHIB - math.sqrt(6 - math.sqrt(5)), "φ̄ − √(6 − √5)", "other")],
}


def align(X):
    """Rotate so vertex 0 points up and its first neighbour's horizontal direction is +x; scale to max radius 1."""
    X = np.array(X, float)
    X = X / np.max(np.linalg.norm(X, axis=1))
    up = X[0] / np.linalg.norm(X[0])
    ref = X[1] - (X[1] @ up) * up
    if np.linalg.norm(ref) < 1e-9:
        ref = np.cross(up, [1.0, 0, 0])
    ex = ref / np.linalg.norm(ref)
    ez = np.cross(ex, up)
    M = np.vstack([ex, up, ez])
    return (X @ M.T).round(5).tolist()


def main():
    dr = json.loads((SYM / "galois_drawings.json").read_text())
    ck = json.loads((SYM / "galois_checks.json").read_text())
    shapes = []
    for name in ("icosahedron", "snub cube", "snub dodecahedron"):
        d, c = dr[name], ck[name]
        twins = []
        for key, X in d["drawings"].items():
            th = float(key)
            form, rep = next((f, r) for v, f, r in EXACT[name] if abs(v - th) < 1e-6)
            cc = c["conjugates"][key]
            fw = {k: max(abs(x) for x in v) for k, v in cc["face_windings"].items()}
            vfw = max(abs(x) for x in cc["vertex_figure_windings"])
            cv = cc["convexity"]
            twins.append({"theta": th, "form": form, "rep": rep, "X": align(X), "faces_winding": fw,
                          "vf_winding": vfw, "convex": cv["convex"], "extreme": cv["extreme"], "hull_edges": cv["hull_edges"],
                          "edges": c["edges"], "vertices": c["vertices"]})
        twins.sort(key=lambda t: -t["theta"])
        # reorder the dodecahedron as the 2 x 2 grid of the two switches
        if name == "snub dodecahedron":
            order = ["φ + √(6 + √5)", "φ − √(6 + √5)", "φ̄ + √(6 − √5)", "φ̄ − √(6 − √5)"]
            twins.sort(key=lambda t: order.index(t["form"]))
        shapes.append({"name": name, "E": d["edges"], "F": d["faces"], "twins": twins})
    verdicts = ck["verdicts"]
    blob = json.dumps({"shapes": shapes, "verdicts": verdicts}, separators=(",", ":"), ensure_ascii=False)
    OUT.write_text(TEMPLATE.replace("__DATA__", blob), encoding="utf-8")
    print("wrote", OUT, OUT.stat().st_size, "bytes")


TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Galois twins: what the other roots draw</title>
<style>
.viz-root{--page:#f9f9f9;--surface:#ffffff;--text:#191919;--text2:#666666;--grid:#e7e7e7;--axis:#c2c2c2;--k1:#257de0;--k2:#f47230;--wash:rgba(37,125,224,.10)}
@media (prefers-color-scheme: dark){:root:where(:not([data-theme="light"])) .viz-root{--page:#0b0b0b;--surface:#191919;--text:#efefef;--text2:#9c9c9c;--grid:#303030;--axis:#474747;--k1:#338ced;--k2:#e76624;--wash:rgba(51,140,237,.16)}}
:root[data-theme="dark"] .viz-root{--page:#0b0b0b;--surface:#191919;--text:#efefef;--text2:#9c9c9c;--grid:#303030;--axis:#474747;--k1:#338ced;--k2:#e76624;--wash:rgba(51,140,237,.16)}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--text);font:15px/1.5 system-ui,-apple-system,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif}
main{max-width:1260px;margin:0 auto;padding:26px 18px 60px}
h1{font-size:26px;line-height:1.25;margin:0 0 6px;font-weight:650}
h2{font-size:19px;margin:0 0 4px;font-weight:620}
p{margin:0 0 10px}
.lede{color:var(--text2);max-width:940px;margin-bottom:16px}
.sub{color:var(--text2);font-size:13.5px;margin:0 0 10px;max-width:960px}
.top{display:flex;justify-content:space-between;align-items:flex-start;gap:16px}
.card{background:var(--surface);border-radius:10px;padding:16px 18px;margin:0 0 16px}
button{font:inherit;color:inherit}
.btn{background:transparent;border:1px solid var(--axis);border-radius:999px;padding:3px 11px;font-size:13px;cursor:pointer}
.btn:hover{background:var(--wash)}
.btn[aria-pressed="true"]{border-color:var(--k1);background:var(--wash);font-weight:600}
.theme{border-radius:8px;background:var(--surface);white-space:nowrap}
.filters{display:flex;flex-wrap:wrap;gap:8px 12px;align-items:center;margin:0 0 12px}
.views{display:grid;grid-template-columns:repeat(auto-fit,minmax(270px,1fr));gap:14px}
.views.four{grid-template-columns:repeat(2,1fr)}
@media (max-width:760px){.views.four{grid-template-columns:1fr}}
.view canvas{width:100%;height:340px;display:block;border:1px solid var(--grid);border-radius:10px;cursor:grab;touch-action:none;background:var(--surface)}
.view canvas:focus{outline:2px solid var(--k1);outline-offset:2px}
.cap{font-size:13.5px;color:var(--text2);margin:6px 2px 0}
.cap b{color:var(--text)}
.legend{display:flex;flex-wrap:wrap;gap:4px 16px;font-size:12.5px;color:var(--text2);margin:8px 0 4px;align-items:center}
.legend span{display:inline-flex;align-items:center;gap:6px}
.swsq{display:inline-block;width:12px;height:12px;border-radius:2px}
table{border-collapse:collapse;width:100%;font-size:13.5px}
th,td{text-align:left;padding:5px 8px;border-bottom:1px solid var(--grid)}
th{color:var(--text2);font-weight:600}
td.n{text-align:right;font-variant-numeric:tabular-nums}
.ok{font-weight:600}
</style>
</head>
<body class="viz-root">
<main>
<div class="top">
  <div>
    <h1>Galois twins: what the other roots draw</h1>
    <p class="lede">The slowest vibration of a snub's network draws the snub itself, at a number θ₂ such as 1 + √7. That number is
    a root of a whole-number polynomial, and its partner roots (here 1 − √7) are vibrations of the same network too. Each draws the
    network again. Only θ₂ gives the convex shape. The others are star twins, the way −√5 turns the icosahedron into the great
    icosahedron.</p>
  </div>
  <button class="btn theme" id="theme" type="button">Dark mode</button>
</div>

<div class="card">
  <div class="filters" id="pick" role="group" aria-label="Choose a shape"></div>
  <p class="sub">Drag any view to turn them all, or use the arrow keys on a focused view. Every drawing is placed with the same
  corner at the top.</p>
  <div class="legend"><span><i class="swsq" style="background:var(--k1)"></i>triangles</span>
    <span><i class="swsq" style="background:var(--k2)"></i>squares or pentagons (pentagrams when they wind twice)</span>
    <span>lines: the network's edges</span></div>
  <div class="views" id="views"></div>
  <p class="sub" id="note" style="margin-top:10px"></p>
</div>

<div class="card">
  <h2>The numbers behind the pictures</h2>
  <table id="tbl"><thead><tr><th>Shape</th><th>Root</th><th>Value</th><th>Representation</th><th>Squares, pentagons</th>
  <th>Corner figures</th><th>Convex</th><th>Corners on the hull</th><th>Edges on the hull</th></tr></thead><tbody></tbody></table>
  <p class="sub" style="margin-top:8px">"Winds twice" means the polygon goes round its centre twice, like a pentagram. The corner
  figure is the ring of a corner's neighbours, in the order they have on the convex shape.</p>
</div>

<div class="card">
  <h2>What was checked</h2>
  <table id="checks"><thead><tr><th>Check</th><th>Statement</th><th>Result</th></tr></thead><tbody></tbody></table>
  <p class="sub" style="margin-top:8px">Predictions were written before the code (docs/symmetry/galois-predictions.md), and the report
  is docs/symmetry/galois-report.md. The data comes from scripts/galois_checks.py.</p>
</div>
</main>
<script>
const D = __DATA__;
const $ = id => document.getElementById(id);
const css = v => getComputedStyle(document.body).getPropertyValue(v).trim();
function h(tag, attrs, parent, text) { const e = document.createElement(tag); for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (text !== undefined) e.textContent = text; if (parent) parent.appendChild(e); return e; }
const NOTE = {
  "icosahedron": "Two roots, ±√5. The second is the classical great icosahedron: the same 12 corners, but every edge joins corners that are not neighbours on the outside, and each corner's ring of neighbours is a pentagram.",
  "snub cube": "Two roots, 1 ± √7. The twin keeps all 24 corners on the outside and keeps its squares and triangles, but no edge lies on the outside and each corner's ring of neighbours winds twice: the snub cube's own great icosahedron.",
  "snub dodecahedron": "Four roots, set out by two switches. Left to right: the other root with the same √5 makes each corner's ring wind twice. Top to bottom: changing √5 to −√5 turns a 72° turn into a 144° one, so the pentagons become pentagrams. The bottom right does both."
};
let cur = 0, R = mulM(rotX(-0.35), rotY(0.4)), dirty = true;
let spin = !matchMedia("(prefers-reduced-motion: reduce)").matches;
function rotY(a) { const c = Math.cos(a), s = Math.sin(a); return [[c, 0, s], [0, 1, 0], [-s, 0, c]]; }
function rotX(a) { const c = Math.cos(a), s = Math.sin(a); return [[1, 0, 0], [0, c, -s], [0, s, c]]; }
function mulM(A, B) { return A.map(r => [0, 1, 2].map(j => r[0] * B[0][j] + r[1] * B[1][j] + r[2] * B[2][j])); }
const rep = r => r === "same" ? "same as θ₂" : "conjugate (√5 → −√5)";
const winds = w => Math.round(w) === 1 ? "wind once" : `wind ${Math.round(w) === 2 ? "twice" : Math.round(w) + " times"}`;

function render(cv, s, tw) {
  const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, hh = cv.clientHeight;
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(hh * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(hh * dpr); }
  const ctx = cv.getContext("2d"); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, w, hh);
  const sc = Math.min(w, hh) * 0.42, cx = w / 2, cy = hh / 2;
  const Q = tw.X.map(p => { const x = R[0][0] * p[0] + R[0][1] * p[1] + R[0][2] * p[2], y = R[1][0] * p[0] + R[1][1] * p[1] + R[1][2] * p[2],
    z = R[2][0] * p[0] + R[2][1] * p[1] + R[2][2] * p[2]; const f = 1 / (1 - 0.18 * z); return [cx + sc * x * f, cy - sc * y * f, z]; });
  const k1 = css("--k1"), k2 = css("--k2"), txt = css("--text");
  const faces = s.F.map(f => ({f, z: f.reduce((a, i) => a + Q[i][2], 0) / f.length})).sort((a, b) => a.z - b.z);
  for (const {f, z} of faces) { ctx.beginPath(); f.forEach((i, j) => j ? ctx.lineTo(Q[i][0], Q[i][1]) : ctx.moveTo(Q[i][0], Q[i][1])); ctx.closePath();
    ctx.globalAlpha = 0.10 + 0.16 * (z + 1) / 2; ctx.fillStyle = f.length === 3 ? k1 : k2; ctx.fill("evenodd");
    if (f.length > 3) { ctx.globalAlpha = 0.55 + 0.4 * (z + 1) / 2; ctx.strokeStyle = k2; ctx.lineWidth = 1.6; ctx.stroke(); } }
  const order = s.E.map((e, i) => i).sort((a, b) => (Q[s.E[a][0]][2] + Q[s.E[a][1]][2]) - (Q[s.E[b][0]][2] + Q[s.E[b][1]][2]));
  ctx.lineCap = "round"; ctx.strokeStyle = txt;
  for (const i of order) { const [a, b] = s.E[i], f = ((Q[a][2] + Q[b][2]) / 2 + 1) / 2;
    ctx.globalAlpha = 0.12 + 0.5 * f; ctx.lineWidth = 0.6 + 0.9 * f; ctx.beginPath(); ctx.moveTo(Q[a][0], Q[a][1]); ctx.lineTo(Q[b][0], Q[b][1]); ctx.stroke(); }
  ctx.fillStyle = txt; Q.forEach(q => { ctx.globalAlpha = 0.2 + 0.6 * (q[2] + 1) / 2; ctx.beginPath(); ctx.arc(q[0], q[1], 1.8, 0, 2 * Math.PI); ctx.fill(); });
  ctx.globalAlpha = 1;
}

function build() {
  const s = D.shapes[cur], V = $("views"); V.innerHTML = ""; V.classList.toggle("four", s.twins.length === 4);
  s.twins.forEach((tw, k) => { const box = h("div", {class: "view"}, V);
    const cv = h("canvas", {tabindex: "0", "aria-label": `${s.name} drawn from ${tw.form}`}, box); cv.dataset.k = k;
    const big = Object.keys(tw.faces_winding).filter(x => x !== "3");
    const nm = big[0] === "4" ? "squares" : "pentagons";
    const faceTxt = !big.length ? "triangles only" : Math.round(tw.faces_winding[big[0]]) === 2 ? `${nm} become ${big[0] === "4" ? "star squares" : "pentagrams"}` : `${nm} stay ${nm}`;
    h("div", {class: "cap"}, box).innerHTML = `<b>from ${tw.form} = ${tw.theta.toFixed(4)}</b>${k === 0 ? " (θ₂)" : ""}<br>${tw.convex ? "convex: the snub itself" : "a star twin"}; ${faceTxt}; corner rings ${winds(tw.vf_winding)}`;
    attach(cv); });
  $("note").textContent = NOTE[s.name]; dirty = true;
}
function attach(cv) { let drag = null;
  cv.addEventListener("pointerdown", e => { drag = [e.clientX, e.clientY]; cv.setPointerCapture(e.pointerId); cv.style.cursor = "grabbing"; });
  cv.addEventListener("pointermove", e => { if (!drag) return; const dx = e.clientX - drag[0], dy = e.clientY - drag[1]; drag = [e.clientX, e.clientY];
    R = mulM(rotX(dy * 0.009), mulM(rotY(dx * 0.009), R)); dirty = true; });
  cv.addEventListener("pointerup", () => { drag = null; cv.style.cursor = "grab"; });
  cv.addEventListener("keydown", e => { const a = 0.08; if (e.key === "ArrowLeft") R = mulM(rotY(-a), R); else if (e.key === "ArrowRight") R = mulM(rotY(a), R);
    else if (e.key === "ArrowUp") R = mulM(rotX(-a), R); else if (e.key === "ArrowDown") R = mulM(rotX(a), R); else return; e.preventDefault(); dirty = true; }); }
function frame() { if (spin) { R = mulM(rotY(0.004), R); dirty = true; }
  if (dirty) { const s = D.shapes[cur]; [...$("views").querySelectorAll("canvas")].forEach(cv => render(cv, s, s.twins[+cv.dataset.k])); dirty = false; }
  requestAnimationFrame(frame); }

D.shapes.forEach((s, i) => { const b = h("button", {class: "btn", type: "button", "aria-pressed": String(i === cur)}, $("pick"), s.name);
  b.addEventListener("click", () => { cur = i; [...$("pick").children].forEach(x => x.setAttribute("aria-pressed", String(x === b))); build(); }); });
const sp = h("button", {class: "btn", type: "button", "aria-pressed": String(spin)}, $("pick"), "Turn slowly");
sp.addEventListener("click", () => { spin = !spin; sp.setAttribute("aria-pressed", String(spin)); });

D.shapes.forEach(s => s.twins.forEach((tw, k) => { const tr = h("tr", {}, $("tbl").tBodies[0]);
  const big = Object.keys(tw.faces_winding).filter(x => x !== "3");
  [[s.name], [tw.form + (k === 0 ? " (θ₂)" : "")], [tw.theta.toFixed(6), 1], [rep(tw.rep)], [big.length ? winds(tw.faces_winding[big[0]]) : "-"],
   [winds(tw.vf_winding)], [tw.convex ? "yes" : "no"], [`${tw.extreme} of ${tw.vertices}`, 1], [`${tw.hull_edges} of ${tw.edges}`, 1]]
    .forEach(([v, n]) => h("td", n ? {class: "n"} : {}, tr, String(v))); }));
const CHECKS = [["G1", "Every partner root is a vibration of the network with multiplicity exactly d (7 networks)"],
  ["G2", "Only θ₂'s drawing is convex (7 networks)"], ["G3", "The icosahedron's −√5 drawing is the great icosahedron"],
  ["G4", "The snub dodecahedron's two drawings on the conjugate representation have pentagrams"],
  ["G5", "Galois acts on the edge lengths: each ratio is exact in Q(θ₂) and its partners are measured in the twins"],
  ["G6", "Control: θ₂'s drawings have every polygon winding once"]];
CHECKS.forEach(([c, st]) => { const tr = h("tr", {}, $("checks").tBodies[0]); h("td", {}, tr, c); h("td", {}, tr, st);
  h("td", {class: "ok"}, tr, D.verdicts[c] ? "held" : "FAILED"); });

const th = $("theme"); th.addEventListener("click", () => { const r = document.documentElement, dark = r.dataset.theme === "dark" ||
  (!r.dataset.theme && matchMedia("(prefers-color-scheme: dark)").matches); r.dataset.theme = dark ? "light" : "dark";
  th.textContent = dark ? "Dark mode" : "Light mode"; dirty = true; });
window.addEventListener("resize", () => { dirty = true; });
build(); frame();
</script>
</body>
</html>
"""

if __name__ == "__main__":
    main()
