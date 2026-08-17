"""Build the informal paper: reads the project's result CSVs, emits self-contained HTML."""
import csv
import html
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"
OUT = ROOT / "docs" / "09-informal-paper.html"


def rows(name):
    with open(PROC / name, newline="") as fh:
        return list(csv.DictReader(fh))


def e(s):
    return html.escape(str(s))


NICE = {
    "O": "oxygen count", "ArRings": "aromatic rings", "nStereo": "stereocentres",
    "N": "nitrogen count", "Fsp3": "fraction sp³", "HetRings": "heterocyclic rings",
    "tPSA": "polar surface area", "LogP": "logP", "Rings": "rings",
    "MW": "molecular weight", "TC": "net charge", "RotB": "rotatable bonds",
    "HBD": "H-bond donors", "HBA": "H-bond acceptors",
}

# ---------------------------------------------------------------- svg helpers

def txt(x, y, s, cls="", anchor="start", extra=""):
    return (f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
            f'class="{cls}"{extra}>{e(s)}</text>')


def g1(v):
    """Round to one decimal place, dropping a trailing .0."""
    v = round(float(v), 1)
    return f"{v:.0f}" if v == int(v) else f"{v:.1f}"


def line(x1, y1, x2, y2, cls):
    return f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" class="{cls}"/>'


NEGLIGIBLE = 0.147   # Romano et al. 2006 threshold for a negligible Cliff's delta


def mark(cx, cy, slot, cls, tip):
    """A data point whose SHAPE also encodes the series, so colour is never the
    only channel carrying group identity (scientific-visualization, accessibility)."""
    t = f"<title>{tip}</title>"
    if slot == 0:
        return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.4" class="{cls}">{t}</circle>'
    if slot == 1:
        return (f'<rect x="{cx - 4.7:.1f}" y="{cy - 4.7:.1f}" width="9.4" height="9.4" '
                f'rx="1.2" class="{cls}">{t}</rect>')
    pts = f"{cx:.1f},{cy - 5.9:.1f} {cx + 5.4:.1f},{cy + 4.0:.1f} {cx - 5.4:.1f},{cy + 4.0:.1f}"
    return f'<polygon points="{pts}" class="{cls}">{t}</polygon>'


def equivalence():
    """How many of the 14 intervals fall entirely inside the negligible band.

    A confidence interval lying wholly within +/-0.147 is a positive statement that
    the difference is too small to matter -- unlike a non-significant p-value, which
    says nothing.  Using the 95% interval is stricter than the usual two-one-sided-
    tests convention, which reads equivalence off a 90% interval.
    """
    d = rows("core_comparison.csv")
    out = []
    for key, label in (("naive", "vs approved drugs"),
                       ("fair", "vs same-screen non-binders"),
                       ("matched", "vs matched decoys")):
        sub = [r for r in d if r["control"].startswith(key)]
        inside = [r for r in sub
                  if max(abs(float(r["ci_lo"])), abs(float(r["ci_hi"]))) < NEGLIGIBLE]
        worst = max(max(abs(float(r["ci_lo"])), abs(float(r["ci_hi"]))) for r in sub)
        out.append({"key": key, "label": label, "inside": len(inside),
                    "total": len(sub), "worst": worst})
    return out


# ---------------------------------------------------------------- figure 1

def fig_collapse():
    d = rows("degradation.csv")
    W, rowH, top = 860, 26.0, 58.0
    H = top + len(d) * rowH + 44
    x0, x1, xmax = 178.0, 726.0, 0.45
    sx = lambda v: x0 + abs(v) / xmax * (x1 - x0)

    s = [f'<svg viewBox="0 0 {W} {H:.0f}" role="img" class="chart" '
         f'aria-label="Effect size for 14 molecular properties under three control groups">']
    s.append(f'<title>Effect sizes shrink toward zero as the control group is made fairer</title>')

    # gridlines + x axis
    for v in (0, 0.1, 0.2, 0.3, 0.4):
        gx = sx(v)
        s.append(line(gx, top - 8, gx, top + len(d) * rowH, "grid"))
        s.append(txt(gx, top + len(d) * rowH + 20, f"{v:.1f}", "tick", "middle"))
    s.append(txt((x0 + x1) / 2, top + len(d) * rowH + 38, "effect size  |Cliff’s delta|", "axis-title", "middle"))

    # negligible threshold
    tx = sx(0.147)
    s.append(line(tx, top - 22, tx, top + len(d) * rowH, "threshold"))
    s.append(txt(tx - 8, top - 26, "too small to matter", "note", "end"))
    s.append(txt(tx + 8, top - 26, "big enough to matter", "note", "start"))
    s.append(txt(W - 8, top - 26, "shrinkage", "colhead", "end"))

    for i, r in enumerate(d):
        y = top + i * rowH + rowH / 2
        vals = [float(r["naive"]), float(r["fair"]), float(r["matched"])]
        s.append(txt(x0 - 16, y + 4, NICE.get(r["descriptor"], r["descriptor"]), "rowlab", "end"))
        s.append(line(sx(min(abs(v) for v in vals)), y, sx(max(abs(v) for v in vals)), y, "connector"))
        for k, v in enumerate(vals):
            lbl = ["vs approved drugs", "vs same-screen non-binders", "vs matched decoys"][k]
            s.append(mark(sx(v), y, k, f"dot s{k+1}",
                          f'{e(NICE.get(r["descriptor"], r["descriptor"]))}, {e(lbl)}: '
                          f'{abs(v):.3f}'))
        s.append(txt(W - 8, y + 4, f"−{float(r['drop_naive_to_matched']):.0f}%", "valcol", "end"))

    s.append("</svg>")
    return "".join(s)


# ---------------------------------------------------------------- figure 2

def fig_decomposition():
    W, H = 860, 132
    x0, x1 = 8.0, 852.0
    span = x1 - x0
    a = 0.69
    s = [f'<svg viewBox="0 0 {W} {H}" role="img" class="chart" '
         f'aria-label="69 percent of the shrinkage comes from the fair control, 31 percent from property matching">']
    s.append(f'<rect x="{x0}" y="44" width="{span * a - 2:.1f}" height="34" rx="4" class="fill-s2"/>')
    s.append(f'<rect x="{x0 + span * a:.1f}" y="44" width="{span * (1 - a):.1f}" height="34" rx="4" class="fill-s3"/>')
    s.append(txt(x0, 30, "69%  —  using non-binders from the same screen", "seglab", "start"))
    s.append(txt(x1, 30, "31%  —  property matching", "seglab", "end"))
    s.append(txt(x0, 102, "Simply changing who the binders are compared against", "segsub", "start"))
    s.append(txt(x1, 102, "Fine-tuning that comparison", "segsub", "end"))
    s.append("</svg>")
    return s and "".join(s)


def fig_equivalence():
    d = equivalence()
    W, rowH, top = 860, 46.0, 52.0
    H = top + len(d) * rowH + 46
    x0, x1 = 300.0, 640.0
    sx = lambda v: x0 + v / 14 * (x1 - x0)

    s = [f'<svg viewBox="0 0 {W} {H:.0f}" role="img" class="chart" '
         f'aria-label="Number of the 14 confidence intervals lying entirely inside the '
         f'negligible band, for each control group">']
    for v in (0, 7, 14):
        gx = sx(v)
        s.append(line(gx, top - 6, gx, top + len(d) * rowH - 8, "grid"))
        s.append(txt(gx, top + len(d) * rowH + 14, f"{v}", "tick", "middle"))
    s.append(txt((x0 + x1) / 2, top + len(d) * rowH + 34,
                 "properties out of 14 whose whole interval sits below the threshold",
                 "axis-title", "middle"))

    for i, r in enumerate(d):
        y = top + i * rowH
        s.append(txt(x0 - 20, y + 24, r["label"], "rowlab", "end"))
        s.append(f'<rect x="{x0}" y="{y + 10:.1f}" width="{x1 - x0:.1f}" height="22" rx="4" '
                 f'class="fill-track"/>')
        s.append(f'<rect x="{x0}" y="{y + 10:.1f}" width="{max(sx(r["inside"]) - x0, 2):.1f}" '
                 f'height="22" rx="4" class="fill-s{i+1}">'
                 f'<title>{e(r["label"])}: {r["inside"]} of {r["total"]} intervals inside '
                 f'the negligible band</title></rect>')
        s.append(txt(sx(r["inside"]) + 12, y + 26, f'{r["inside"]} of {r["total"]}',
                     "barval", "start"))
        s.append(txt(W - 8, y + 26, f'widest bound {r["worst"]:.3f}', "rangecol", "end"))
    s.append("</svg>")
    return "".join(s)


# ---------------------------------------------------------------- figure 3

def fig_coverage():
    d = sorted(rows("coverage_by_property.csv"),
               key=lambda r: -float(r["frac_rbind_outside"]))
    W, rowH, top = 860, 34.0, 40.0
    H = top + len(d) * rowH + 44
    x0, x1, xmax = 178.0, 700.0, 0.8
    sx = lambda v: x0 + v / xmax * (x1 - x0)

    s = [f'<svg viewBox="0 0 {W} {H:.0f}" role="img" class="chart" '
         f'aria-label="Share of R-BIND compounds falling outside the screening library range, by property">']
    for v in (0, 0.2, 0.4, 0.6, 0.8):
        gx = sx(v)
        s.append(line(gx, top - 6, gx, top + len(d) * rowH, "grid"))
        s.append(txt(gx, top + len(d) * rowH + 20, f"{v * 100:.0f}%", "tick", "middle"))
    s.append(txt((x0 + x1) / 2, top + len(d) * rowH + 38,
                 "share of R-BIND compounds with no counterpart in the library", "axis-title", "middle"))
    s.append(txt(W - 8, top - 12, "library covers", "colhead", "end"))

    for i, r in enumerate(d):
        y = top + i * rowH
        f = float(r["frac_rbind_outside"])
        s.append(txt(x0 - 16, y + 21, NICE.get(r["property"], r["property"]), "rowlab", "end"))
        s.append(f'<rect x="{x0}" y="{y + 8:.1f}" width="{max(sx(f) - x0, 2):.1f}" height="20" rx="4" '
                 f'class="{"fill-flag" if f > 0.5 else "fill-seq"}">'
                 f'<title>{e(NICE.get(r["property"], r["property"]))}: {f * 100:.0f}% outside</title></rect>')
        s.append(txt(sx(f) + 10, y + 22, f"{f * 100:.0f}%", "barval", "start"))
        s.append(txt(W - 8, y + 22,
                     f"{g1(r['pool_p1'])} to {g1(r['pool_p99'])}", "rangecol", "end"))
    s.append("</svg>")
    return "".join(s)


# ---------------------------------------------------------------- figure 4

def fig_star():
    d = rows("star_rules.csv")
    groups = [("vs approved drugs (naive)", "Against approved drugs — the published-style comparison"),
              ("vs matched decoys", "Against matched decoys — the fair comparison")]
    W, rowH, top = 860, 30.0, 54.0
    n = len(d) + 2
    H = top + n * rowH + 44
    x0, x1, lo, hi = 300.0, 740.0, 0.90, 1.26
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)

    s = [f'<svg viewBox="0 0 {W} {H:.0f}" role="img" class="chart" '
         f'aria-label="Enrichment factor with confidence intervals for the STaR rules and Lipinski baseline">']
    for v in (0.9, 1.0, 1.1, 1.2):
        gx = sx(v)
        s.append(line(gx, top - 6, gx, top + n * rowH - 10, "grid"))
        s.append(txt(gx, top + n * rowH + 8, f"{v:.1f}×", "tick", "middle"))
    s.append(line(sx(1.0), top - 22, sx(1.0), top + n * rowH - 10, "threshold"))
    s.append(txt(sx(1.0), top - 28, "no better than picking at random", "note", "middle"))
    s.append(txt((x0 + x1) / 2, top + n * rowH + 26,
                 "enrichment — how much more often the rule picks a real RNA binder", "axis-title", "middle"))

    i = 0
    for key, heading in groups:
        s.append(txt(8, top + i * rowH + 20, heading, "grouphead", "start"))
        i += 1
        for r in [x for x in d if x["comparison"] == key]:
            y = top + i * rowH + 14
            ef, cl, ch = float(r["EF"]), float(r["ci_lo"]), float(r["ci_hi"])
            base = r["rule"] == "random baseline"
            s.append(txt(x0 - 20, y + 4, r["rule"], "rowlab" + (" muted" if base else ""), "end"))
            s.append(line(sx(cl), y, sx(ch), y, "ci" + (" ci-muted" if base else "")))
            for cap in (cl, ch):
                s.append(line(sx(cap), y - 5, sx(cap), y + 5, "ci" + (" ci-muted" if base else "")))
            s.append(f'<circle cx="{sx(ef):.1f}" cy="{y:.1f}" r="5.5" '
                     f'class="dot {"dot-muted" if base else "dot-accent"}">'
                     f'<title>{e(r["rule"])}: {ef:.3f}× (95% CI {cl:.3f}–{ch:.3f})</title></circle>')
            s.append(txt(W - 8, y + 4, f"{ef:.2f}×",
                         "valcol" + (" muted" if base else ""), "end"))
            i += 1
    s.append("</svg>")
    return "".join(s)


# ---------------------------------------------------------------- figure 5

def fig_stratified():
    d = [r for r in rows("stratified.csv") if r["descriptor"] == "O"]
    d = sorted(d, key=lambda r: float(r["delta"]))
    W, rowH, top = 860, 34.0, 52.0
    H = top + len(d) * rowH + 46
    x0, x1, lo, hi = 240.0, 700.0, -0.32, 0.06
    sx = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)

    s = [f'<svg viewBox="0 0 {W} {H:.0f}" role="img" class="chart" '
         f'aria-label="Oxygen-count effect size by RNA structural class, with confidence intervals">']
    for v in (-0.3, -0.2, -0.1, 0.0):
        gx = sx(v)
        s.append(line(gx, top - 6, gx, top + len(d) * rowH, "grid"))
        s.append(txt(gx, top + len(d) * rowH + 20, f"{v:g}", "tick", "middle"))
    s.append(line(sx(0.0), top - 20, sx(0.0), top + len(d) * rowH, "threshold"))
    s.append(txt(sx(-0.147), top - 26, "← big enough to matter", "note", "middle"))
    s.append(line(sx(-0.147), top - 12, sx(-0.147), top + len(d) * rowH, "grid-dash"))
    s.append(txt((x0 + x1) / 2, top + len(d) * rowH + 38,
                 "effect size for oxygen count (Cliff’s delta)", "axis-title", "middle"))

    for i, r in enumerate(d):
        y = top + i * rowH + 16
        dv, cl, ch = float(r["delta"]), float(r["ci_lo"]), float(r["ci_hi"])
        weak = float(r["p_adj"]) > 0.05 or abs(dv) < 0.147
        s.append(txt(x0 - 20, y + 4, r["class"], "rowlab" + (" muted" if weak else ""), "end"))
        s.append(line(sx(cl), y, sx(ch), y, "ci" + (" ci-muted" if weak else "")))
        for cap in (cl, ch):
            s.append(line(sx(cap), y - 5, sx(cap), y + 5, "ci" + (" ci-muted" if weak else "")))
        s.append(f'<circle cx="{sx(dv):.1f}" cy="{y:.1f}" r="5.5" '
                 f'class="dot {"dot-muted" if weak else "dot-accent"}">'
                 f'<title>{e(r["class"])}: delta {dv:.3f} (95% CI {cl:.3f} to {ch:.3f})</title></circle>')
        s.append(txt(W - 8, y + 4, f"n = {int(r['n_binders']):,}", "valcol muted", "end"))
    s.append("</svg>")
    return "".join(s)


# ---------------------------------------------------------------- diagram

def diagram_controls():
    return '''<svg viewBox="0 0 860 336" role="img" class="chart"
  aria-label="Diagram of the three control groups: approved drugs, same-screen non-binders, and matched decoys">
  <defs>
    <marker id="ah" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="6" markerHeight="6"
            orient="auto-start-reverse">
      <path d="M 0 0 L 8 4 L 0 8 z" class="dg-head"/>
    </marker>
  </defs>

  <rect x="8" y="60" width="290" height="244" rx="8" class="dg-box"/>
  <text x="26" y="88" class="dg-h">Somewhere else entirely</text>
  <rect x="26" y="106" width="254" height="94" rx="6" class="dg-inner"/>
  <text x="42" y="134" class="dg-t">Approved drugs</text>
  <text x="42" y="156" class="dg-s">3,417 molecules, ChEMBL</text>
  <text x="42" y="174" class="dg-s">Different chemists,</text>
  <text x="42" y="190" class="dg-s">decades and purposes</text>
  <text x="26" y="232" class="dg-lab s1-ink">CONTROL 1 &#183; NAIVE</text>
  <text x="26" y="256" class="dg-s">What both published</text>
  <text x="26" y="274" class="dg-s">studies used.</text>

  <rect x="330" y="16" width="522" height="304" rx="8" class="dg-box dg-box-hi"/>
  <text x="350" y="44" class="dg-h">One screening experiment &#8212; ROBIN</text>
  <text x="350" y="64" class="dg-s">24,473 compounds, all tested the same day, the same way</text>

  <rect x="350" y="82" width="212" height="74" rx="6" class="dg-inner dg-inner-bind"/>
  <text x="366" y="110" class="dg-t">RNA binders</text>
  <text x="366" y="133" class="dg-s">1,985 compounds</text>

  <rect x="604" y="82" width="228" height="74" rx="6" class="dg-inner"/>
  <text x="620" y="110" class="dg-t">Bound nothing</text>
  <text x="620" y="133" class="dg-s">22,287 compounds</text>

  <text x="604" y="192" class="dg-lab s2-ink">CONTROL 2 &#183; FAIR</text>
  <text x="604" y="214" class="dg-s">Everyone else in the</text>
  <text x="604" y="232" class="dg-s">same experiment.</text>

  <rect x="604" y="248" width="228" height="58" rx="6" class="dg-inner dg-inner-decoy"/>
  <text x="620" y="272" class="dg-lab s3-ink">CONTROL 3 &#183; MATCHED</text>
  <text x="620" y="293" class="dg-s">Matched on size and charge</text>

  <path d="M 350 119 L 300 119" class="dg-arrow" marker-end="url(#ah)"/>
  <path d="M 562 119 L 598 119" class="dg-arrow" marker-end="url(#ah)"/>
  <path d="M 718 156 L 718 176" class="dg-arrow" marker-end="url(#ah)"/>
  <path d="M 718 240 L 718 244" class="dg-arrow" marker-end="url(#ah)"/>
</svg>'''


# ---------------------------------------------------------------- tables

def table_collapse():
    d = rows("degradation.csv")
    r = ['<table><thead><tr><th>Property</th><th class="n">vs approved drugs</th>'
         '<th class="n">vs same-screen non-binders</th><th class="n">vs matched decoys</th>'
         '<th class="n">shrinkage</th></tr></thead><tbody>']
    for x in d:
        r.append(f'<tr><td>{e(NICE.get(x["descriptor"], x["descriptor"]))}</td>'
                 f'<td class="n">{float(x["naive"]):+.3f}</td>'
                 f'<td class="n">{float(x["fair"]):+.3f}</td>'
                 f'<td class="n">{float(x["matched"]):+.3f}</td>'
                 f'<td class="n">−{float(x["drop_naive_to_matched"]):.0f}%</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_star():
    d = rows("star_rules.csv")
    r = ['<table><thead><tr><th>Comparison</th><th>Rule</th><th class="n">compounds picked</th>'
         '<th class="n">enrichment</th><th class="n">95% CI</th></tr></thead><tbody>']
    for x in d:
        r.append(f'<tr><td>{e(x["comparison"])}</td><td>{e(x["rule"])}</td>'
                 f'<td class="n">{int(x["n_selected"]):,}</td>'
                 f'<td class="n">{float(x["EF"]):.3f}×</td>'
                 f'<td class="n">{float(x["ci_lo"]):.3f}–{float(x["ci_hi"]):.3f}</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_ml():
    """AUROC for every feature set and model under each control group."""
    d = [x for x in rows("ml_performance.csv") if x["split"] == "scaffold"]
    order = ["naive", "fair", "matched"]
    by = {}
    for x in d:
        by.setdefault((x["features"], x["model"]), {})[x["task"]] = x
    r = ['<table><thead><tr><th>Features</th><th>Model</th>'
         '<th class="n">vs drugs</th><th class="n">vs same screen</th>'
         '<th class="n">vs matched</th><th class="n">shrinkage</th>'
         '</tr></thead><tbody>']
    rowsout = []
    for (feat, model), t in by.items():
        if not all(k in t for k in order):
            continue
        a = [float(t[k]["auroc"]) for k in order]
        drop = (a[0] - a[2]) / (a[0] - 0.5) * 100
        rowsout.append((a[0], feat, model, a, drop))
    for _, feat, model, a, drop in sorted(rowsout, reverse=True):
        r.append(f'<tr><td>{e(feat)}</td><td>{e(model)}</td>'
                 + "".join(f'<td class="n">{v:.3f}</td>' for v in a)
                 + f'<td class="n">−{drop:.0f}%</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_rules_vs_models():
    """A binary rule's AUROC is its balanced accuracy, so both fit one column."""
    d = rows("ml_rules_vs_models.csv")
    label = {"naive": "vs approved drugs", "matched": "vs matched decoys"}
    names, seen = [], set()
    for x in d:
        n = x["classifier"] if x["kind"] == "rule" else "best learned model"
        if n not in seen:
            seen.add(n)
            names.append(n)
    got = {}
    for x in d:
        n = x["classifier"] if x["kind"] == "rule" else "best learned model"
        got[(n, x["task"])] = float(x["auroc_or_balacc"])
    r = ['<table><thead><tr><th>Classifier</th>'
         + "".join(f'<th class="n">{e(v)}</th>' for v in label.values())
         + '</tr></thead><tbody>']
    for n in names:
        cells = "".join(
            f'<td class="n">{got[(n, k)]:.3f}</td>' if (n, k) in got
            else '<td class="n">&#8212;</td>' for k in label)
        strong = n == "best learned model"
        shown = e(n).replace("&gt;=", "&#8805;")
        r.append(f'<tr><td>{"<b>" if strong else ""}{shown}{"</b>" if strong else ""}</td>'
                 f'{cells}</tr>')
    r.append("</tbody></table>")
    return "".join(r)


def fig_ml_collapse():
    """Slope chart: AUROC across the three control groups, one line per model."""
    d = [x for x in rows("ml_performance.csv") if x["split"] == "scaffold"]
    order = ["naive", "fair", "matched"]
    by = {}
    for x in d:
        by.setdefault((x["features"], x["model"]), {})[x["task"]] = x
    series = []
    for (feat, model), t in by.items():
        if all(k in t for k in order):
            series.append((feat, model, [float(t[k]["auroc"]) for k in order]))
    series.sort(key=lambda s: -s[2][2])

    W, H = 760, 400
    x0, x1, top, bot = 130, 520, 40, 320
    lo, hi = 0.5, 1.0

    def sy(v):
        return bot - (v - lo) / (hi - lo) * (bot - top)

    def sx(i):
        return x0 + i * (x1 - x0) / 2

    s = [f'<svg viewBox="0 0 {W} {H}" role="img" '
         f'aria-label="AUROC falls from 0.95 against approved drugs to 0.63 '
         f'against property-matched decoys">']
    s.append("<title>A learned classifier collapses as the control group is made "
             "fairer</title>")
    for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        s.append(line(x0 - 8, sy(v), x1, sy(v), "grid"))
        s.append(txt(x0 - 16, sy(v) + 4, f"{v:.1f}", "tick", "end"))
    s.append(txt(x0 + 6, sy(0.5) - 9, "chance", "note", "start"))
    for i, lab in enumerate(["approved drugs", "same-screen", "matched decoys"]):
        s.append(txt(sx(i), bot + 26, lab, "tick", "middle"))
    s.append(txt((x0 + x1) / 2, bot + 50, "control group", "axis-title", "middle"))

    # Colour carries the feature set and shape carries the model, so neither
    # encoding depends on the other and neither depends on colour alone.
    hue = {f: f"s{i + 1}" for i, f in enumerate(
        dict.fromkeys(f for f, _, _ in sorted(series, key=lambda s: s[0])))}
    shape = {"logistic regression": 0, "gradient boosting": 1}

    placed = []
    for feat, model, a in series:
        pts = " ".join(f"{sx(i):.1f},{sy(v):.1f}" for i, v in enumerate(a))
        cls = hue[feat]
        s.append(f'<polyline points="{pts}" class="ml-line {cls}"/>')
        for i, v in enumerate(a):
            s.append(mark(sx(i), sy(v), shape.get(model, 2), f"dot {cls}",
                          f"{feat}, {model}: {v:.3f}"))
        y = sy(a[2])
        while any(abs(y - p) < 15 for p in placed):
            y += 15
        placed.append(y)
        s.append(line(x1 + 6, sy(a[2]), x1 + 16, y, "leader"))
        s.append(txt(x1 + 22, y + 4,
                     f"{feat}, {model.split()[0]}", f"serlab {cls}"))
    s.append("</svg>")
    return "".join(s)


def table_coverage():
    d = rows("coverage_by_property.csv")
    r = ['<table><thead><tr><th>Property</th><th class="n">R-BIND range (5–95%)</th>'
         '<th class="n">library range (1–99%)</th><th class="n">R-BIND outside</th>'
         '</tr></thead><tbody>']
    for x in d:
        r.append(f'<tr><td>{e(NICE.get(x["property"], x["property"]))}</td>'
                 f'<td class="n">{g1(x["rbind_p5"])} to {g1(x["rbind_p95"])}</td>'
                 f'<td class="n">{g1(x["pool_p1"])} to {g1(x["pool_p99"])}</td>'
                 f'<td class="n">{float(x["frac_rbind_outside"]) * 100:.0f}%</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_strat():
    d = sorted([r for r in rows("stratified.csv") if r["descriptor"] == "O"],
               key=lambda r: float(r["delta"]))
    r = ['<table><thead><tr><th>RNA structural class</th><th class="n">binders</th>'
         '<th class="n">effect size</th><th class="n">95% CI</th><th class="n">corrected p</th>'
         '</tr></thead><tbody>']
    for x in d:
        r.append(f'<tr><td>{e(x["class"])}</td><td class="n">{int(x["n_binders"]):,}</td>'
                 f'<td class="n">{float(x["delta"]):+.3f}</td>'
                 f'<td class="n">{float(x["ci_lo"]):+.3f} to {float(x["ci_hi"]):+.3f}</td>'
                 f'<td class="n">{float(x["p_adj"]):.2g}</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_curation():
    d = rows("curation_log.csv")
    sets = ["ROBIN screening library", "R-BIND curated binders"]
    keys = [("rows read", "rows read"),
            ("salt or mixture — kept largest fragment", "salt or mixture reduced to parent"),
            ("charge neutralised", "charge neutralised"),
            ("shifted to canonical tautomer", "redrawn to one standard form"),
            ("SMILES will not parse", "dropped — unreadable structure"),
            ("duplicate structure (same InChIKey)", "dropped — duplicate"),
            ("unique compounds kept", "unique compounds kept")]
    look = {(x["dataset"], x["detail"]): int(x["count"]) for x in d}
    r = ['<table><thead><tr><th>Step</th><th class="n">ROBIN</th><th class="n">R-BIND</th>'
         '</tr></thead><tbody>']
    for detail, label in keys:
        vals = [look.get((s, detail), 0) for s in sets]
        strong = ' class="row-strong"' if detail == "unique compounds kept" else ""
        r.append(f'<tr{strong}><td>{e(label)}</td>'
                 f'<td class="n">{vals[0]:,}</td><td class="n">{vals[1]:,}</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_provenance():
    """Every result in the paper, bound to the script and file it came from."""
    items = [
        ("4.1 Replication gate", "src/replication_gate.py", "replication_gate.csv"),
        ("4.2 Main comparison, 14 properties", "src/core_comparison.py",
         "core_comparison.csv, degradation.csv"),
        ("4.3 Equivalence bounds", "src/core_comparison.py", "core_comparison.csv"),
        ("4.4 Promiscuity control", "src/promiscuity.py", "promiscuity.csv"),
        ("4.5 Stratified by RNA shape", "src/stratified.py", "stratified.csv"),
        ("4.6 R-BIND matching and coverage", "src/rbind_matched.py, src/coverage.py",
         "rbind_matched.csv, rbind_matching_quality.csv, coverage_nn.csv, "
         "coverage_by_property.csv"),
        ("4.7 STaR rule evaluation", "src/star_rules.py", "star_rules.csv"),
        ("Curation losses", "src/curate.py", "curation_log.csv"),
        ("Control-group construction", "src/matched_controls.py",
         "comparison_groups.parquet, matching_quality.csv"),
    ]
    r = ['<table><thead><tr><th>Result</th><th>Produced by</th>'
         '<th>Read from data/processed/</th></tr></thead><tbody>']
    for what, script, out in items:
        r.append(f'<tr><td>{e(what)}</td><td><code>{e(script)}</code></td>'
                 f'<td><code>{e(out)}</code></td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


def table_replication():
    d = rows("replication_gate.csv")
    r = ['<table><thead><tr><th>Property</th><th class="n">published R-BIND</th>'
         '<th class="n">recomputed here</th><th class="n">difference</th><th>verdict</th>'
         '</tr></thead><tbody>']
    for x in d:
        ok = x["passes"] == "True"
        r.append(f'<tr><td>{e(NICE.get(x["descriptor"], x["descriptor"]))}</td>'
                 f'<td class="n">{float(x["pub_RBIND"]):g}</td>'
                 f'<td class="n">{float(x["obs_RBIND"]):.3g}</td>'
                 f'<td class="n">{float(x["rbind_dev"]):.1f}%</td>'
                 f'<td>{"matches" if ok else "<b>does not match</b>"}</td></tr>')
    r.append("</tbody></table>")
    return "".join(r)


# ---------------------------------------------------------------- css

CSS = """
:root{
  color-scheme: light;
  --paper:#f4f6f5; --card:#ffffff; --ink:#101614; --ink2:#4a5652; --ink3:#7c8884;
  --rule:#dbe1de; --rule-soft:#e9edeb; --accent:#0b5f57; --accent-soft:#e4efec;
  --flag:#a8402c; --flag-soft:#f6e8e4;
  --s1:#2a78d6; --s2:#eb6834; --s3:#1baf7a;
  --grid:#e4e9e6; --axis:#c7cfcb; --seq:#256abf;
  --serif:"Iowan Old Style","Palatino Linotype",Palatino,"Book Antiqua",Georgia,"Times New Roman",serif;
  --mono:ui-monospace,"SF Mono",SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace;
}
@media (prefers-color-scheme: dark){
  :root:not([data-theme="light"]){
    color-scheme: dark;
    --paper:#0e1211; --card:#161b19; --ink:#eef2f0; --ink2:#a6b3ae; --ink3:#7c8884;
    --rule:#262d2b; --rule-soft:#1c2220; --accent:#4fbfa8; --accent-soft:#142a26;
    --flag:#e08a72; --flag-soft:#2a1a15;
    --s1:#3987e5; --s2:#d95926; --s3:#199e70;
    --grid:#272e2b; --axis:#3a4340; --seq:#3987e5;
  }
}
:root[data-theme="dark"]{
  color-scheme: dark;
  --paper:#0e1211; --card:#161b19; --ink:#eef2f0; --ink2:#a6b3ae; --ink3:#7c8884;
  --rule:#262d2b; --rule-soft:#1c2220; --accent:#4fbfa8; --accent-soft:#142a26;
  --flag:#e08a72; --flag-soft:#2a1a15;
  --s1:#3987e5; --s2:#d95926; --s3:#199e70;
  --grid:#272e2b; --axis:#3a4340; --seq:#3987e5;
}

*{box-sizing:border-box}
body{
  margin:0; background:var(--paper); color:var(--ink);
  font-family:var(--serif); font-size:17.5px; line-height:1.62;
  -webkit-font-smoothing:antialiased;
}
.wrap{max-width:1180px; margin:0 auto; padding:0 32px 96px}

/* ---- masthead ---- */
header.mast{
  display:grid; grid-template-columns:186px minmax(0,1fr); gap:40px;
  padding:72px 0 34px; border-bottom:2px solid var(--ink);
}
.mast .rail{grid-column:1}
.mast .body{grid-column:2; max-width:44rem}
.eyebrow{
  font-family:var(--mono); font-size:11px; letter-spacing:.14em; text-transform:uppercase;
  color:var(--accent); margin:0 0 14px;
}
h1{
  font-size:clamp(2.1rem,4.4vw,3.05rem); line-height:1.08; margin:0 0 18px;
  font-weight:600; letter-spacing:-.015em; text-wrap:balance;
}
.standfirst{font-size:1.24rem; line-height:1.5; color:var(--ink2); margin:0 0 26px; text-wrap:pretty}
.byline{font-family:var(--mono); font-size:12px; line-height:1.9; color:var(--ink3); letter-spacing:.02em}
.byline b{color:var(--ink); font-weight:500}
.stamp{
  display:inline-block; font-family:var(--mono); font-size:10.5px; letter-spacing:.12em;
  text-transform:uppercase; padding:5px 9px; border:1px solid var(--rule);
  border-radius:3px; color:var(--ink3); background:var(--card);
}

/* ---- body grid ---- */
article{display:grid; grid-template-columns:186px minmax(0,1fr); gap:0 40px}
article > *{grid-column:2; max-width:44rem}
article > .full{grid-column:1 / -1; max-width:none}
.rail{grid-column:1; max-width:none}

section{padding-top:52px}
h2{
  font-size:1.62rem; font-weight:600; line-height:1.2; letter-spacing:-.01em;
  margin:0 0 6px; text-wrap:balance; break-after:avoid;
}
h3{
  font-size:1.16rem; font-weight:600; margin:36px 0 4px; line-height:1.3;
  text-wrap:balance; break-after:avoid;
}
h2 + p, h3 + p{margin-top:10px}
p{margin:0 0 17px; text-wrap:pretty}
a{color:var(--accent); text-underline-offset:2.5px; text-decoration-thickness:1px}
b,strong{font-weight:600}
em{font-style:italic}

.secno{
  grid-column:1; font-family:var(--mono); font-size:11px; letter-spacing:.14em;
  text-transform:uppercase; color:var(--ink3); padding-top:56px; text-align:right;
  padding-right:2px; max-width:none;
}
.secno span{display:block; color:var(--accent); font-size:22px; letter-spacing:0; line-height:1}

/* ---- rail notes ---- */
.railnote{
  grid-column:1; font-family:var(--mono); font-size:11.5px; line-height:1.65;
  color:var(--ink3); text-align:right; padding:6px 2px 22px; max-width:none;
  border-right:1px solid var(--rule); padding-right:14px; margin-right:-2px;
}
.railnote b{display:block; color:var(--ink2); font-weight:500; letter-spacing:.02em}

/* ---- abstract ---- */
.abstract{
  background:var(--card); border:1px solid var(--rule); border-radius:6px;
  padding:26px 30px; margin-top:36px;
}
.abstract p:last-child{margin-bottom:0}
.abstract .eyebrow{margin-bottom:10px}

/* ---- callout ---- */
.callout{
  border-left:3px solid var(--flag); background:var(--flag-soft);
  padding:18px 22px; border-radius:0 5px 5px 0; margin:26px 0;
}
.callout p:last-child{margin-bottom:0}
.callout .eyebrow{color:var(--flag)}

.keypoint{
  border-left:3px solid var(--accent); background:var(--accent-soft);
  padding:18px 22px; border-radius:0 5px 5px 0; margin:26px 0;
}
.keypoint p:last-child{margin-bottom:0}
.keypoint .eyebrow{color:var(--accent)}

/* ---- stats ---- */
.stats{
  display:grid; grid-template-columns:repeat(auto-fit,minmax(168px,1fr));
  gap:1px; background:var(--rule); border:1px solid var(--rule);
  border-radius:6px; overflow:hidden; margin:30px 0;
}
.stat{background:var(--card); padding:18px 20px}
.stat .v{font-size:1.9rem; line-height:1.05; font-weight:600; letter-spacing:-.02em; display:block}
.stat .k{
  font-family:var(--mono); font-size:10.5px; letter-spacing:.1em; text-transform:uppercase;
  color:var(--ink3); display:block; margin-top:8px; line-height:1.55;
}

/* ---- figures ---- */
figure{
  margin:38px 0; background:var(--card); border:1px solid var(--rule);
  border-radius:6px; padding:24px 26px 20px; break-inside:avoid;
}
figure .figlab{
  font-family:var(--mono); font-size:10.5px; letter-spacing:.13em; text-transform:uppercase;
  color:var(--accent); margin-bottom:7px;
}
figure .figtitle{font-size:1.14rem; font-weight:600; line-height:1.3; margin:0 0 4px; text-wrap:balance}
figure figcaption{font-size:.92rem; line-height:1.55; color:var(--ink2); margin-top:16px}
.chart-scroll{overflow-x:auto; margin:20px -4px 0; padding:0 4px}
.chart{display:block; width:100%; min-width:600px; height:auto; overflow:visible}

.legend{display:flex; flex-wrap:wrap; gap:8px 22px; margin-top:14px; align-items:center}
.legend span{
  display:inline-flex; align-items:center; gap:8px;
  font-family:var(--mono); font-size:11.5px; color:var(--ink2); letter-spacing:.01em;
}
.legend i{width:11px; height:11px; border-radius:50%; display:inline-block; flex:none}

/* ---- svg classes ---- */
.chart text{font-family:var(--mono); fill:var(--ink3)}
.rowlab{font-family:var(--serif); font-size:14.5px; fill:var(--ink)}
.rowlab.muted{fill:var(--ink3)}
.tick{font-size:11px; fill:var(--ink3)}
.axis-title{font-size:11px; fill:var(--ink3); letter-spacing:.05em}
.note{font-size:10.5px; fill:var(--ink3); letter-spacing:.06em; text-transform:uppercase}
.colhead{font-size:10px; fill:var(--ink3); letter-spacing:.13em; text-transform:uppercase}
.valcol{font-size:12px; fill:var(--ink2)}
.valcol.muted{fill:var(--ink3)}
.rangecol{font-size:11px; fill:var(--ink3)}
.barval{font-size:12px; fill:var(--ink2)}
.grouphead{font-size:10.5px; fill:var(--ink2); letter-spacing:.1em; text-transform:uppercase}
.seglab{font-family:var(--serif); font-size:14px; fill:var(--ink); font-weight:600}
.segsub{font-family:var(--serif); font-size:13px; fill:var(--ink3)}
.grid{stroke:var(--grid); stroke-width:1}
.grid-dash{stroke:var(--grid); stroke-width:1; stroke-dasharray:2 4}
.threshold{stroke:var(--axis); stroke-width:1.5}
.connector{stroke:var(--grid); stroke-width:3; stroke-linecap:round}
.dot{stroke:var(--card); stroke-width:2}
.s1{fill:var(--s1)} .s2{fill:var(--s2)} .s3{fill:var(--s3)}
.dot-accent{fill:var(--accent)} .dot-muted{fill:var(--ink3)}
.ci{stroke:var(--accent); stroke-width:2; stroke-linecap:round}
.ci-muted{stroke:var(--ink3)}
.leader{stroke:var(--grid); stroke-width:1; stroke-linecap:round}
.ml-line{fill:none; stroke-width:2.4; stroke-linejoin:round; stroke-linecap:round}
.ml-line.s1{stroke:var(--s1)} .ml-line.s2{stroke:var(--s2)} .ml-line.s3{stroke:var(--s3)}
.serlab{font-size:11.5px}
.serlab.s1{fill:var(--s1)} .serlab.s2{fill:var(--s2)} .serlab.s3{fill:var(--s3)}
.fill-s1{fill:var(--s1)} .fill-s2{fill:var(--s2)} .fill-s3{fill:var(--s3)}
.fill-seq{fill:var(--seq)} .fill-flag{fill:var(--flag)}
.fill-track{fill:var(--rule-soft)}
.legend i.sq{border-radius:2px}
.legend i.tri{
  width:0; height:0; border-radius:0; background:none !important;
  border-left:6px solid transparent; border-right:6px solid transparent;
}

/* diagram */
.dg-box{fill:none; stroke:var(--rule); stroke-width:1.5}
.dg-box-hi{stroke:var(--accent); stroke-dasharray:none}
.dg-inner{fill:var(--paper); stroke:var(--rule); stroke-width:1}
.dg-inner-bind{stroke:var(--ink); stroke-width:2}
.dg-inner-decoy{stroke:var(--s3); stroke-width:1.5}
.dg-h{font-family:var(--serif); font-size:15px; fill:var(--ink); font-weight:600}
.dg-t{font-family:var(--serif); font-size:14.5px; fill:var(--ink); font-weight:600}
.dg-s{font-family:var(--serif); font-size:12.5px; fill:var(--ink3)}
.dg-lab{font-size:10.5px; letter-spacing:.12em}
.s1-ink{fill:var(--s1)} .s2-ink{fill:var(--s2)} .s3-ink{fill:var(--s3)}
.dg-arrow{stroke:var(--axis); stroke-width:1.5; fill:none}
.dg-head{fill:var(--axis); stroke:none}

/* ---- tables ---- */
.tablewrap{overflow-x:auto; margin:22px 0}
table{border-collapse:collapse; width:100%; font-size:.9rem; min-width:440px}
th,td{
  text-align:left; padding:8px 14px 8px 0; border-bottom:1px solid var(--rule-soft);
  vertical-align:top;
}
th{
  font-family:var(--mono); font-size:10px; letter-spacing:.1em; text-transform:uppercase;
  color:var(--ink3); border-bottom:1px solid var(--rule); font-weight:400; padding-bottom:9px;
}
td.n,th.n{text-align:right; font-family:var(--mono); font-variant-numeric:tabular-nums; font-size:.84rem}
tr.row-strong td{font-weight:600; border-top:1px solid var(--rule)}

details{margin-top:16px; border-top:1px solid var(--rule-soft); padding-top:12px}
summary{
  font-family:var(--mono); font-size:11px; letter-spacing:.1em; text-transform:uppercase;
  color:var(--accent); cursor:pointer; list-style:none;
}
summary::-webkit-details-marker{display:none}
summary::before{content:"+ "; }
details[open] summary::before{content:"\\2212 ";}
summary:focus-visible{outline:2px solid var(--accent); outline-offset:3px; border-radius:2px}

code{
  font-family:var(--mono); font-size:.84em; background:var(--rule-soft);
  padding:1px 5px; border-radius:3px; overflow-wrap:anywhere;
}
td code{background:none; padding:0; font-size:.95em}

ul{margin:0 0 18px; padding-left:1.15em}
li{margin-bottom:9px}
li::marker{color:var(--ink3)}

.footer{
  grid-column:1 / -1; max-width:none; margin-top:72px; padding-top:22px;
  border-top:2px solid var(--ink); font-family:var(--mono); font-size:11.5px;
  color:var(--ink3); line-height:1.8;
}

/* ---- responsive ---- */
@media screen and (max-width:900px){
  body{font-size:16.5px}
  .wrap{padding:0 20px 64px}
  header.mast, article{grid-template-columns:minmax(0,1fr)}
  .mast .rail, .mast .body, article > *, article > .full, .rail{grid-column:1; max-width:none}
  .mast .rail{margin-bottom:22px}
  .secno{text-align:left; padding:44px 0 0}
  .secno span{display:inline; font-size:inherit; letter-spacing:.14em; color:var(--accent)}
  .railnote{
    text-align:left; border-right:none; border-left:2px solid var(--rule);
    padding:4px 0 4px 14px; margin:0 0 20px;
  }
  section{padding-top:8px}
  figure{padding:18px 16px 14px}
}

/* ---- print ---- */
@media print{
  :root{
    color-scheme:light;
    --paper:#ffffff; --card:#ffffff; --ink:#000000; --ink2:#333333; --ink3:#666666;
    --rule:#cccccc; --rule-soft:#e5e5e5; --grid:#dddddd; --axis:#999999;
  }
  @page{margin:15mm 15mm}
  body{font-size:10.4pt; line-height:1.52; background:#fff}
  .wrap{max-width:none; padding:0}
  header.mast{display:block; padding:0 0 16px; break-after:avoid}
  .mast .rail{margin-bottom:12px}
  .mast .body{max-width:none}
  article{display:block}
  article > *, article > .full{max-width:none}
  h1{font-size:25pt; margin-bottom:14px}
  .standfirst{font-size:12.2pt; max-width:34em; margin-bottom:18px}
  h2{font-size:15pt}
  h3{font-size:11.6pt; margin-top:24px}
  p, ul{max-width:37em}
  .abstract{margin-top:22px; padding:18px 22px; break-inside:avoid}
  .abstract p{max-width:none}
  .callout, .keypoint{margin:18px 0; padding:14px 18px; break-inside:avoid}
  .secno{
    display:block; text-align:left; padding:26px 0 0; margin-bottom:-6px;
    border-top:1px solid var(--rule); padding-top:10px;
  }
  .secno span{
    display:inline; font-size:inherit; letter-spacing:.14em;
    color:var(--accent); margin-right:10px;
  }
  .railnote{
    text-align:left; border-right:none; border-left:2px solid var(--rule);
    padding:3px 0 3px 12px; margin:0 0 14px; max-width:37em;
  }
  section{padding-top:10px; break-inside:auto}
  figure{break-inside:auto; border:1px solid #ccc; padding:13px 15px 9px; margin:22px 0}
  figure .figlab, figure .figtitle{break-after:avoid; break-inside:avoid}
  figure .legend{break-after:avoid; break-inside:avoid}
  figure figcaption{max-width:none; font-size:9pt; break-before:avoid}
  .chart{min-width:0}
  .chart-scroll{overflow:visible; margin-top:14px; break-inside:avoid}
  thead{break-after:avoid}
  tr{break-inside:avoid}
  .tablewrap{overflow:visible}
  table{min-width:0; font-size:8.4pt}
  td.n,th.n{font-size:8pt}
  th,td{padding:5px 10px 5px 0}
  .stats{break-inside:avoid; margin:20px 0}
  .stat .v{font-size:16pt}
  details{border-top:1px solid #e5e5e5; margin-top:12px}
  details > summary{display:none}
  details::details-content{display:block; content-visibility:visible; block-size:auto}
  .footer{break-inside:avoid; margin-top:34px}
  a{color:#000; text-decoration:none}
}
"""


# ---------------------------------------------------------------- page

def build():
    parts = []
    A = parts.append

    A('<title>Do the rules for RNA-binding drugs survive a fair comparison?</title>')
    A(f"<style>{CSS}</style>")
    A('<div class="wrap">')

    # ---- masthead
    A('''<header class="mast">
  <div class="rail"><span class="stamp">Working draft &#183; Aug 2026</span></div>
  <div class="body">
    <p class="eyebrow">Computational pharmaceutical sciences &#183; methods audit</p>
    <h1>Do the rules for RNA-binding drugs survive a fair comparison?</h1>
    <p class="standfirst">Two published studies concluded that molecules binding RNA occupy
    their own corner of chemical space. Both reached that conclusion by comparing them
    against the wrong control group. Rebuilt with fair controls, almost the entire
    difference disappears.</p>
    <p class="byline"><b>Max Wo</b> &#183; University of California, Irvine<br>
    An informal write-up of the <b>RNA-Rule-Of-5</b> project<br>
    All figures generated from the analysis output files</p>
  </div>
</header>''')

    A("<article>")

    # ---- abstract
    A('''<div class="railnote"><b>In one sentence</b>The control group was doing the work,
    not the chemistry.</div>''')
    A(f'''<div class="abstract">
  <p class="eyebrow">Summary</p>
  <p>Drugs that target RNA would open up a huge number of diseases that are currently
  untreatable, and since the first one was approved in 2020 the field has been trying to
  work out what an RNA-binding molecule needs to look like. Two research groups published
  answers. Both of them measured how RNA binders differ from <em>FDA-approved drugs</em> &#8212;
  a comparison group that differs from RNA binders for dozens of reasons that have nothing
  to do with RNA.</p>
  <p>This project redid the measurement three times: once against approved drugs (copying
  the published approach), once against the thousands of molecules tested in the very same
  experiment that found nothing, and once against a subset of those chosen to match the
  binders on size, greasiness and charge. Fourteen molecular properties were compared each
  time.</p>
  <p><b>Against approved drugs, 7 of 14 properties showed a real difference. Against a fair
  control group, none did</b> &#8212; and all 14 confidence intervals sit entirely below the
  field's own threshold for a difference worth acting on, so this is a bound rather than
  merely a failure to find something. About 69% of that collapse happens the moment you
  switch control groups, before any statistical adjustment at all.</p>
  <p>The published claims are not shown to be false. The evidence offered for them does not
  hold up, which is a different and more modest finding.</p>
</div>''')

    # ---- 1
    A('<div class="secno"><span>01</span>Introduction</div>')
    A('<section>')
    A('<h2>Why anyone is trying to write rules for RNA</h2>')
    A('''<p>Nearly every drug you have ever taken works by sticking to a <b>protein</b>. That
is the picture from introductory biology: a molecule slots into a pocket on an enzyme and
changes what it does. The problem with that picture is arithmetic. Only about 1.5% of the
human genome codes for protein, while roughly 70&#8211;80% of it gets transcribed into
<b>RNA</b>. If small molecules could reliably target RNA, the number of diseases you could
go after would grow enormously.</p>''')
    A('''<p>For a long time this was considered impossible. Then in 2020 the FDA approved
<b>risdiplam</b>, an ordinary pill that treats spinal muscular atrophy by binding an RNA and
changing how it is spliced. So it can be done. What nobody knows is what such a molecule has
to look like.</p>''')

    A('<h3>The rule everyone is imitating</h3>')
    A('''<p>In 1997 Christopher Lipinski noticed that drugs tend to be poorly absorbed when
they have more than 5 hydrogen bond donors, more than 10 acceptors, a molecular weight above
500, or a logP above 5. This became <b>Lipinski's Rule of Five</b>, one of the most cited
ideas in drug discovery.</p>''')
    A('''<div class="callout">
  <p class="eyebrow">The distinction that gets blurred</p>
  <p>Lipinski's rule predicts <b>absorption</b>, not binding. It answers "if I swallow this,
  will it reach my bloodstream?" It says nothing about whether the molecule sticks to
  anything. The rules being proposed for RNA answer a completely different question &#8212;
  "will this bind RNA?" &#8212; and only borrowed Lipinski's <em>format</em>: a handful of
  numeric cutoffs. An oral RNA drug has to satisfy both kinds of rule.</p>
</div>''')

    A('<h3>The two published answers</h3>')
    A('''<p><b>R-BIND</b> (Hargrove lab) is a hand-curated collection of 153 small molecules
known to act through an RNA target. Compared against FDA-approved drugs, its compounds came
out flatter, more aromatic, more polar, heavier and more positively charged, with fewer
stereocentres.</p>''')
    A('''<p><b>The STaR rules</b> (Serna Bio) are the only published rules shaped like
Lipinski's &#8212; four numeric thresholds, pass if you meet at least two. They were derived
the same way: by contrasting RNA binders with approved drugs.</p>''')
    A('''<p>Recently two independent groups showed that machine-learning models trained on
this same binders-versus-approved-drugs setup were not learning anything about RNA at all.
They were exploiting the incidental differences between two unrelated collections of
molecules. Nobody had gone back to check whether the property rules had the same problem.
That is the gap this project fills.</p>''')
    A('</section>')

    # ---- 2
    A('<div class="secno"><span>02</span>The problem</div>')
    A('<section>')
    A('<h2>Why approved drugs are the wrong control group</h2>')
    A('''<p>Imagine testing whether a fertiliser makes plants taller. You grow the treated
plants in your greenhouse and then compare them against some plants a different lab grew,
three years earlier, in different soil, under different lights, selected because they looked
good in photographs. If your plants come out taller, you have learned nothing about the
fertiliser.</p>''')
    A('''<p>That is the structure of the published comparison. Approved drugs differ from
RNA binders in ways that have nothing to do with RNA:</p>''')
    A('''<ul>
  <li>They survived twenty years of clinical development, so they are pre-filtered for
  safety, patentability and manufacturability.</li>
  <li>They were designed by medicinal chemists aiming at protein pockets, using the
  synthetic routes those chemists happened to favour.</li>
  <li>Many are natural products or derived from them, which is why they carry so many
  stereocentres.</li>
  <li>They span decades of changing chemical fashion.</li>
</ul>''')
    A('''<p>Any of these will produce a property difference. None of them tells you anything
about RNA.</p>''')

    A('<h3>What a fair control looks like</h3>')
    A('''<p>The fix comes from a dataset called <b>ROBIN</b>: a single screening experiment
in which 24,473 compounds were tested against the same nucleic acid targets, on the same
day, by the same people, using the same assay. About 1,985 of them bound an RNA target. The
other 22,287 bound nothing.</p>''')
    A('''<p>Those 22,287 are the control group that should have been used. They came out of
the same bottle, so to speak. Any difference that survives a comparison against them is a
difference about RNA binding, not about who made the molecules or why.</p>''')

    A('<figure class="full"><p class="figlab">Figure 1 &#183; Study design</p>'
      '<p class="figtitle">Three control groups, in increasing order of fairness</p>'
      '<div class="chart-scroll">' + diagram_controls() + '</div>'
      '<figcaption>The naive control is what both published studies used. The fair control '
      'is everyone else in the same experiment. The matched control narrows that pool further, '
      'picking five decoys per binder with similar weight, greasiness, hydrogen-bonding and '
      'charge &#8212; but deliberately <em>not</em> matched on the shape properties that carry '
      'the published claim, since matching on those would define the question out of '
      'existence.</figcaption></figure>')
    A('</section>')

    # ---- 3
    A('<div class="secno"><span>03</span>Methods</div>')
    A('<section>')
    A('<h2>How the comparison was rebuilt</h2>')
    A('''<div class="railnote"><b>Full detail</b>docs/07-methods.md in the repository. Every
number below is written by a named script to a named file.</div>''')

    A('<h3>Everything goes through one cleaning pipeline</h3>')
    A('''<p>Chemical structures arrive from different sources written in inconsistent ways:
salts attached, charges drawn differently, the same molecule sketched in two equivalent
forms. Cleaning them up is called <b>standardisation</b>, and it is where this kind of study
usually goes wrong &#8212; if you clean the binders differently from the controls, you
manufacture a difference out of nothing.</p>''')
    A('''<p>So every compound in this project, binder and control alike, passes through the
same function with no per-dataset options. One setting mattered enormously: the default
behaviour of the chemistry toolkit throws away three-dimensional stereochemistry when it
standardises. Left on, it would have stripped stereocentres from 23% of ROBIN's compounds
but 47% of R-BIND's &#8212; and stereocentre count is one of the properties under test. That
single default would have invented a difference that no chemistry accounts for.</p>''')
    A('<div class="tablewrap">' + table_curation() + '</div>')

    A('<h3>Effect sizes, not p-values</h3>')
    A('''<p>With 22,287 compounds in the control group, virtually any difference becomes
"statistically significant", so a p-value certifies almost nothing. The measure used here is
<b>Cliff's delta</b>: pick one binder and one control at random, and it asks how much more
often the binder has the higher value. It runs from &#8722;1 to +1, and by the standard
convention anything under 0.147 is <b>negligible</b> &#8212; too small to act on. Confidence
intervals come from bootstrap resampling, and p-values are corrected for the fact that
dozens of tests are being run at once.</p>''')

    A('<h3>The rules were fixed before the answer was known</h3>')
    A('''<p>Which six properties to match on was written down in the project plan before any
result was computed, and follows an existing published convention (DUD-E) rather than one
invented here. A matching scheme chosen after seeing the results could always be accused of
having been picked to produce a congenial answer.</p>''')
    A('''<p>That makes the status of each result different, and they should not be read with
equal confidence:</p>''')
    A('''<ul>
  <li><b>Confirmatory</b> &#8212; the replication gate and the main 14-property comparison
  (&#167;4.1&#8211;4.3). The analysis plan, the matching scheme and the negligibility
  threshold were all fixed in advance.</li>
  <li><b>Pre-specified sensitivity check</b> &#8212; the promiscuity control (&#167;4.4) and
  the repeat with charge left unmatched, both named as risks in the plan before results
  existed.</li>
  <li><b>Exploratory</b> &#8212; the stratified analysis by RNA shape (&#167;4.5). Sixty-eight
  comparisons were scanned. Correction for multiple testing keeps that honest but does not
  turn it into a confirmatory test; the oxygen finding is a hypothesis for someone else to
  test on fresh data, not an established result.</li>
  <li><b>Post hoc and inconclusive</b> &#8212; the R-BIND comparison (&#167;4.6), which was
  planned but could not be validly executed, and the STaR rule evaluation (&#167;4.7),
  where the rule itself proved ambiguous.</li>
</ul>''')

    A('<h3>A replication gate came first</h3>')
    A('''<p>Before running anything new, the published R-BIND-versus-approved-drugs analysis
was reproduced from scratch. If that had failed, no novel result would have been worth
reporting, because the pipeline itself would be suspect.</p>''')
    A('</section>')

    # ---- 4
    A('<div class="secno"><span>04</span>Results</div>')
    A('<section>')
    A('<h2>What happened</h2>')

    A('<h3>4.1 The published analysis reproduces</h3>')
    A('''<p>Of the 16 properties that could be recomputed from the published table, <b>15
match both the direction of the difference and the significance verdict</b>. The recomputed
R-BIND averages land within a median of 0.9% of the published ones &#8212; molecular weight
404 against 405, polar surface area 103 against 102, nitrogen count 5.12 against 5.13.</p>''')
    A('''<p>The one failure, hydrogen bond acceptors, is off by 0.5% on the R-BIND side and
17% on the reference side, which points at the substituted reference set rather than at the
pipeline. (The original study used an FDA library that was never distributed; the nearest
reproducible stand-in had to be used.)</p>''')
    A('<div class="stats">'
      '<div class="stat"><span class="v">15/16</span><span class="k">properties reproduce</span></div>'
      '<div class="stat"><span class="v">0.9%</span><span class="k">median gap from published values</span></div>'
      '<div class="stat"><span class="v">153</span><span class="k">R-BIND compounds, count resolved</span></div>'
      '<div class="stat"><span class="v">24,473</span><span class="k">ROBIN compounds after cleaning</span></div>'
      '</div>')
    A('<details><summary>Show the replication table</summary>'
      '<div class="tablewrap">' + table_replication() + '</div>'
      '<p style="font-size:.86rem;color:var(--ink3);margin-top:10px">Surface-area terms deviate '
      'by roughly 73% on <em>both</em> sides, which indicates the two studies define surface area '
      'differently rather than that either compound set is wrong.</p></details>')

    A('<h3>4.2 Against a fair control, the differences collapse</h3>')
    A('''<p>This is the main result. Fourteen properties, three control groups, same
binders each time.</p>''')

    A('<figure class="full"><p class="figlab">Figure 2 &#183; Main result</p>'
      '<p class="figtitle">Every property difference shrinks toward zero once the control '
      'group is fair</p>'
      '<div class="legend">'
      '<span><i style="background:var(--s1)"></i>circle &#183; vs approved drugs</span>'
      '<span><i class="sq" style="background:var(--s2)"></i>square &#183; vs same-screen non-binders</span>'
      '<span><i class="tri" style="border-bottom:11px solid var(--s3)"></i>'
      'triangle &#183; vs matched decoys</span>'
      '</div>'
      '<div class="chart-scroll">' + fig_collapse() + '</div>'
      '<figcaption>1,985 RNA binders from ROBIN, compared against each control group in '
      'turn. Shape as well as colour distinguishes the groups. Marks left of the vertical '
      'line are differences too small to be worth acting on. Against approved drugs, 7 of 14 '
      'properties clear that line; against matched decoys <b>none do</b>, and 9 of the 14 '
      'have intervals that straddle zero, so even the direction is no longer established. '
      '&#167;4.3 turns this into a bound.</figcaption>'
      '<details><summary>Show the numbers</summary>'
      '<div class="tablewrap">' + table_collapse() + '</div></details>'
      '</figure>')

    A('''<p>The decomposition is more interesting than the totals. If the story were "RNA
binders really are different, you just have to adjust for size and greasiness", then most of
the shrinkage would come from the matching step. It does not.</p>''')

    A('<figure class="full"><p class="figlab">Figure 3 &#183; Where the shrinkage comes from</p>'
      '<p class="figtitle">Most of the effect vanishes before any statistical adjustment</p>'
      '<div class="chart-scroll">' + fig_decomposition() + '</div>'
      '<figcaption>Of the total shrinkage across all 14 properties, roughly two thirds is '
      'removed simply by comparing binders against other compounds from the same experiment. '
      'Property matching accounts for the rest. In other words, most of the published '
      'difference is not a property effect that matching corrects &#8212; it is an artifact of '
      'comparing two unrelated libraries of molecules.</figcaption></figure>')

    A('<h3>4.3 Bounding the null: how small is "no difference"?</h3>')
    A('''<p>"We found no significant difference" is a weak thing to say. A study can fail to
find a difference simply by being too small or too noisy, and reporting that failure as
though it established sameness is one of the most common errors in the literature. The
stronger move is to ask a bounded question: <em>if a difference exists, how big could it
still be?</em></p>''')
    A('''<p>Because every comparison here carries a bootstrap confidence interval, that
question has an answer. A property can be declared negligible when its <em>entire</em>
interval sits inside the &#177;0.147 band, not merely when its point estimate does. That
is a positive claim about smallness rather than an absence of evidence.</p>''')

    eq = equivalence()
    A('<figure class="full"><p class="figlab">Figure 4 &#183; Bounding the null</p>'
      '<p class="figtitle">Against matched decoys, every interval sits below the threshold '
      'of practical relevance</p>'
      '<div class="chart-scroll">' + fig_equivalence() + '</div>'
      f'<figcaption>Number of the {eq[0]["total"]} properties whose whole 95% bootstrap '
      f'interval lies inside |&#948;| &lt; {NEGLIGIBLE}, by control group (1,985 binders '
      f'throughout). Against approved drugs only {eq[0]["inside"]} of {eq[0]["total"]} '
      f'qualify; against matched decoys <b>all {eq[2]["inside"]} do</b>, the widest bound '
      f'being {eq[2]["worst"]:.3f}. Reading equivalence off a 95% interval is stricter than '
      f'the usual two-one-sided-tests convention, which uses a 90% '
      f'interval.</figcaption></figure>')

    A('<div class="keypoint"><p class="eyebrow">What this does and does not show</p>'
      '<p>With that bound in hand the claim can be put more strongly than "nothing was '
      'found". Against a fair control, <b>any residual difference in these 14 properties is '
      'confidently smaller than the field&#8217;s own threshold for mattering</b>. What that '
      'does <em>not</em> license is "RNA binders are chemically unremarkable" &#8212; the '
      'bound covers these properties, this assay, and this compound library, and nothing '
      'beyond them.</p></div>')

    A('<h3>4.4 It is not explained by promiscuous compounds</h3>')
    A('''<p>An obvious objection: maybe the "binders" are just sticky molecules that glue
themselves to everything, and those are dragging the averages around. They are not. 80.6% of
ROBIN binders hit only one or two RNA targets, and only 4.3% hit more than five. Restricting
the analysis to selective binders alone moves no effect size by more than 0.05, and leaves
0 of 14 properties non-negligible.</p>''')
    A('''<p>The honest version of this finding is that promiscuity cannot explain the signal
because, after fair controls, there is no signal left to explain. The broader worry &#8212;
compounds that misbehave in unrelated assays elsewhere &#8212; cannot be answered from this
dataset and remains open.</p>''')

    A('<h3>4.5 One property survives, faintly</h3>')
    A('''<p>RNA folds into distinct shapes &#8212; hairpins, G-quadruplexes, pseudoknots and
so on &#8212; and it is plausible that different shapes want different molecules. Splitting the
binders by structural class and rerunning everything gives 68 comparisons. After correcting
for that many tests, exactly one thing survives: <b>RNA binders carry fewer oxygen
atoms</b>, in three of the five classes.</p>''')

    A('<figure class="full"><p class="figlab">Figure 5 &#183; Stratified analysis</p>'
      '<p class="figtitle">Oxygen count is the only survivor, and only in three RNA shapes</p>'
      '<div class="chart-scroll">' + fig_stratified() + '</div>'
      '<figcaption>Effect size for oxygen count against matched decoys, by RNA structural '
      'class. Grey rows did not survive correction for multiple testing. What argues against '
      'this being noise is its concentration: random scatter across 68 comparisons lands on '
      'different properties in different directions, whereas this recurs on one property, in '
      'one direction, in three independent classes. The effect is small and should be '
      'described that way.</figcaption>'
      '<details><summary>Show the numbers</summary>'
      '<div class="tablewrap">' + table_strat() + '</div></details></figure>')
    A('''<p>Worth noting: all five classes had enough compounds to analyse. The published
R-BIND studies could not do this at all &#8212; several of their classes contained fewer than
five molecules.</p>''')

    A('<h3>4.6 For R-BIND itself, the test cannot be run</h3>')
    A('''<p>Here is the uncomfortable part. The published claims are about R-BIND, not ROBIN.
Applying the identical matched-control design to R-BIND's own 153 compounds appears to give
the <em>opposite</em> answer: 12 of 14 properties differ from approved drugs, and 11 of 14
still differ from matched decoys.</p>''')
    A('''<p>That result is not interpretable, because the matching failed. Four of the six
properties that were supposed to be matched still differ by more than a quarter of a standard
deviation. Some properties end up <em>further</em> apart after matching than before. Only 249
distinct decoys were available to serve 152 binders &#8212; the algorithm kept returning to
the same handful of candidates.</p>''')
    A('''<p>The reason is that the screening library simply does not contain molecules like
R-BIND's.</p>''')

    A('<div class="stats">'
      '<div class="stat"><span class="v">0.08</span><span class="k">ROBIN binders &#183; distance to nearest match</span></div>'
      '<div class="stat"><span class="v">1.70</span><span class="k">R-BIND &#183; distance to nearest match</span></div>'
      '<div class="stat"><span class="v">94%</span><span class="k">ROBIN binders with a close match</span></div>'
      '<div class="stat"><span class="v">20%</span><span class="k">R-BIND with a close match</span></div>'
      '</div>')

    A('<figure class="full"><p class="figlab">Figure 6 &#183; Coverage gap</p>'
      '<p class="figtitle">A 22,287-compound library contains nothing resembling most R-BIND '
      'compounds</p>'
      '<div class="chart-scroll">' + fig_coverage() + '</div>'
      '<figcaption>Share of R-BIND compounds falling outside the range the screening library '
      'actually covers, property by property. Charge is decisive: R-BIND spans &#8722;1 to '
      '+3.45, while the library is essentially all neutral. Three quarters of R-BIND sits '
      'outside the library’s charge range entirely.</figcaption>'
      '<details><summary>Show the numbers</summary>'
      '<div class="tablewrap">' + table_coverage() + '</div></details></figure>')

    A('''<p>So R-BIND's published differences are <b>neither confirmed nor refuted here</b>.
They are untestable by this method with this data, which is itself a finding worth reporting.
Two further consequences follow. R-BIND has no same-experiment control at all, because its
compounds were collected from the published literature rather than screened together &#8212;
so the library effect that dominated the ROBIN analysis cannot even be estimated for it. And
the two datasets fundamentally disagree about what an RNA binder is: mean net charge is
<b>+1.11</b> for R-BIND against <b>+0.007</b> for ROBIN's RNA binders.</p>''')

    A('<h3>4.7 The STaR rules cannot be reproduced as published</h3>')
    A('''<p>The fourth STaR criterion divides polar surface area by total surface area &#8212;
but neither paper says which definition of "total surface area" to use, and the two obvious
choices disagree completely. Under one, 14% of compounds pass that criterion; under the
other, 93% do.</p>''')
    A('''<p>Worse, <b>each convention reproduces one publication and contradicts the
other</b>. The 3D convention recovers R-BIND's published numbers almost exactly. The 2D
convention recovers the STaR paper's own reported pass rate. The two papers appear not to
share a definition, and neither states one.</p>''')

    A('<figure class="full"><p class="figlab">Figure 7 &#183; Rule performance</p>'
      '<p class="figtitle">Under its most favourable reading the rule beats chance by 15%; '
      'under the other, not at all</p>'
      '<div class="chart-scroll">' + fig_star() + '</div>'
      '<figcaption>Enrichment is how much more often a rule picks a true RNA binder than '
      'picking at random would. 1.0&#215; means the rule adds nothing. Lipinski’s rule is '
      'included as a sanity baseline and, correctly, does nothing &#8212; it was never meant '
      'to predict binding.</figcaption>'
      '<details><summary>Show the numbers</summary>'
      '<div class="tablewrap">' + table_star() + '</div></details></figure>')

    A('<h3>4.8 The same collapse when the rule is learned, not written</h3>')
    A('''<p>Everything to this point tests rules somebody wrote by hand, which invites one
objection: perhaps the separation is real and four hand-tuned thresholds were simply too
blunt to find it. Letting a model search for the best boundary it can settles that. The
design was fixed in advance, and no model here is offered as a predictor &#8212; nothing was
tuned, nothing is released, and a high score is treated as something to explain rather than
as a success.</p>''')

    A('<figure class="full"><p class="figlab">Figure 8 &#183; Learned classifiers</p>'
      '<p class="figtitle">A fitted model separates binders from approved drugs at 0.95 '
      '&#8212; and from a fair control at 0.63</p>'
      '<div class="chart-scroll">' + fig_ml_collapse() + '</div>'
      '<figcaption>AUROC runs from 0.5 (chance) to 1.0 (perfect). Every point is scored on '
      'compounds the model never saw, held out in whole scaffold families so that near-copies '
      'of a test compound cannot sit in the training set. Label-scrambling controls land at '
      '0.495&#8211;0.519, confirming the evaluation itself does not leak.</figcaption>'
      '<details><summary>Show the numbers</summary>'
      '<div class="tablewrap">' + table_ml() + '</div></details></figure>')

    A('''<p><b>Almost all of the collapse happens before any property matching.</b> Going
from approved drugs to compounds screened in the same experiment takes the best model from
0.951 to 0.635. Matching those compounds on properties takes it the rest of the way, to
0.631 &#8212; 99% of the total fall comes from the change of library alone. The
descriptor analysis put that figure at 69%. Measured through a model, the library artifact
accounts for essentially all of it.</p>''')

    A('''<p>Two findings sit underneath the headline and neither should be dropped. The
first was not what the analysis set out to test.</p>''')

    A('<figure class="full"><p class="figlab">Figure 9 &#183; Rules against models</p>'
      '<p class="figtitle">Where a model finds 0.95, the published rules find nothing</p>'
      '<div class="tablewrap">' + table_rules_vs_models() + '</div>'
      '<figcaption>A rule that either passes a compound or does not has a single operating '
      'point, and for such a classifier AUROC equals balanced accuracy &#8212; which puts a '
      'hand-written rule and a fitted model on one scale. 0.5 is chance.</figcaption>'
      '</figure>')

    A('''<p><b>The rules fail against the naive control too.</b> Against approved drugs there
is a great deal of separation available, and a model extracts almost all of it. The published
rules capture next to none, one reading of the STaR rule landing below chance. So they are
not a lossy summary of a real effect &#8212; they do not describe even the artifact.</p>''')

    A('''<p><b>Bulk properties are exhausted; molecular structure is not.</b> Against matched
decoys, gradient boosting on the fourteen properties reaches 0.537, and on the strictest test
available &#8212; ranking each held-out binder against its own five decoys and nothing else
&#8212; 0.530, an interval touching chance. Structural fingerprints reach 0.629 and 0.625 on
the same paired test, with an interval clearly excluding it. Adding the properties to the
fingerprints changes nothing, so whatever the model is using is not the property panel.</p>''')

    A('''<p>The honest reading is two-part. The property-based description of RNA binders is
finished: no function of these fourteen numbers separates binders from matched decoys. But
something in the molecular structure does, worth roughly 0.13 of AUROC above chance &#8212;
far too weak to select compounds with, and far too consistent to dismiss.</p>''')

    A('''<div class="railnote"><b>Not a worse model</b>A lower score under a fair control is
not a worse model. Wen et al. report the complement of this result: a model trained on naive
negatives scored 0.598 on an external benchmark and 0.433 on a second &#8212; worse than
random &#8212; while the same model trained on property-matched decoys reached 0.899. The
collapse measured here is the price of an honest control group, and the published evidence is
that the price buys transferability.</div>''')

    A('<h3>4.9 Defects found in the published data</h3>')
    A('''<p>These are reported because anyone reusing these datasets will hit them, and
because two of them corrupt exactly the properties under test.</p>''')
    A('''<ul>
  <li><b>R-BIND compound 0023</b> is recorded as two structurally different molecules under
  one identifier across the two supporting files. That is an error in the published dataset,
  not a formatting quirk.</li>
  <li><b>R-BIND compound 0149</b> has seven rows whose structures differ only in the final
  ring-closure digit &#8212; the signature of a spreadsheet autofill. Five of them do not
  parse. The correct structure was recovered and confirmed against PubChem.</li>
  <li><b>The two R-BIND files store different protonation states.</b> Joining them without
  neutralising both sides matches only 32% of compounds, silently.</li>
  <li><b>17 ROBIN compounds appear twice with contradictory results</b>, one copy active and
  one inactive. Deduplicating without noticing lets the order of rows in a file decide
  whether a molecule counts as a binder. These 17 were excluded, and the rule was fixed
  before any comparison using them was run.</li>
</ul>''')
    A('</section>')

    # ---- 5
    A('<div class="secno"><span>05</span>Discussion</div>')
    A('<section>')
    A('<h2>What to take away, and what not to</h2>')
    A('''<p>On the one dataset where a fair test is possible, the property differences that
motivated a decade of "RNA-like chemical space" reasoning are almost entirely an artifact of
the control group. Two thirds of the effect disappears the instant you stop comparing against
approved drugs, before any statistical adjustment. That is not a subtle correction.</p>''')
    A('''<p>The limits below are ordered by how much damage they do. The first would change
what can be concluded; the last two shape interpretation without threatening it.</p>''')
    A('''<ul>
  <li><b>Critical &#8212; this tests ROBIN, and the published claims are about R-BIND.</b>
  The R-BIND test could not be run, because the screening library contains nothing like its
  compounds (&#167;4.6). Its claims are untested here, not refuted. Anyone citing this work
  as having overturned R-BIND would be misreading it.</li>
  <li><b>Important &#8212; the bound is a bound on these properties, in this assay.</b>
  &#167;4.3 establishes that any residual difference in 14 computed descriptors is smaller
  than 0.147. It says nothing about properties nobody computed, about three-dimensional
  shape, or about binding modes a microarray does not detect. Equivalence on a measured
  panel is not sameness.</li>
  <li><b>Important &#8212; one screen is one experiment.</b> ROBIN's non-binders are a fair
  control precisely because they share the assay's quirks with the binders &#8212; which also
  means any systematic bias in that assay is shared, invisible, and uncorrected here.
  Replication would require a second screen of comparable size, which does not currently
  exist publicly.</li>
  <li><b>Minor &#8212; the reference drug set is a substitute.</b> The FDA library used in
  the original work was never distributed, so the nearest reproducible equivalent had to
  stand in for it. The replication gate (15 of 16 properties) suggests this matters little,
  but it is not nothing.</li>
</ul>''')
    A('''<p>The practical implication for anyone building an RNA-focused screening library is
uncomfortable but simple: filtering compounds to look "RNA-like" according to these rules is
not currently supported by evidence. And any future study proposing such a rule should be
asked one question before anything else &#8212; <em>what did you compare against?</em></p>''')
    A('''<p>A quieter finding may end up mattering more. Two published rule sets cannot be
reproduced because neither states which definition of surface area it used, and each is
consistent with a different one. That is a reproducibility problem no amount of statistical
care on the reader's end can fix.</p>''')
    A('</section>')

    # ---- 6
    A('<div class="secno"><span>06</span>Reproducibility</div>')
    A('<section>')
    A('<h2>Checking any of this</h2>')
    A('''<div class="railnote"><b>Standard held</b>A figure that cannot be regenerated from a
fresh kernel is treated as a bug.</div>''')
    A('''<p>No dataset is stored in the repository &#8212; raw data is excluded from version
control and the publisher files cannot be redistributed. Instead every input file is listed
with its source, a download command where one exists, and a SHA-256 checksum to verify
against. All random seeds are fixed, dependency versions are pinned, and 24 known-answer
tests cover the cleaning pipeline.</p>''')
    A('''<p>Each result above names the script that produced it and the file the numbers were
read from. The figures on this page were generated directly from those files rather than
transcribed, so if the analysis changes and this page is not rebuilt, it will be obviously
stale rather than quietly wrong.</p>''')
    A('<div class="tablewrap">' + table_provenance() + '</div>')
    A('</section>')

    # ---- 07 declarations
    A('<div class="secno"><span>07</span>Declarations</div>')
    A('<section>')
    A('<h2>Declarations</h2>')
    A('''<div class="railnote"><b>Why this section exists</b>Statements a reader needs in
    order to weigh the work, kept separate from the work itself.</div>''')

    A('<h3>Data availability</h3>')
    A('''<p>No dataset is redistributed here. ROBIN is public from the authors' repository;
R-BIND 2.0 exists only as supporting-information spreadsheets attached to the published
paper; approved-drug structures come from the ChEMBL REST API at release ChEMBL_37,
retrieved 2026-05-01. Sources, retrieval commands and SHA-256 checksums are recorded in
<code>data/raw/PROVENANCE.md</code>. The R-BIND project's own website
(<code>rbind.chem.duke.edu</code>) no longer resolves, so that dataset survives only as
publisher attachments &#8212; a fragility worth noting for anyone planning to build on
it.</p>''')

    A('<h3>Code availability</h3>')
    A('''<p>All analysis code is in the project repository, with dependencies pinned and
random seeds fixed. This document is generated by <code>src/build_paper.py</code> and
rendered by <code>src/render_paper.sh</code>.</p>''')

    A('<h3>Use of AI tools</h3>')
    A('''<p>An AI coding assistant was used substantially throughout: writing and debugging
the analysis scripts, drafting and revising this document, and producing its figures. It is
not an author and holds no accountability for the contents. Every number reported here is
computed by code that can be rerun, and the prose was reviewed against those outputs;
readers should nonetheless treat the repository, not this summary, as the record. This
disclosure follows current journal expectations that AI use be stated explicitly rather
than left implicit.</p>''')

    A('<h3>Author contributions, funding and competing interests</h3>')
    A('''<p>Max Wo designed the study, wrote and ran the analysis, and is accountable for
its conclusions. The work is unfunded undergraduate research carried out at UC Irvine and
is not affiliated with, endorsed by, or reviewed by any of the groups whose published work
it re-examines. No competing interests. This is a working draft: it has not been peer
reviewed, submitted, or externally validated.</p>''')

    A('<h3>Reporting standard</h3>')
    A('''<p>No established reporting checklist fits a computational reanalysis of public
datasets &#8212; CONSORT, STROBE and PRISMA all describe study types this is not, and
claiming adherence to one would be decoration rather than discipline. The commitments
actually made instead are: the analysis plan and negligibility threshold were fixed before
results were computed; confirmatory, sensitivity and exploratory findings are labelled
separately (&#167;03); every numeric claim traces to a named script and output file; and
null results are reported as bounds rather than as absences.</p>''')
    A('</section>')

    A('''<div class="footer">RNA-Rule-Of-5 &#183; Max Wo, UC Irvine &#183; informal write-up,
    August 2026<br>
    Data: ROBIN (Yazdani et al., <i>Angew Chem Int Ed</i> 2023) &#183; R-BIND 2.0 (Donlic et
    al., <i>ACS Chem Biol</i> 2022) &#183; ChEMBL_37 approved drugs<br>
    Analysis: Python 3.14, RDKit 2026.03.4 &#183; effect sizes are Cliff’s delta with
    2,000-resample bootstrap intervals, Benjamini&#8211;Hochberg corrected</div>''')

    A("</article></div>")
    return "\n".join(parts)


OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(build(), encoding="utf-8")
print(f"wrote {OUT}  ({OUT.stat().st_size:,} bytes)")
