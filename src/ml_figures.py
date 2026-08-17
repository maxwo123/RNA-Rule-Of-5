"""
Figure 3: the degradation curve again, in AUROC.

Run from the project root:

    uv run python src/ml_figures.py

Panel A  AUROC for every feature set and model as the control group gets
         fairer. The direct counterpart to Figure 1, which shows the same
         collapse in Cliff's delta for the hand-written rules.
Panel B  the matched comparison on its own, with the two floors that decide
         whether anything left there is real: the label-scrambling null and
         the paired test.

DESIGN NOTES
------------
Palette, surface and axis styling are imported from figures.py rather than
restated, so the two figures cannot drift apart.

The y axis starts at 0.5 and is labelled as chance. Starting it at zero would
waste half the panel on a region no classifier can occupy, and starting it
anywhere above 0.5 would exaggerate the surviving differences — the failure
mode this whole project is about.

Panel A is a slope chart, not a grouped bar chart. The quantity of interest is
the *change* across three ordered control groups, and a slope is the mark that
encodes change as change rather than as three heights to be subtracted by eye.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from figures import (  # noqa: E402
    GRID,
    INK,
    INK_2,
    MUTED,
    SURFACE,
    style,
)

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"
FIGS = ROOT / "figures"

ORDER = ["naive", "fair", "matched"]
XLABEL = ["approved\ndrugs", "same-screen\nnon-binders", "property-matched\ndecoys"]

# One hue per feature set; the model is carried by line style, so the two
# encodings never have to be told apart by colour alone.
HUE = {"properties": "#2a78d6", "ECFP4": "#eb6834",
       "properties + ECFP4": "#1baf7a"}
DASH = {"logistic regression": (0, (4, 2)), "gradient boosting": (0, ())}

PUBLISHED_AUROC = 0.87   # Yazdani et al. 2023, binders vs approved drugs


def figure_ml_degradation(perf: pd.DataFrame, null: pd.DataFrame,
                          paired: pd.DataFrame) -> None:
    scaf = perf[perf.split == "scaffold"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 5.2), dpi=200,
                                 gridspec_kw={"width_ratios": [1.45, 1]})
    fig.patch.set_facecolor(SURFACE)
    for a in (ax, bx):
        style(a)

    # ---- panel A: the slopes --------------------------------------------
    ax.axhline(0.5, color=INK_2, lw=1.0, zorder=1)
    ax.text(2.06, 0.508, "chance", color=INK_2, fontsize=8, va="bottom")
    ax.axhline(PUBLISHED_AUROC, color=MUTED, lw=0.9, ls=(0, (2, 3)), zorder=1)
    ax.text(2.06, PUBLISHED_AUROC, "published\n0.87", color=MUTED, fontsize=8,
            va="center")

    ends = []
    for (feat, model), sub in scaf.groupby(["features", "model"]):
        s = sub.set_index("task").reindex(ORDER)
        ax.plot(range(3), s.auroc, color=HUE[feat], lw=1.9,
                linestyle=DASH[model], marker="o", ms=4.5,
                markerfacecolor=SURFACE, markeredgewidth=1.5, zorder=3)
        ends.append([float(s.auroc.iloc[-1]), f"{feat}, {model.split()[0]}",
                     HUE[feat]])

    # Four of the six series land within 0.03 of each other, so the direct
    # labels are pushed apart to the minimum legible spacing and joined to
    # their line by a leader. Labelling in place would stack them illegibly.
    ends.sort(key=lambda r: r[0])
    placed = [r[0] for r in ends]
    for i in range(1, len(placed)):
        placed[i] = max(placed[i], placed[i - 1] + 0.026)
    for (yreal, text, colour), ypos in zip(ends, placed):
        ax.annotate(text, (2.10, ypos), color=colour, fontsize=7.5,
                    va="center", ha="left")
        ax.plot([2.02, 2.08], [yreal, ypos], color=colour, lw=0.7, zorder=2)

    ax.set_xticks(range(3))
    ax.set_xticklabels(XLABEL, fontsize=8.5, color=INK_2)
    ax.set_xlim(-0.25, 3.35)
    ax.set_ylim(0.45, 1.0)
    ax.set_ylabel("AUROC, scaffold-grouped folds", fontsize=9, color=INK)
    ax.set_title("A   Separation collapses as the control group gets fairer",
                 fontsize=10, color=INK, loc="left", pad=12)
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)

    # ---- panel B: the matched comparison, with its floors ----------------
    m = (scaf[scaf.task == "matched"]
         .sort_values("auroc")
         .assign(label=lambda d: d.features + "\n" + d.model))
    ypos = range(len(m))
    bx.barh(list(ypos), m.auroc - 0.5, left=0.5, height=0.6,
            color=[HUE[f] for f in m.features], zorder=3)
    bx.errorbar(m.auroc, list(ypos),
                xerr=[m.auroc - m.auroc_lo, m.auroc_hi - m.auroc],
                fmt="none", ecolor=INK, elinewidth=1.1, capsize=2.5, zorder=4)
    bx.set_yticks(list(ypos))
    bx.set_yticklabels(m.label, fontsize=7.5, color=INK_2)

    # Both reference lines are labelled below the bars, where there is clear
    # space; labelling them among the bars would collide with the error bars.
    bx.set_ylim(-1.35, len(m) - 0.4)
    null_matched = float(null.loc[null.task == "matched", "mean_auroc"].iloc[0])
    bx.axvline(null_matched, color=INK_2, lw=1.0, zorder=5)
    bx.text(null_matched, -1.0, f"scrambled\nlabels {null_matched:.3f}",
            color=INK_2, fontsize=7.5, va="center", ha="center")

    if not paired.empty:
        best = paired.loc[paired.paired_auc.idxmax()]
        bx.axvline(best.paired_auc, color=MUTED, lw=0.9, ls=(0, (2, 3)), zorder=5)
        bx.text(best.paired_auc, -1.0,
                f"paired test,\nbest model {best.paired_auc:.3f}",
                color=MUTED, fontsize=7.5, va="center", ha="center")

    bx.set_xlim(0.475, max(0.70, float(m.auroc_hi.max()) + 0.025))
    bx.set_xlabel("AUROC against property-matched decoys", fontsize=9, color=INK)
    bx.set_title("B   What survives the fair control, with its floors",
                 fontsize=10, color=INK, loc="left", pad=12)
    bx.xaxis.grid(True, color=GRID, lw=0.8)
    bx.set_axisbelow(True)

    fig.tight_layout()
    out = FIGS / "fig3_ml_degradation.png"
    fig.savefig(out, facecolor=SURFACE, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {out.relative_to(ROOT)}")


def main() -> int:
    FIGS.mkdir(parents=True, exist_ok=True)
    need = [PROC / "ml_performance.csv", PROC / "ml_null.csv",
            PROC / "ml_paired.csv"]
    for p in need:
        if not p.exists():
            print(f"  !! missing {p.relative_to(ROOT)}", file=sys.stderr)
            print("     run: uv run python src/ml_models.py", file=sys.stderr)
            return 1
    figure_ml_degradation(*(pd.read_csv(p) for p in need))
    print("\n  The figure also exists as a table: ml_performance.csv, so no")
    print("  claim here depends on colour being readable.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
