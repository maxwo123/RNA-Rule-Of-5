"""
Generate the paper's figures.

Run from the project root:

    uv run python src/figures.py

Figure 1  the degradation curve — effect size against each control group.
          This is the paper's main figure.
Figure 2  the four distributions, which is Step 4's completion criterion:
          binders against each control on the descriptors carrying the claim.

DESIGN NOTES
------------
Binders are drawn in neutral ink rather than a colour of their own. They are
not a fourth peer category — they are the reference every control is compared
against, and giving them a hue would imply otherwise. It also keeps the palette
to three categorical slots, which is the most that stays distinguishable under
colour-vision deficiency when every pair can appear together.

The three control hues are the first three slots of a palette validated for
all-pairs separation in both normal and deficient colour vision. Every series
is also direct-labelled, so identity never depends on colour alone — necessary
here because one hue sits below 3:1 contrast against the surface.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"
FIGS = ROOT / "figures"

SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e6e5e1"

NAIVE, FAIR, MATCHED = "#2a78d6", "#eb6834", "#1baf7a"
NEGLIGIBLE = 0.147   # Romano et al. threshold

PRETTY = {"Fsp3": "fraction sp³", "ArRings": "aromatic rings",
          "nStereo": "stereocentres", "tPSA": "TPSA", "MW": "mol. weight",
          "LogP": "logP", "HBA": "H-bond acceptors", "HBD": "H-bond donors",
          "RotB": "rotatable bonds", "TC": "net charge", "N": "nitrogen count",
          "O": "oxygen count", "Rings": "rings", "HetRings": "hetero rings"}


def style(ax) -> None:
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
        ax.spines[s].set_linewidth(1.0)
    ax.tick_params(colors=INK_2, labelsize=8, length=3, width=1.0)


def figure_degradation(res: pd.DataFrame) -> None:
    """Effect size per descriptor under each control. The main figure."""
    piv = res.pivot_table(index="descriptor", columns="control_key", values="delta")
    piv = piv.rename(columns={"naive_approved_drugs": "naive",
                              "fair_screened_nonbinders": "fair",
                              "matched_charge_controlled": "matched"})
    piv = piv.reindex(piv["naive"].abs().sort_values().index)

    fig, ax = plt.subplots(figsize=(7.2, 5.4), dpi=200)
    fig.patch.set_facecolor(SURFACE)
    style(ax)

    y = np.arange(len(piv))
    ax.axvline(NEGLIGIBLE, color=GRID, lw=1.2, zorder=0)
    # Left of the line is a smaller effect, so left is the negligible side.
    ax.text(NEGLIGIBLE - 0.008, len(piv) - 0.35, "← negligible", fontsize=7,
            color=MUTED, ha="right", va="center")
    ax.text(NEGLIGIBLE + 0.008, len(piv) - 0.35, "non-negligible →", fontsize=7,
            color=MUTED, ha="left", va="center")

    # Connector first, so markers sit on top of it.
    for i, (_, r) in enumerate(piv.iterrows()):
        ax.plot([abs(r["naive"]), abs(r["matched"])], [i, i],
                color=GRID, lw=2.0, zorder=1, solid_capstyle="round")

    for col, colour, label in [("naive", NAIVE, "vs approved drugs"),
                               ("fair", FAIR, "vs same-screen non-binders"),
                               ("matched", MATCHED, "vs matched decoys")]:
        ax.scatter(piv[col].abs(), y, s=52, color=colour, label=label,
                   zorder=3, edgecolor=SURFACE, linewidth=1.4)

    ax.set_yticks(y)
    ax.set_yticklabels([PRETTY.get(d, d) for d in piv.index], fontsize=8.5,
                       color=INK)
    ax.set_xlabel("|Cliff's delta|  —  effect size", fontsize=9, color=INK_2)
    ax.set_xlim(-0.012, max(0.5, piv.abs().to_numpy().max() * 1.10))
    ax.grid(axis="x", color=GRID, lw=0.8, zorder=0)
    ax.set_axisbelow(True)

    leg = ax.legend(frameon=False, fontsize=8.5, loc="lower right",
                    handletextpad=0.4, labelspacing=0.5)
    for t in leg.get_texts():
        t.set_color(INK_2)

    ax.set_title("Property differences collapse when the control group is fair",
                 fontsize=11, color=INK, pad=12, loc="left")
    fig.text(0.005, 0.005,
             "RNA binders from ROBIN (n = 1,985). Points left of the line are "
             "differences too small to matter.",
             fontsize=7, color=MUTED, ha="left")
    fig.tight_layout(rect=(0, 0.022, 1, 1))
    out = FIGS / "fig1_degradation.png"
    fig.savefig(out, facecolor=SURFACE)
    plt.close(fig)
    print(f"  wrote {out.relative_to(ROOT)}")


def figure_distributions(g: pd.DataFrame) -> None:
    """Step 4's completion criterion: all four distributions, side by side."""
    descs = ["Fsp3", "ArRings", "nStereo", "tPSA"]
    groups = [("binder", INK, "RNA binders"),
              ("naive_approved_drugs", NAIVE, "approved drugs"),
              ("fair_screened_nonbinders", FAIR, "same-screen non-binders"),
              ("matched_charge_controlled", MATCHED, "matched decoys")]

    fig, axes = plt.subplots(2, 2, figsize=(7.6, 5.4), dpi=200)
    fig.patch.set_facecolor(SURFACE)

    for ax, desc in zip(axes.ravel(), descs):
        style(ax)
        vals = np.concatenate([g.loc[g.group == k, desc].dropna().to_numpy()
                               for k, _, _ in groups])
        lo, hi = np.percentile(vals, [0.5, 99.5])

        # Counts are integers. Binning them on a continuous grid puts several
        # bins between adjacent integers, so most land empty and the curve
        # turns into a comb of spikes that looks like noise but is an artifact
        # of the bins. Integer descriptors get one bin per value, drawn as
        # steps rather than a line implying values in between.
        discrete = bool(np.all(np.equal(np.mod(vals, 1), 0))) and (hi - lo) <= 30
        if discrete:
            lo, hi = int(np.floor(lo)), int(np.ceil(hi))
            bins = np.arange(lo - 0.5, hi + 1.5, 1.0)
        else:
            bins = np.linspace(lo, hi, 44)

        for key, colour, label in groups:
            d = g.loc[g.group == key, desc].dropna().to_numpy()
            d = d[(d >= lo) & (d <= hi)]
            if len(d) == 0:
                continue
            h, edges = np.histogram(d, bins=bins, density=True)
            centres = (edges[:-1] + edges[1:]) / 2
            is_ref = key == "binder"
            lw = 2.2 if is_ref else 1.6
            if discrete:
                ax.step(centres, h, where="mid", color=colour, lw=lw,
                        label=label, zorder=3 if is_ref else 2,
                        alpha=1.0 if is_ref else 0.9)
            else:
                ax.plot(centres, h, color=colour, lw=lw, label=label,
                        zorder=3 if is_ref else 2,
                        alpha=1.0 if is_ref else 0.9)
            if is_ref:
                ax.fill_between(centres, h, color=colour, alpha=0.07, zorder=1,
                                step="mid" if discrete else None)
        if discrete:
            ax.set_xticks(range(lo, hi + 1, max(1, (hi - lo) // 6)))
        ax.set_title(PRETTY.get(desc, desc), fontsize=9.5, color=INK,
                     loc="left", pad=6)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_axisbelow(True)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    leg = fig.legend(handles, labels, frameon=False, fontsize=8.5, ncol=4,
                     loc="lower center", bbox_to_anchor=(0.5, -0.005),
                     handletextpad=0.5, columnspacing=1.6)
    for t in leg.get_texts():
        t.set_color(INK_2)

    fig.suptitle("Binders resemble matched decoys, not approved drugs",
                 fontsize=11, color=INK, x=0.012, ha="left", y=0.985)
    fig.tight_layout(rect=(0, 0.055, 1, 0.955))
    out = FIGS / "fig2_distributions.png"
    fig.savefig(out, facecolor=SURFACE)
    plt.close(fig)
    print(f"  wrote {out.relative_to(ROOT)}")


def main() -> int:
    FIGS.mkdir(parents=True, exist_ok=True)
    need = [PROC / "core_comparison.csv", PROC / "comparison_groups.parquet"]
    for p in need:
        if not p.exists():
            print(f"  !! missing {p.relative_to(ROOT)}", file=sys.stderr)
            return 1
    figure_degradation(pd.read_csv(need[0]))
    figure_distributions(pd.read_parquet(need[1]))
    print("\n  Both figures also exist as tables: core_comparison.csv and")
    print("  degradation.csv, so nothing depends on colour being readable.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
