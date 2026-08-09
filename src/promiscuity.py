"""
Step 6: does general stickiness explain the signal?

Run from the project root:

    uv run python src/promiscuity.py

THE OBJECTION THIS CLOSES
-------------------------
A reviewer will ask whether "RNA binders" are simply promiscuous compounds
that stick to everything, in which case any property difference would be about
general stickiness rather than RNA recognition.

Two forms of the objection, and they are not equally answerable here:

  narrow   binds many targets within THIS screen. Fully checkable from ROBIN.
  broad    active across unrelated assays elsewhere. Needs external bioassay
           data; see fetch_pubchem_activity.py. The more useful half, and the
           one this project can say least about.

WHAT WOULD CHANGE THE CONCLUSION
--------------------------------
If restricting to selective binders — those hitting one or two RNA targets —
substantially shrank the effect sizes, promiscuity would be a real confounder
and would need promoting from a robustness paragraph to a main analysis. The
scouting run suggested it does not. This checks properly.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from core_comparison import PANEL, boot_ci, cliffs_delta, magnitude  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"

SELECTIVE_MAX = 2   # hits this many RNA targets or fewer


def main() -> int:
    path = PROC / "comparison_groups.parquet"
    if not path.exists():
        print(f"  !! missing {path.relative_to(ROOT)}", file=sys.stderr)
        return 1
    g = pd.read_parquet(path)
    binders = g[g.group == "binder"].copy()
    decoys = g[g.group == "matched_charge_controlled"]

    print("How many RNA targets does each binder hit?\n")
    dist = binders.rna_hits.value_counts().sort_index()
    total = len(binders)
    for n, c in dist.items():
        bar = "#" * int(60 * c / dist.max())
        print(f"  {int(n):>2} target(s): {c:>5,}  ({100*c/total:>4.1f}%)  {bar}")

    selective = binders[binders.rna_hits <= SELECTIVE_MAX]
    promisc = binders[binders.rna_hits > 5]
    print(f"\n  selective (<= {SELECTIVE_MAX} targets): {len(selective):,} "
          f"({100*len(selective)/total:.1f}%)")
    print(f"  promiscuous (> 5 targets)  : {len(promisc):,} "
          f"({100*len(promisc)/total:.1f}%)")

    print(f"\nRe-running the matched comparison on selective binders only\n")
    print(f"  {'descriptor':<10}{'all binders':>13}{'selective':>12}"
          f"{'95% CI (selective)':>22}{'magnitude':>13}")
    print("  " + "-" * 70)
    rows = []
    for desc in PANEL:
        b_all = binders[desc].dropna().to_numpy(float)
        b_sel = selective[desc].dropna().to_numpy(float)
        c = decoys[desc].dropna().to_numpy(float)
        d_all = cliffs_delta(b_all, c)
        d_sel = cliffs_delta(b_sel, c)
        lo, hi = boot_ci(b_sel, c, n_boot=1000)
        rows.append({"descriptor": desc, "delta_all": round(d_all, 4),
                     "delta_selective": round(d_sel, 4),
                     "ci_lo": round(lo, 4), "ci_hi": round(hi, 4),
                     "magnitude_selective": magnitude(d_sel),
                     "n_selective": len(b_sel)})
        ci = f"[{lo:+.3f}, {hi:+.3f}]"
        print(f"  {desc:<10}{d_all:>+13.3f}{d_sel:>+12.3f}{ci:>22}"
              f"{magnitude(d_sel):>13}")

    res = pd.DataFrame(rows)
    # Not named "shift": DataFrame.shift is a method, so res.shift would return
    # the method rather than the column and compare a method against a float.
    res["delta_shift"] = (res.delta_selective.abs() - res.delta_all.abs())
    worse = int((res["delta_shift"] > 0.05).sum())
    better = int((res["delta_shift"] < -0.05).sum())
    nonneg = int((res.delta_selective.abs() >= 0.147).sum())

    print("  " + "-" * 70)
    print(f"  descriptors where removing promiscuous binders made the effect "
          f"LARGER: {worse}")
    print(f"  ... made it smaller: {better}")
    print(f"  non-negligible among selective binders: {nonneg}/{len(PANEL)}")

    if nonneg == 0 and worse == 0:
        print("\n  Promiscuity does not explain the signal, because after removing")
        print("  promiscuous binders there is still no signal to explain. This stays")
        print("  a robustness paragraph rather than a main analysis.")

    print("\n  UNTESTED: the broad form. Whether these compounds are frequent")
    print("  hitters across unrelated assays elsewhere is not answerable from")
    print("  ROBIN alone, and is a stated limitation until external bioassay")
    print("  data is added.")

    res.to_csv(PROC / "promiscuity.csv", index=False)
    print(f"\n  wrote {(PROC / 'promiscuity.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
