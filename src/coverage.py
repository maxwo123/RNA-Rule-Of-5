"""
Does the decoy pool contain molecules like the binders at all?

Run from the project root:

    uv run python src/coverage.py

WHY THIS IS NECESSARY
---------------------
A matched-control analysis silently assumes the control pool contains compounds
resembling the binders. When it does not, the matching algorithm still returns
its nearest available candidates, the analysis still produces effect sizes, and
nothing in the output announces that the comparison was never valid.

This measures the assumption directly, before any effect size is trusted: how
far is each binder from the nearest compound in the pool, in the same z-scored
property space the matching uses?

WHAT IT ESTABLISHES HERE
------------------------
ROBIN's binders sit inside the pool — unsurprising, since the pool is the rest
of the same screen. R-BIND's compounds do not. The matched comparison is
therefore valid for one binder set and not the other, and the R-BIND result
must be reported as untestable rather than as a null.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from matched_controls import MATCH_ON, build_robin  # noqa: E402
from rbind_matched import build_rbind  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"

CLOSE = 0.5   # a decoy further than this is not a property match


def main() -> int:
    rbind = build_rbind()
    robin = build_robin()
    pool = robin[(~robin.binds_rna) & (robin.dna_hits == 0)].reset_index(drop=True)
    robin_binders = robin[robin.binds_rna].reset_index(drop=True)

    mu = pool[MATCH_ON].mean()
    sd = pool[MATCH_ON].std().replace(0, 1.0)
    tree = cKDTree(((pool[MATCH_ON] - mu) / sd).to_numpy())

    print("\nDistance from each binder to its nearest pool compound")
    print("(z-scored over the six matched properties; lower is better covered)\n")
    print(f"  {'binder set':<22}{'median':>9}{'90th pct':>10}{'max':>9}"
          f"{f'within {CLOSE} SD':>16}")
    print("  " + "-" * 66)
    rows = []
    for name, df in [("ROBIN RNA binders", robin_binders),
                     ("R-BIND compounds", rbind)]:
        d, _ = tree.query(((df[MATCH_ON] - mu) / sd).to_numpy(), k=1, workers=-1)
        rows.append({"binder_set": name, "n": len(df),
                     "median_nn": round(float(np.median(d)), 4),
                     "p90_nn": round(float(np.percentile(d, 90)), 4),
                     "max_nn": round(float(d.max()), 4),
                     "frac_within": round(float((d < CLOSE).mean()), 4)})
        print(f"  {name:<22}{np.median(d):>9.3f}{np.percentile(d, 90):>10.3f}"
              f"{d.max():>9.3f}{(d < CLOSE).mean() * 100:>15.0f}%")

    print("\nWhere the pool runs out — per-property coverage of R-BIND\n")
    print(f"  {'property':<9}{'R-BIND (5-95 pct)':>22}{'pool (1-99 pct)':>20}"
          f"{'R-BIND outside':>17}")
    print("  " + "-" * 68)
    cov = []
    for c in MATCH_ON:
        lo, hi = rbind[c].quantile([0.05, 0.95])
        plo, phi = pool[c].quantile([0.01, 0.99])
        out = float(((rbind[c] < plo) | (rbind[c] > phi)).mean())
        cov.append({"property": c, "rbind_p5": round(float(lo), 3),
                    "rbind_p95": round(float(hi), 3),
                    "pool_p1": round(float(plo), 3),
                    "pool_p99": round(float(phi), 3),
                    "frac_rbind_outside": round(out, 4)})
        flag = "  <-" if out > 0.15 else ""
        print(f"  {c:<9}{f'{lo:.2f} to {hi:.2f}':>22}"
              f"{f'{plo:.2f} to {phi:.2f}':>20}{out * 100:>16.0f}%{flag}")

    pd.DataFrame(rows).to_csv(PROC / "coverage_nn.csv", index=False)
    pd.DataFrame(cov).to_csv(PROC / "coverage_by_property.csv", index=False)
    print(f"\n  wrote {(PROC / 'coverage_nn.csv').relative_to(ROOT)}")
    print(f"  wrote {(PROC / 'coverage_by_property.csv').relative_to(ROOT)}")
    print("\n  A binder set whose members mostly sit outside the pool cannot be")
    print("  given matched controls from it. Effect sizes computed against such")
    print("  'decoys' measure the coverage gap, not the biology.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
