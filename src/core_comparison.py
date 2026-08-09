"""
Step 5: the core comparison. This table is the paper.

Run from the project root:

    uv run python src/core_comparison.py

WHAT IT MEASURES
----------------
For every descriptor, how large is the difference between RNA binders and each
control group, and how much of that difference survives as the control gets
fairer:

  naive    approved drugs, as the published analyses used
  fair     compounds screened in the same experiment that bound nothing
  matched  property-matched, structurally dissimilar decoys from that pool

The degradation from naive to matched is the result. A difference that is real
should persist; a difference that was an artifact of comparing two unrelated
libraries should not.

WHY CLIFF'S DELTA AND NOT A P-VALUE
-----------------------------------
With 22,287 controls, almost any difference is statistically significant. A
p-value here answers a question nobody asked. Cliff's delta answers the useful
one: pick a binder and a control at random — how often is the binder higher?
Delta runs from -1 to +1, needs no assumption of normality, and does not
inflate with sample size.

  |d| < 0.147  negligible      0.33 - 0.474  medium
  0.147-0.33   small           > 0.474       large

Thresholds from Romano et al. 2006. P-values are still reported, corrected
across the panel by Benjamini-Hochberg, because reviewers expect them — but
the effect size is what the conclusions rest on.

WHAT WOULD FALSIFY H1
---------------------
H1 says the reported differences shrink substantially under a fair comparison.
It is falsified if effect sizes hold roughly constant across the three control
groups. That outcome is possible and would be reported.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, mannwhitneyu

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"

# The published claim rests on the first four. The rest are reported so that
# the panel is not cherry-picked, and are corrected for accordingly.
PANEL = ["Fsp3", "ArRings", "nStereo", "tPSA", "MW", "LogP", "HBA", "HBD",
         "RotB", "TC", "N", "O", "Rings", "HetRings"]

CONTROLS = [
    ("naive_approved_drugs", "naive: approved drugs"),
    ("fair_screened_nonbinders", "fair: same-screen non-binders"),
    ("matched_charge_controlled", "matched: property-matched decoys"),
]

N_BOOT = 2000
RNG = np.random.default_rng(20260809)  # fixed: results must be reproducible


def cliffs_delta(a: np.ndarray, b: np.ndarray) -> float:
    """
    Cliff's delta, computed from the Mann-Whitney U statistic.

    delta = 2U/(n1*n2) - 1 is exact and avoids the O(n1*n2) pairwise loop,
    which at these sample sizes would be 44 million comparisons per descriptor.
    Positive delta means group `a` tends to be higher.
    """
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    u = mannwhitneyu(a, b, alternative="two-sided", method="asymptotic").statistic
    return float(2.0 * u / (len(a) * len(b)) - 1.0)


def boot_ci(a: np.ndarray, b: np.ndarray, n_boot: int = N_BOOT) -> tuple[float, float]:
    """Percentile bootstrap interval for Cliff's delta."""
    na, nb = len(a), len(b)
    deltas = np.empty(n_boot)
    for i in range(n_boot):
        deltas[i] = cliffs_delta(a[RNG.integers(0, na, na)],
                                 b[RNG.integers(0, nb, nb)])
    return float(np.percentile(deltas, 2.5)), float(np.percentile(deltas, 97.5))


def magnitude(d: float) -> str:
    ad = abs(d)
    if ad < 0.147:
        return "negligible"
    if ad < 0.330:
        return "small"
    if ad < 0.474:
        return "medium"
    return "large"


def main() -> int:
    path = PROC / "comparison_groups.parquet"
    if not path.exists():
        print(f"  !! missing {path.relative_to(ROOT)}", file=sys.stderr)
        print("     run: uv run python src/matched_controls.py", file=sys.stderr)
        return 1
    g = pd.read_parquet(path)
    binders = g[g.group == "binder"]

    print(f"Binders: {len(binders):,}")
    for key, label in CONTROLS:
        print(f"  {label:<34} n = {len(g[g.group == key]):,}")
    print(f"\nCliff's delta, {N_BOOT:,} bootstrap resamples, "
          f"Benjamini-Hochberg across {len(PANEL)} descriptors x "
          f"{len(CONTROLS)} controls\n")

    rows = []
    for key, label in CONTROLS:
        ctrl = g[g.group == key]
        for desc in PANEL:
            a = binders[desc].dropna().to_numpy(dtype=float)
            b = ctrl[desc].dropna().to_numpy(dtype=float)
            d = cliffs_delta(a, b)
            lo, hi = boot_ci(a, b)
            p = mannwhitneyu(a, b, alternative="two-sided").pvalue
            rows.append({"control": label, "control_key": key, "descriptor": desc,
                         "binder_mean": round(a.mean(), 4),
                         "control_mean": round(b.mean(), 4),
                         "delta": round(d, 4), "ci_lo": round(lo, 4),
                         "ci_hi": round(hi, 4), "magnitude": magnitude(d),
                         "p_raw": p})
        print(f"  {label} done")

    res = pd.DataFrame(rows)
    res["p_adj"] = false_discovery_control(res.p_raw, method="bh")
    # An interval spanning zero means the direction itself is not established.
    res["ci_excludes_zero"] = (res.ci_lo * res.ci_hi) > 0

    w = 84
    print("\n" + "=" * w)
    print("  EFFECT SIZES BY CONTROL GROUP")
    print("=" * w)
    for key, label in CONTROLS:
        sub = res[res.control_key == key].reindex(
            res[res.control_key == key].delta.abs().sort_values(ascending=False).index)
        print(f"\n  {label}")
        print(f"    {'descriptor':<10}{'delta':>8}{'95% CI':>18}"
              f"{'magnitude':>13}{'p (BH)':>10}")
        print("    " + "-" * 60)
        for r in sub.itertuples():
            ci = f"[{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]"
            star = "" if r.ci_excludes_zero else "  CI spans 0"
            print(f"    {r.descriptor:<10}{r.delta:>+8.3f}{ci:>18}"
                  f"{r.magnitude:>13}{r.p_adj:>10.2e}{star}")

    # The degradation curve — the actual result.
    piv = res.pivot_table(index="descriptor", columns="control_key",
                          values="delta")
    piv = piv[[k for k, _ in CONTROLS]]
    piv.columns = ["naive", "fair", "matched"]
    piv["drop_naive_to_matched"] = (
        (piv["naive"].abs() - piv["matched"].abs()) / piv["naive"].abs() * 100)
    piv["survives"] = piv["matched"].abs() >= 0.147
    piv = piv.reindex(piv["naive"].abs().sort_values(ascending=False).index)

    print("\n" + "=" * w)
    print("  DEGRADATION — |delta| as the control group gets fairer")
    print("=" * w)
    print(f"  {'descriptor':<10}{'naive':>9}{'fair':>9}{'matched':>9}"
          f"{'shrinkage':>12}   verdict")
    print("  " + "-" * 72)
    for d, r in piv.iterrows():
        verdict = ("SURVIVES" if r.survives
                   else "collapses to negligible")
        print(f"  {d:<10}{r['naive']:>+9.3f}{r['fair']:>+9.3f}{r['matched']:>+9.3f}"
              f"{r['drop_naive_to_matched']:>11.0f}%   {verdict}")

    n_naive = int((res[res.control_key == CONTROLS[0][0]].delta.abs() >= 0.147).sum())
    n_matched = int((res[res.control_key == CONTROLS[2][0]].delta.abs() >= 0.147).sum())
    print("  " + "-" * 72)
    print(f"  non-negligible against approved drugs : {n_naive}/{len(PANEL)}")
    print(f"  non-negligible against matched decoys : {n_matched}/{len(PANEL)}")

    # How much of the shrinkage is library, and how much is properties?
    lib = (piv["naive"].abs() - piv["fair"].abs()).sum()
    prop = (piv["fair"].abs() - piv["matched"].abs()).sum()
    total = piv["naive"].abs().sum() - piv["matched"].abs().sum()
    if total > 0:
        print(f"\n  Of the total shrinkage in |delta| across the panel:")
        print(f"    {lib / total * 100:.0f}%  removed by comparing within the same "
              f"screening library")
        print(f"    {prop / total * 100:.0f}%  removed by property matching on top "
              f"of that")

    res.to_csv(PROC / "core_comparison.csv", index=False)
    piv.to_csv(PROC / "degradation.csv")
    print(f"\n  wrote {(PROC / 'core_comparison.csv').relative_to(ROOT)}")
    print(f"  wrote {(PROC / 'degradation.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
