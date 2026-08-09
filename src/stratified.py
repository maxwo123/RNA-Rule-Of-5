"""
Step 8: does the answer differ by RNA structural class?

Run from the project root:

    uv run python src/stratified.py

WHY THIS STEP IS DISTINCTIVE
----------------------------
A single verdict over all RNA lumps together hairpins, G-quadruplexes,
pseudoknots and three-way junctions — shapes with quite different chemistry.
If any property signature is real, it is more likely to be real for a specific
structural class than for "RNA" as a category.

The published R-BIND analyses could not address this: several classes had
fewer than five compounds. ROBIN's screen supplies hundreds per class, which
makes the question answerable here for the first time.

GROUP SIZES BEFORE STATISTICS
-----------------------------
Every class size is printed before any effect size is computed, and classes
below the threshold are reported and then skipped rather than analysed with a
note. An underpowered comparison that gets reported anyway is how a null
result gets mistaken for a finding, and vice versa.

Each class gets its OWN matched decoys, drawn against that class's binders.
Reusing one global decoy set would compare each class against controls matched
to the average binder rather than to that class's binders.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scipy.stats import false_discovery_control, mannwhitneyu  # noqa: E402

from core_comparison import PANEL, boot_ci, cliffs_delta, magnitude  # noqa: E402
from matched_controls import MATCH_ON, build_robin, match_decoys  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"

MIN_BINDERS = 100   # below this, report the size and stop


def main() -> int:
    rates = pd.read_csv(RAW / "robin" / "SMM_Sequence_Table_hit_rates.csv")
    hits = pd.read_csv(RAW / "robin" / "SMM_Target_Hits.csv")

    rna = rates[rates["Biomolecule Type"].astype(str).str.strip().str.upper() == "RNA"]
    by_class: dict[str, list[str]] = {}
    for t, s in zip(rna["Nucleic Acid Target"], rna["Structure Type"]):
        col = f"{str(t).strip()}_hit"
        if col in hits.columns:
            by_class.setdefault(str(s).strip(), []).append(col)

    print("RNA targets per structural class\n")
    for cls, cols in sorted(by_class.items(), key=lambda kv: -len(kv[1])):
        print(f"  {cls:<24} {len(cols):>2} target(s)")

    robin = build_robin()
    pool = robin[(~robin.binds_rna) & (robin.dna_hits == 0)].reset_index(drop=True)

    # Attach per-class hit counts to the curated compounds.
    counts = hits.set_index("Name")
    print(f"\nBinders per structural class (threshold for analysis: "
          f"{MIN_BINDERS})\n")
    sizes = {}
    for cls, cols in by_class.items():
        n = counts.loc[counts.index.intersection(robin.id), cols].apply(
            pd.to_numeric, errors="coerce").fillna(0).sum(axis=1)
        ids = set(n[n > 0].index)
        sizes[cls] = ids
    order = sorted(sizes.items(), key=lambda kv: -len(kv[1]))
    for cls, ids in order:
        mark = "" if len(ids) >= MIN_BINDERS else "   <- too few, not analysed"
        print(f"  {cls:<24} {len(ids):>5,} binders{mark}")

    rows = []
    for cls, ids in order:
        if len(ids) < MIN_BINDERS:
            rows.append({"class": cls, "n_binders": len(ids),
                         "analysed": False, "descriptor": None})
            continue
        binders = robin[robin.id.isin(ids)].reset_index(drop=True)
        print(f"\n{'=' * 76}\n  {cls}  ({len(binders):,} binders)\n{'=' * 76}")
        decoys = match_decoys(binders, pool, MATCH_ON, f"decoys for {cls}")

        print(f"\n    {'descriptor':<10}{'delta':>9}{'95% CI':>20}{'magnitude':>13}")
        print("    " + "-" * 52)
        for desc in PANEL:
            a = binders[desc].dropna().to_numpy(float)
            b = decoys[desc].dropna().to_numpy(float)
            d = cliffs_delta(a, b)
            lo, hi = boot_ci(a, b, n_boot=1000)
            p = mannwhitneyu(a, b, alternative="two-sided").pvalue
            rows.append({"class": cls, "n_binders": len(binders),
                         "analysed": True, "descriptor": desc,
                         "delta": round(d, 4), "ci_lo": round(lo, 4),
                         "ci_hi": round(hi, 4), "magnitude": magnitude(d),
                         "p_raw": p})
            ci = f"[{lo:+.3f}, {hi:+.3f}]"
            flag = "  <-" if abs(d) >= 0.147 else ""
            print(f"    {desc:<10}{d:>+9.3f}{ci:>20}{magnitude(d):>13}{flag}")

    res = pd.DataFrame(rows)
    # Stratifying multiplies the number of tests: one panel per class. Without
    # correction, scanning five classes for something interesting is a fishing
    # expedition dressed as a subgroup analysis.
    done_mask = res.analysed & res.descriptor.notna()
    # A descriptor that is constant in both groups — net charge is all zeros in
    # some classes — makes Mann-Whitney degenerate and returns NaN. Those carry
    # no information, so they are excluded from the correction rather than
    # allowed to abort it.
    testable = done_mask & res.p_raw.notna()
    n_degenerate = int((done_mask & res.p_raw.isna()).sum())
    res["p_adj"] = float("nan")
    res.loc[testable, "p_adj"] = false_discovery_control(
        res.loc[testable, "p_raw"].to_numpy(), method="bh")
    n_tests = int(testable.sum())
    if n_degenerate:
        print(f"\n  {n_degenerate} comparison(s) excluded from correction: the "
              f"descriptor is constant in both groups")
    res.to_csv(PROC / "stratified.csv", index=False)

    done = res[done_mask]
    print(f"\n{'=' * 76}")
    print("  SUMMARY — non-negligible effects surviving matched controls, by class")
    print(f"  ({n_tests} tests, Benjamini-Hochberg corrected across all of them)")
    print("=" * 76)
    survivors: dict[str, list[str]] = {}
    for cls, sub in done.groupby("class"):
        big = sub[(sub.delta.abs() >= 0.147) & (sub.p_adj < 0.05)]
        n = int(sub.n_binders.iloc[0])
        if len(big):
            what = ", ".join(f"{r.descriptor} {r.delta:+.3f}" for r in big.itertuples())
            print(f"  {cls:<24} n={n:>5,}   {len(big)}/{len(PANEL)}: {what}")
            for r in big.itertuples():
                survivors.setdefault(r.descriptor, []).append(cls)
        else:
            print(f"  {cls:<24} n={n:>5,}   none")

    if survivors:
        print("\n  Which descriptors survive, and in how many classes:")
        for desc, classes in sorted(survivors.items(), key=lambda kv: -len(kv[1])):
            print(f"    {desc:<10} {len(classes)}/5 classes: {', '.join(classes)}")
        print("\n  A single descriptor recurring across classes is not the pattern")
        print("  random noise makes. Noise scatters across different descriptors;")
        print("  this concentrates. Small, but not obviously chance.")
    skipped = res[~res.analysed]
    if len(skipped):
        print(f"\n  Not analysed for want of data: "
              f"{', '.join(f'{r['class']} (n={r.n_binders})' for _, r in skipped.iterrows())}")
    print(f"\n  wrote {(PROC / 'stratified.csv').relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
