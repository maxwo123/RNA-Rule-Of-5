"""
The published claim, tested directly: does R-BIND survive matched controls?

Run from the project root:

    uv run python src/rbind_matched.py

WHY THIS EXISTS SEPARATELY
--------------------------
Steps 4, 5 and 8 use ROBIN's RNA binders, because ROBIN supplies both a large
binder set and a same-experiment pool of non-binders to draw controls from.
But the published property claims are about R-BIND, not ROBIN. Reproducing
R-BIND's differences at the replication gate and then testing a *different*
set of binders under fair controls leaves the obvious question unanswered:
do R-BIND's own differences survive?

This answers it on the same 153 compounds the published analysis used.

WHAT THIS COMPARISON CANNOT HAVE
--------------------------------
There is no genuine "fair" control for R-BIND. Its compounds were curated from
the literature, not screened in one experiment, so no set of molecules exists
that was tested alongside them and found inactive. Only two of the three
control groups are therefore available:

    naive    approved drugs, as the published analysis used
    matched  decoys from ROBIN's screened non-binders, property-matched

The missing middle column is itself informative: it means any shrinkage seen
here is attributable to property matching alone, with no library effect
subtracted first. For ROBIN the library effect accounted for roughly
two-thirds of the total.

A LIMITATION TO STATE, NOT HIDE
-------------------------------
The decoy pool is a screening library. R-BIND compounds are literature-derived
and chemically less ordinary — heavier, more charged, more aromatic. If the
pool cannot supply close property matches, the matched comparison is weaker
than it looks, and the matching-quality table below is what shows that. It is
printed before any effect size.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import false_discovery_control, mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
from core_comparison import PANEL, boot_ci, cliffs_delta, magnitude  # noqa: E402
from curate import LossLog, load_rbind_charged, standardize_mol  # noqa: E402
from matched_controls import (LEFT_FREE, MATCH_ON, build_robin,  # noqa: E402
                              match_decoys, quality)
from replication_gate import descriptors  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"

_fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def build_rbind() -> pd.DataFrame:
    """R-BIND compounds with descriptors and fingerprints, charge retained."""
    raw = load_rbind_charged()
    log = LossLog(dataset="R-BIND", n_input=len(raw))
    rows, seen = [], set()
    for r in raw.itertuples():
        mol = standardize_mol(r.smiles, log, str(r.id), neutralize=False)
        if mol is None:
            continue
        key = Chem.MolToInchiKey(mol)
        if key in seen:
            continue
        seen.add(key)
        rows.append({"id": r.id, "inchikey": key,
                     "fp": _fpgen.GetFingerprint(mol), **descriptors(mol)})
    df = pd.DataFrame(rows)
    print(f"  R-BIND {len(raw)} -> {len(df)} unique compounds")
    return df


def main() -> int:
    print("Building compound sets\n")
    rbind = build_rbind()
    robin = build_robin()
    pool = robin[(~robin.binds_rna) & (robin.dna_hits == 0)].reset_index(drop=True)
    print(f"  decoy pool (ROBIN screened non-binders): {len(pool):,}")

    fda = pd.read_parquet(PROC / "fda_descriptors.parquet")
    print(f"  approved drugs (naive control):          {len(fda):,}")

    print("\nMatching decoys to R-BIND")
    decoys = match_decoys(rbind, pool, MATCH_ON, "decoys for R-BIND")

    q = pd.concat([quality(rbind, fda, "naive: approved drugs"),
                   quality(rbind, decoys, "matched: decoys")])
    print("\n" + "=" * 78)
    print("  MATCHING QUALITY — standardised difference from R-BIND")
    print("=" * 78)
    for name, sub in q.groupby("group", sort=False):
        print(f"\n  {name}")
        for r in sub.itertuples():
            tag = "matched" if r.matched_on else "free   "
            flag = "  <- POOR MATCH" if r.matched_on and abs(r.std_diff) > 0.25 else ""
            print(f"    {tag} {r.descriptor:<9} R-BIND {r.binders:>8.3f}   "
                  f"control {r.control:>8.3f}   std diff {r.std_diff:>7.3f}{flag}")

    poor = q[(q.group.str.startswith("matched")) & q.matched_on &
             (q.std_diff.abs() > 0.25)]
    if len(poor):
        print(f"\n  WARNING: {len(poor)} matched propert(y/ies) still differ by more")
        print("  than 0.25 SD. The screening pool cannot supply close enough decoys")
        print("  for R-BIND, and results below are correspondingly weaker.")

    rows = []
    for label, ctrl in [("naive: approved drugs", fda),
                        ("matched: decoys", decoys)]:
        for desc in PANEL:
            a = rbind[desc].dropna().to_numpy(float)
            b = ctrl[desc].dropna().to_numpy(float)
            d = cliffs_delta(a, b)
            lo, hi = boot_ci(a, b, n_boot=2000)
            p = mannwhitneyu(a, b, alternative="two-sided").pvalue
            rows.append({"control": label, "descriptor": desc,
                         "rbind_mean": round(a.mean(), 4),
                         "control_mean": round(b.mean(), 4),
                         "delta": round(d, 4), "ci_lo": round(lo, 4),
                         "ci_hi": round(hi, 4), "magnitude": magnitude(d),
                         "p_raw": p})
    res = pd.DataFrame(rows)
    res["p_adj"] = false_discovery_control(res.p_raw.to_numpy(), method="bh")

    print("\n" + "=" * 78)
    print("  EFFECT SIZES — R-BIND against each control")
    print("=" * 78)
    for label in res.control.unique():
        sub = res[res.control == label]
        sub = sub.reindex(sub.delta.abs().sort_values(ascending=False).index)
        print(f"\n  {label}")
        print(f"    {'descriptor':<10}{'delta':>9}{'95% CI':>20}{'magnitude':>13}"
              f"{'p (BH)':>11}")
        print("    " + "-" * 63)
        for r in sub.itertuples():
            ci = f"[{r.ci_lo:+.3f}, {r.ci_hi:+.3f}]"
            flag = "  <-" if abs(r.delta) >= 0.147 else ""
            print(f"    {r.descriptor:<10}{r.delta:>+9.3f}{ci:>20}"
                  f"{r.magnitude:>13}{r.p_adj:>11.1e}{flag}")

    piv = res.pivot_table(index="descriptor", columns="control", values="delta")
    piv = piv.reindex(piv["naive: approved drugs"].abs()
                      .sort_values(ascending=False).index)
    n_naive = int((res[res.control.str.startswith("naive")].delta.abs() >= 0.147).sum())
    n_match = int((res[res.control.str.startswith("matched")].delta.abs() >= 0.147).sum())

    print("\n" + "=" * 78)
    print("  DEGRADATION — R-BIND, naive to matched")
    print("=" * 78)
    print(f"  {'descriptor':<10}{'naive':>10}{'matched':>10}{'shrinkage':>12}")
    print("  " + "-" * 44)
    for d, r in piv.iterrows():
        a, b = r["naive: approved drugs"], r["matched: decoys"]
        drop = (abs(a) - abs(b)) / abs(a) * 100 if a else 0.0
        print(f"  {d:<10}{a:>+10.3f}{b:>+10.3f}{drop:>11.0f}%")
    print("  " + "-" * 44)
    print(f"  non-negligible vs approved drugs : {n_naive}/{len(PANEL)}")
    print(f"  non-negligible vs matched decoys : {n_match}/{len(PANEL)}")

    res.to_csv(PROC / "rbind_matched.csv", index=False)
    q.to_csv(PROC / "rbind_matching_quality.csv", index=False)
    print(f"\n  wrote {(PROC / 'rbind_matched.csv').relative_to(ROOT)}")
    print("\n  Note: no same-experiment control exists for R-BIND, so the "
          "library\n  effect that dominated the ROBIN analysis cannot be "
          "separated here.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
