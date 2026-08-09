"""
Step 7: evaluate the STaR rules, and resolve what their fourth criterion means.

Run from the project root:

    uv run python src/star_rules.py

THE RULES UNDER TEST
--------------------
A molecule passes if it meets at least 2 of 4 (Allen et al. 2024):

    logP                        >= 1.5
    molar refractivity          >= 130
    aromatic rings              >= 4
    relative polar surface area <= 0.30

THE PROBLEM WITH THE FOURTH CRITERION
-------------------------------------
"Relative polar surface area" is polar surface area divided by total surface
area — but which total surface area is never stated, and the answer is not a
detail. Measured here on approved drugs:

    TPSA / Labute ASA (a 2D approximation)   ~0.62
    TPSA / 3D solvent-accessible surface     ~0.21

The threshold is 0.30. Under the first convention almost nothing passes; under
the second almost everything does. The same rule, applied to the same molecule,
gives opposite answers depending on an unstated choice.

WHICH CONVENTION IS INTENDED
----------------------------
The R-BIND 2.0 supporting information reports relPSA means of 0.169 for its FDA
set and 0.186 for R-BIND, and an ASA of 539 for the FDA set. RDKit's Labute ASA
for the same kind of molecule is ~149; a 3D solvent-accessible surface is ~445.
The published figures are therefore on the 3D scale, not the Labute scale, and
the 2D approximation is wrong by a factor of about three.

This script computes both and reports the rule's performance under each, since
demonstrating that a published rule is not reproducible from its own definition
is a result in itself.

WHAT ENRICHMENT MEANS
---------------------
Enrichment factor is how many more binders the rule selects than picking at
random. EF = 1.0 is useless. EF < 1.0 is worse than useless. The comparison
group decides the answer, which is the whole point of this project — so the
rule is evaluated against all three.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, rdFreeSASA, rdMolDescriptors

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curate import LossLog, standardize_mol  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"

RNG = np.random.default_rng(20260809)
N_BOOT = 2000


def sasa_3d(mol) -> float | None:
    """3D solvent-accessible surface area from a single optimised conformer."""
    try:
        mh = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mh, randomSeed=42, maxAttempts=50) != 0:
            return None
        AllChem.MMFFOptimizeMolecule(mh, maxIters=200)
        return float(rdFreeSASA.CalcSASA(mh, rdFreeSASA.classifyAtoms(mh)))
    except Exception:
        return None


def star_pass(row: pd.Series, relpsa_col: str) -> bool:
    """At least 2 of the 4 criteria."""
    met = 0
    met += row["LogP"] >= 1.5
    met += row["MolMR"] >= 130
    met += row["ArRings"] >= 4
    rp = row[relpsa_col]
    met += (rp <= 0.30) if pd.notna(rp) else False
    return met >= 2


def lipinski_pass(row: pd.Series) -> bool:
    return sum([row["MW"] <= 500, row["LogP"] <= 5,
                row["HBD"] <= 5, row["HBA"] <= 10]) >= 3


def enrichment(selected: np.ndarray, is_binder: np.ndarray) -> float:
    """How many more binders the rule picks than chance would."""
    if selected.sum() == 0:
        return float("nan")
    return float((is_binder[selected].mean()) / is_binder.mean())


def boot_ef(selected: np.ndarray, is_binder: np.ndarray) -> tuple[float, float]:
    n = len(is_binder)
    out = np.empty(N_BOOT)
    for i in range(N_BOOT):
        idx = RNG.integers(0, n, n)
        out[i] = enrichment(selected[idx], is_binder[idx])
    out = out[~np.isnan(out)]
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


def main() -> int:
    path = PROC / "comparison_groups.parquet"
    if not path.exists():
        print(f"  !! missing {path.relative_to(ROOT)}", file=sys.stderr)
        return 1
    g = pd.read_parquet(path)

    # Molar refractivity and 3D surface area are not in the stored table, so
    # structures are rebuilt. Same ladder, same settings, every compound.
    print("Recomputing structures for molar refractivity and 3D surface area")
    print("(3D embedding is slow; roughly 50 ms per molecule)\n")

    need = g[g.group.isin(["binder", "naive_approved_drugs",
                           "matched_charge_controlled"])].copy()
    src = {}
    robin = pd.read_csv(RAW / "robin" / "SMM_Target_Hits.csv")
    src.update(dict(zip(robin["Name"].astype(str), robin["Smile"])))
    fda = pd.read_csv(RAW / "fda" / "chembl_approved.csv")
    src.update(dict(zip(fda["id"].astype(str), fda["smiles"])))

    log = LossLog(dataset="star")
    mr, rp2d, rp3d = [], [], []
    for i, ident in enumerate(need["id"].astype(str)):
        if i and i % 2000 == 0:
            print(f"  {i:,}/{len(need):,}")
        smi = src.get(ident)
        mol = standardize_mol(smi, log, ident, neutralize=False) if smi else None
        if mol is None:
            mr.append(np.nan); rp2d.append(np.nan); rp3d.append(np.nan)
            continue
        tpsa = Descriptors.TPSA(mol)
        mr.append(Crippen.MolMR(mol))
        lab = rdMolDescriptors.CalcLabuteASA(mol)
        rp2d.append(tpsa / lab if lab else np.nan)
        s = sasa_3d(mol)
        rp3d.append(tpsa / s if s else np.nan)
    need["MolMR"] = mr
    need["relPSA_2d"] = rp2d
    need["relPSA_3d"] = rp3d
    need = need.dropna(subset=["MolMR"])

    print(f"\n  usable: {len(need):,}")
    print(f"  relPSA (2D, TPSA/Labute) mean : {need.relPSA_2d.mean():.3f}")
    print(f"  relPSA (3D, TPSA/SASA)   mean : {need.relPSA_3d.mean():.3f}")
    print(f"  published relPSA (Table S6)   : 0.169 FDA / 0.186 R-BIND")
    print(f"\n  fraction passing the <= 0.30 criterion:")
    print(f"    under 2D convention: {(need.relPSA_2d <= 0.30).mean()*100:>5.1f}%")
    print(f"    under 3D convention: {(need.relPSA_3d <= 0.30).mean()*100:>5.1f}%")
    print("    ^ the same criterion, opposite verdicts")

    comparisons = [
        ("vs approved drugs (naive)", "naive_approved_drugs"),
        ("vs matched decoys", "matched_charge_controlled"),
    ]

    rows = []
    for conv in ("relPSA_2d", "relPSA_3d"):
        need[f"star_{conv}"] = need.apply(lambda r: star_pass(r, conv), axis=1)
    need["lipinski"] = need.apply(lipinski_pass, axis=1)

    print("\n" + "=" * 80)
    print("  ENRICHMENT — how many more binders than random selection")
    print("=" * 80)
    for label, ctrl in comparisons:
        sub = need[need.group.isin(["binder", ctrl])]
        y = (sub.group == "binder").to_numpy()
        print(f"\n  {label}   ({y.sum():,} binders, {(~y).sum():,} controls)")
        print(f"    {'rule':<28}{'selected':>10}{'EF':>8}{'95% CI':>18}")
        print("    " + "-" * 62)
        for name, sel in [
            ("STaR (2D relPSA)", sub["star_relPSA_2d"].to_numpy()),
            ("STaR (3D relPSA)", sub["star_relPSA_3d"].to_numpy()),
            ("Lipinski (>=3 of 4)", sub["lipinski"].to_numpy()),
            ("random baseline", RNG.random(len(sub)) < 0.5),
        ]:
            ef = enrichment(sel, y)
            lo, hi = boot_ef(sel, y)
            ci = f"[{lo:.2f}, {hi:.2f}]"
            useful = "" if lo > 1.0 else "   CI includes random"
            print(f"    {name:<28}{sel.sum():>10,}{ef:>8.2f}{ci:>18}{useful}")
            rows.append({"comparison": label, "rule": name,
                         "n_selected": int(sel.sum()), "EF": round(ef, 3),
                         "ci_lo": round(lo, 3), "ci_hi": round(hi, 3)})

    pd.DataFrame(rows).to_csv(PROC / "star_rules.csv", index=False)
    need[["id", "group", "MolMR", "relPSA_2d", "relPSA_3d",
          "star_relPSA_2d", "star_relPSA_3d", "lipinski"]].to_parquet(
        PROC / "star_descriptors.parquet", index=False)
    print(f"\n  wrote {(PROC / 'star_rules.csv').relative_to(ROOT)}")
    print("\n  An EF whose interval includes 1.0 is not distinguishable from")
    print("  picking compounds at random.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
