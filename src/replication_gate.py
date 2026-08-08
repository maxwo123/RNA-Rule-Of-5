"""
Replication gate: reproduce the published R-BIND versus approved-drugs comparison.

Run from the project root:

    uv run python src/replication_gate.py

WHAT THIS IS FOR
----------------
This is a go/no-go check on the pipeline, not a new result. Before any novel
comparison can be interpreted, the code has to reproduce an answer that is
already known. If it cannot, a genuine finding is indistinguishable from a
defect in the curation, and there is no way to tell which one is being looked
at.

THE TARGET
----------
Table S6 of the R-BIND 2.0 supporting information (Donlic et al., ACS Chem Biol
2022, 17, 1556-1566; doi 10.1021/acschembio.2c00224). It compares R-BIND (SM)
v2.0 against an "FDA 2020" library filtered to the R-BIND molecular-weight
range, n = 1,834, by Mann-Whitney U.

WHAT PASSING MEANS — AND WHAT IT CANNOT MEAN
--------------------------------------------
Exact agreement of means is NOT expected and is not the criterion. Two
deviations are unavoidable and are stated rather than hidden:

  1. The paper's FDA 2020 library is not distributed. This uses ChEMBL's
     approved-drug set instead: a different source, a different date, and
     different inclusion criteria.

  2. The published descriptors were computed in different software. RDKit's
     Crippen logP is not the same estimator, and systematic offsets of a few
     tenths of a log unit between implementations are ordinary.

So the gate is judged on **direction and significance**, which are robust to
both deviations, not on the numbers matching. A descriptor passes when the
sign of the difference matches the published sign and the significance verdict
agrees at alpha = 0.05.

A DECISION THIS FILE MAKES EXPLICIT
-----------------------------------
Descriptors are computed WITHOUT charge neutralisation. The published table
reports a mean total charge of 1.14 for R-BIND and 0.136 for its FDA set,
which is only obtainable from structures that still carry their charges.
Neutralising first, as the deduplication ladder does, would drive both to zero
and destroy the comparison. Both sets get the identical treatment; see
`curate.standardize_mol`.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
from scipy.stats import mannwhitneyu

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curate import LossLog, load_rbind_charged, standardize_mol  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"

# The paper filtered its FDA library to the molecular-weight range spanned by
# R-BIND (SM) v2.0 — 140 to 706 Da — before comparing. Same window here.
MW_MIN, MW_MAX = 140.0, 706.0


# --------------------------------------------------------------------------
# Published values, transcribed from Table S6
# --------------------------------------------------------------------------
# (descriptor, FDA mean, R-BIND mean, P value)
PUBLISHED = [
    ("MW",       349.0,  405.0,  0.001),
    ("HBA",        4.01,   4.61, 0.010),
    ("HBD",        1.77,   3.21, 0.001),
    ("LogP",       2.06,   1.66, 0.018),
    ("RotB",       5.24,   5.79, 0.329),
    ("tPSA",      79.7,  102.0,  0.001),
    ("N",          2.22,   5.13, 0.001),
    ("O",          3.33,   1.99, 0.001),
    ("Rings",      2.80,   3.96, 0.001),
    ("ArRings",    1.53,   3.23, 0.001),
    ("HetRings",   1.17,   2.26, 0.001),
    ("Fsp3",       0.453,  0.277, 0.001),
    ("nStereo",    2.123,  0.409, 0.001),
    ("ASA",      539.0,  646.0,  0.001),
    ("relPSA",     0.169,  0.186, 0.100),
    ("TC",         0.136,  1.14, 0.001),
]

# Four of the paper's twenty parameters are omitted because they cannot be
# reproduced faithfully, and guessing at them would put unverifiable numbers in
# a table whose whole purpose is verification.
NOT_REPRODUCIBLE = {
    "LogD": "pH-dependent; no RDKit equivalent",
    "SysRings": "'number of ring systems' not defined precisely enough to reimplement",
    "SysRR": "'ring complexity' not defined in the source",
    "VWSA": "van der Waals surface area; implementation-specific",
}


def descriptors(mol) -> dict[str, float]:
    """The 16 reproducible parameters, computed identically for every set."""
    tpsa = Descriptors.TPSA(mol)
    asa = rdMolDescriptors.CalcLabuteASA(mol)
    atoms = [a.GetSymbol() for a in mol.GetAtoms()]
    return {
        "MW": Descriptors.MolWt(mol),
        "HBA": Lipinski.NumHAcceptors(mol),
        "HBD": Lipinski.NumHDonors(mol),
        "LogP": Crippen.MolLogP(mol),
        "RotB": Lipinski.NumRotatableBonds(mol),
        "tPSA": tpsa,
        "N": atoms.count("N"),
        "O": atoms.count("O"),
        "Rings": rdMolDescriptors.CalcNumRings(mol),
        "ArRings": rdMolDescriptors.CalcNumAromaticRings(mol),
        "HetRings": rdMolDescriptors.CalcNumHeterocycles(mol),
        "Fsp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "nStereo": len(Chem.FindMolChiralCenters(
            mol, includeUnassigned=True, useLegacyImplementation=False)),
        "ASA": asa,
        "relPSA": tpsa / asa if asa else float("nan"),
        "TC": Chem.GetFormalCharge(mol),
    }


def build(frame: pd.DataFrame, label: str) -> pd.DataFrame:
    """Standardise a compound set and compute its descriptor table."""
    log = LossLog(dataset=label, n_input=len(frame))
    rows, seen = [], set()
    for _, r in frame.iterrows():
        # neutralize=False — see the module docstring. Applied to every set.
        mol = standardize_mol(r["smiles"], log, str(r["id"]), neutralize=False)
        if mol is None:
            continue
        try:
            key = Chem.MolToInchiKey(mol)
        except Exception:
            continue
        if key in seen:
            log.drop("duplicate structure (same InChIKey)")
            continue
        seen.add(key)
        rows.append({"id": r["id"], **descriptors(mol)})
    out = pd.DataFrame(rows)
    print(f"  {label:<26} {len(frame):>6,} in -> {len(out):>6,} unique "
          f"({log.n_dropped:,} dropped)")
    return out


def main() -> int:
    PROC.mkdir(parents=True, exist_ok=True)
    print("Building compound sets (identical treatment, charge retained)\n")

    rbind = build(load_rbind_charged(), "R-BIND (SM) v2.0")

    fda_path = RAW / "fda" / "chembl_approved.csv"
    if not fda_path.exists():
        print(f"\n  !! missing {fda_path.relative_to(ROOT)}", file=sys.stderr)
        print("     run: uv run python src/fetch_fda.py", file=sys.stderr)
        return 1
    fda_raw = pd.read_csv(fda_path)
    fda = build(fda_raw, "ChEMBL approved drugs")

    # Apply the paper's molecular-weight window to the reference set only,
    # exactly as the paper did.
    before = len(fda)
    fda = fda[(fda.MW >= MW_MIN) & (fda.MW <= MW_MAX)].reset_index(drop=True)
    print(f"\n  MW filter {MW_MIN:.0f}-{MW_MAX:.0f} Da applied to the reference set: "
          f"{before:,} -> {len(fda):,}   (paper: 2,022 -> 1,834)")
    print(f"  R-BIND observed MW range: {rbind.MW.min():.0f}-{rbind.MW.max():.0f} Da "
          f"(paper: 140-706)")

    rows = []
    for name, pub_fda, pub_rbind, pub_p in PUBLISHED:
        a, b = fda[name].dropna(), rbind[name].dropna()
        stat, p = mannwhitneyu(a, b, alternative="two-sided")
        obs_dir = "higher" if b.mean() > a.mean() else "lower"
        pub_dir = "higher" if pub_rbind > pub_fda else "lower"
        obs_sig, pub_sig = p < 0.05, pub_p < 0.05
        rows.append({
            "descriptor": name,
            "pub_FDA": pub_fda, "pub_RBIND": pub_rbind, "pub_P": pub_p,
            "obs_FDA": round(a.mean(), 3), "obs_RBIND": round(b.mean(), 3),
            "obs_P": p,
            "pub_direction": pub_dir, "obs_direction": obs_dir,
            "direction_matches": obs_dir == pub_dir,
            "significance_matches": obs_sig == pub_sig,
            "passes": (obs_dir == pub_dir) and (obs_sig == pub_sig),
        })
    res = pd.DataFrame(rows)

    w = 10
    print("\n" + "=" * 92)
    print("  REPLICATION GATE — published Table S6 vs recomputed")
    print("=" * 92)
    print(f"  {'descriptor':<10}{'pub FDA':>{w}}{'pub RBIND':>{w}}{'pub P':>{w}}"
          f"{'obs FDA':>{w}}{'obs RBIND':>{w}}{'obs P':>{w}}  {'verdict'}")
    print("  " + "-" * 88)
    for r in res.itertuples():
        pubp = "<0.001" if r.pub_P <= 0.001 else f"{r.pub_P:.3f}"
        obsp = "<0.001" if r.obs_P < 0.001 else f"{r.obs_P:.3f}"
        if r.passes:
            verdict = "pass"
        elif not r.direction_matches:
            verdict = f"DIRECTION ({r.pub_direction}->{r.obs_direction})"
        else:
            verdict = "SIGNIFICANCE"
        print(f"  {r.descriptor:<10}{r.pub_FDA:>{w}.3g}{r.pub_RBIND:>{w}.3g}{pubp:>{w}}"
              f"{r.obs_FDA:>{w}.3g}{r.obs_RBIND:>{w}.3g}{obsp:>{w}}  {verdict}")

    n_pass = int(res.passes.sum())
    print("  " + "-" * 88)
    print(f"  {n_pass}/{len(res)} descriptors reproduce direction and significance")
    print(f"  {int(res.direction_matches.sum())}/{len(res)} reproduce direction alone")

    # Which side deviates? This is what separates a pipeline defect from a
    # reference-set difference. A defect in curation would show up on the
    # R-BIND side, because that is the set this project standardises from the
    # same source files the authors used. A different reference library shows
    # up only on the FDA side.
    res["rbind_dev"] = (res.obs_RBIND - res.pub_RBIND).abs() / res.pub_RBIND.abs() * 100
    res["fda_dev"] = (res.obs_FDA - res.pub_FDA).abs() / res.pub_FDA.abs() * 100
    # ASA and relPSA use a different surface-area definition than the paper's,
    # which rescales both sides equally and would swamp the medians.
    scale = res.descriptor.isin(["ASA", "relPSA"])
    sub = res[~scale]
    print("\n  " + "=" * 88)
    print("  WHICH SIDE DEVIATES — pipeline defect, or different reference set?")
    print("  " + "=" * 88)
    print(f"  R-BIND side  median deviation from published: {sub.rbind_dev.median():>5.1f}%   "
          f"within 10%: {(sub.rbind_dev < 10).sum()}/{len(sub)}")
    print(f"  Reference side                              : {sub.fda_dev.median():>5.1f}%   "
          f"within 10%: {(sub.fda_dev < 10).sum()}/{len(sub)}")
    worst = sub.nlargest(3, "fda_dev")[["descriptor", "fda_dev"]]
    print("  largest reference-side gaps: " +
          ", ".join(f"{r.descriptor} {r.fda_dev:.0f}%" for r in worst.itertuples()))
    print(f"\n  ASA and relPSA deviate ~{res[scale].rbind_dev.min():.0f}%+ on BOTH sides:"
          " a surface-area definition")
    print("  difference in the descriptor itself, not in either compound set.")

    print(f"\n  Omitted, cannot be reproduced faithfully ({len(NOT_REPRODUCIBLE)} of the "
          f"paper's 20):")
    for k, why in NOT_REPRODUCIBLE.items():
        print(f"    {k:<10} {why}")

    res.to_csv(PROC / "replication_gate.csv", index=False)
    rbind.to_parquet(PROC / "rbind_descriptors.parquet", index=False)
    fda.to_parquet(PROC / "fda_descriptors.parquet", index=False)

    prov = json.loads((RAW / "fda" / "chembl_approved.provenance.json").read_text())
    print(f"\n  reference set: {prov['chembl_db_version']} "
          f"({prov['chembl_release_date']}), n = {len(fda):,} after MW filter")
    print(f"  wrote {(PROC / 'replication_gate.csv').relative_to(ROOT)}")

    print("\n  This is evidence for a judgement, not the judgement. A descriptor")
    print("  that fails may indicate a pipeline defect or a legitimate difference")
    print("  in reference set and descriptor implementation. Deciding which is the")
    print("  point of the gate.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
