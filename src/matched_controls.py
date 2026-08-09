"""
Step 4: build the three comparison groups, including property-matched decoys.

Run from the project root:

    uv run python src/matched_controls.py

Writes data/processed/comparison_groups.parquet — every compound in the study
with the group it belongs to — plus a summary of how well the matching worked.

THE POINT OF THIS STEP
----------------------
The published analyses compared RNA binders against FDA-approved drugs. Those
two sets differ for many reasons that have nothing to do with RNA, so a
difference between them cannot be attributed to RNA recognition. This builds
progressively fairer comparisons so that the *degradation* across them can be
measured:

  naive    approved drugs, as the original analyses used
  fair     compounds screened in the SAME experiment that bound nothing
  matched  decoys drawn from that screened pool and selected to resemble each
           binder on basic properties, while being structurally different

Anything that survives the third comparison cannot be explained by the matched
properties, nor by which library a compound came from.

THE MATCHING SCHEME IS PRE-SPECIFIED
------------------------------------
Fixed on 2026-08-09 before any result here was computed; see the decision
record in docs/01-project-plan.md.

  matched on   MW, logP, HBA, HBD, rotatable bonds, net charge  (DUD-E
               convention, Mysinger et al., J Med Chem 2012, 55, 6582)
  left free    fraction sp3, aromatic rings, stereocentres, TPSA

Leaving the shape descriptors free is deliberate: they carry the field's
central structural claim, and matching on them would define it out of
existence.

STRUCTURAL DISSIMILARITY IS PART OF THE DEFINITION
--------------------------------------------------
A decoy must be *property-similar* but *structurally dissimilar*. Without the
second condition the nearest non-binder to a binder is often a close analogue,
and a close analogue that fails to bind is not a control — it is a negative
result about that scaffold. Candidates above a Tanimoto of 0.35 on ECFP4 are
therefore rejected.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curate import LossLog, standardize_mol  # noqa: E402
from replication_gate import descriptors  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"

MATCH_ON = ["MW", "LogP", "HBA", "HBD", "RotB", "TC"]
LEFT_FREE = ["Fsp3", "ArRings", "nStereo", "tPSA"]

TANIMOTO_MAX = 0.35   # above this a "decoy" is a close analogue, not a control
DECOYS_PER_BINDER = 5
CANDIDATE_POOL = 200  # nearest neighbours to consider before similarity filter

_fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def build_robin() -> pd.DataFrame:
    """Curate ROBIN and label each compound binder / non-binder / excluded."""
    hits = pd.read_csv(RAW / "robin" / "SMM_Target_Hits.csv")
    rates = pd.read_csv(RAW / "robin" / "SMM_Sequence_Table_hit_rates.csv")

    def targets(kind: str) -> list[str]:
        return [t.strip() for t, b in zip(rates["Nucleic Acid Target"],
                                          rates["Biomolecule Type"])
                if str(b).strip().upper() == kind]

    rna = [c for c in (t + "_hit" for t in targets("RNA")) if c in hits.columns]
    dna = [c for c in (t + "_hit" for t in targets("DNA")) if c in hits.columns]
    hits["rna_hits"] = hits[rna].apply(pd.to_numeric, errors="coerce").sum(axis=1)
    hits["dna_hits"] = hits[dna].apply(pd.to_numeric, errors="coerce").sum(axis=1)
    hits["binds_rna"] = hits.rna_hits > 0

    log = LossLog(dataset="ROBIN", n_input=len(hits))
    rows = []
    for r in hits.itertuples():
        # neutralize=False: net charge is one of the matched properties, so it
        # must survive standardisation. Applied identically to every compound.
        mol = standardize_mol(r.Smile, log, str(r.Name), neutralize=False)
        if mol is None:
            continue
        try:
            key = Chem.MolToInchiKey(mol)
        except Exception:
            continue
        rows.append({"id": r.Name, "inchikey": key, "binds_rna": r.binds_rna,
                     "rna_hits": r.rna_hits, "dna_hits": r.dna_hits,
                     "fp": _fpgen.GetFingerprint(mol), **descriptors(mol)})
    df = pd.DataFrame(rows)

    # Drop the compounds whose duplicate library entries disagree on binding.
    # Rule fixed in data/raw/PROVENANCE.md before any comparison was run.
    conflict = (df.groupby("inchikey")["binds_rna"].nunique() > 1)
    bad = set(conflict[conflict].index)
    n_rows, n_cpd = int(df.inchikey.isin(bad).sum()), len(bad)
    df = df[~df.inchikey.isin(bad)]

    df = df.sort_values("id", kind="stable").drop_duplicates("inchikey")
    df = df.reset_index(drop=True)
    print(f"  ROBIN {len(hits):,} rows -> {len(df):,} unique compounds")
    print(f"     excluded for conflicting duplicate labels: {n_cpd} compounds "
          f"({n_rows} library entries)")
    return df


def match_decoys(binders: pd.DataFrame, pool: pd.DataFrame,
                 match_on: list[str], label: str) -> pd.DataFrame:
    """
    For each binder, find property-similar but structurally dissimilar decoys.

    Distance is Euclidean in z-scored property space, with the scaling taken
    from the pool so that no single wide-ranging descriptor (molecular weight,
    typically) dominates the others.
    """
    mu = pool[match_on].mean()
    sd = pool[match_on].std().replace(0, 1.0)
    P = ((pool[match_on] - mu) / sd).to_numpy()
    B = ((binders[match_on] - mu) / sd).to_numpy()

    tree = cKDTree(P)
    k = min(CANDIDATE_POOL, len(pool))
    _, idx = tree.query(B, k=k, workers=-1)

    pool_fp = pool["fp"].tolist()
    chosen, too_similar, short = [], 0, 0
    for i, cand in enumerate(idx):
        bfp = binders["fp"].iloc[i]
        sims = DataStructs.BulkTanimotoSimilarity(bfp, [pool_fp[j] for j in cand])
        picked = 0
        for j, s in zip(cand, sims):
            if s > TANIMOTO_MAX:
                too_similar += 1
                continue
            chosen.append({"decoy_idx": int(j), "for_binder": binders["id"].iloc[i],
                           "tanimoto": round(float(s), 3)})
            picked += 1
            if picked >= DECOYS_PER_BINDER:
                break
        if picked < DECOYS_PER_BINDER:
            short += 1

    sel = pd.DataFrame(chosen)
    out = pool.iloc[sel.decoy_idx].copy().reset_index(drop=True)
    out["for_binder"] = sel.for_binder.values
    out["tanimoto"] = sel.tanimoto.values
    print(f"  {label:<28} {len(out):,} decoys for {len(binders):,} binders "
          f"({out.inchikey.nunique():,} unique)")
    print(f"     rejected as too similar (T > {TANIMOTO_MAX}): {too_similar:,}"
          f"   binders short of {DECOYS_PER_BINDER}: {short:,}")
    return out


def quality(binders: pd.DataFrame, group: pd.DataFrame, name: str) -> pd.DataFrame:
    """How closely does each group resemble the binders, property by property?"""
    rows = []
    for d in MATCH_ON + LEFT_FREE:
        b, g = binders[d].mean(), group[d].mean()
        pooled = np.sqrt((binders[d].var() + group[d].var()) / 2)
        rows.append({"group": name, "descriptor": d,
                     "matched_on": d in MATCH_ON,
                     "binders": round(b, 3), "control": round(g, 3),
                     "std_diff": round((b - g) / pooled, 3) if pooled else 0.0})
    return pd.DataFrame(rows)


def main() -> int:
    PROC.mkdir(parents=True, exist_ok=True)
    print("Building comparison groups\n")

    robin = build_robin()
    binders = robin[robin.binds_rna].reset_index(drop=True)
    # A fair control must have bound nothing at all — a DNA binder is not a
    # clean negative for an RNA question.
    pool = robin[(~robin.binds_rna) & (robin.dna_hits == 0)].reset_index(drop=True)
    print(f"  binders (>=1 RNA target)      {len(binders):,}")
    print(f"  screened non-binders (pool)   {len(pool):,}")

    fda_path = PROC / "fda_descriptors.parquet"
    if not fda_path.exists():
        print(f"\n  !! missing {fda_path.relative_to(ROOT)}", file=sys.stderr)
        print("     run: uv run python src/replication_gate.py", file=sys.stderr)
        return 1
    fda = pd.read_parquet(fda_path)
    print(f"  approved drugs (naive control) {len(fda):,}")

    print("\nMatching decoys")
    matched = match_decoys(binders, pool, MATCH_ON, "matched (charge controlled)")
    no_charge = [d for d in MATCH_ON if d != "TC"]
    matched_free = match_decoys(binders, pool, no_charge, "matched (charge free)")

    q = pd.concat([
        quality(binders, fda, "naive: approved drugs"),
        quality(binders, pool, "fair: screened non-binders"),
        quality(binders, matched, "matched: charge controlled"),
        quality(binders, matched_free, "matched: charge free"),
    ])

    print("\n" + "=" * 84)
    print("  MATCHING QUALITY — standardised difference from binders")
    print("  (near 0 = control resembles binders on that property)")
    print("=" * 84)
    for name, sub in q.groupby("group", sort=False):
        print(f"\n  {name}")
        for r in sub.itertuples():
            tag = "matched" if r.matched_on else "free   "
            flag = ""
            if r.matched_on and abs(r.std_diff) > 0.25:
                flag = "  <- matched but still differs"
            print(f"    {tag} {r.descriptor:<9} binders {r.binders:>8.3f}   "
                  f"control {r.control:>8.3f}   std diff {r.std_diff:>7.3f}{flag}")

    cols = [c for c in binders.columns if c != "fp"]
    out = pd.concat([
        binders[cols].assign(group="binder"),
        fda.assign(group="naive_approved_drugs"),
        pool[cols].assign(group="fair_screened_nonbinders"),
        matched[cols].assign(group="matched_charge_controlled"),
        matched_free[cols].assign(group="matched_charge_free"),
    ], ignore_index=True)
    out.to_parquet(PROC / "comparison_groups.parquet", index=False)
    q.to_csv(PROC / "matching_quality.csv", index=False)

    print(f"\n  wrote {(PROC / 'comparison_groups.parquet').relative_to(ROOT)}")
    print(f"  wrote {(PROC / 'matching_quality.csv').relative_to(ROOT)}")
    print("\n  A matched property still showing a large standardised difference")
    print("  means the pool could not supply close enough decoys, and any later")
    print("  result on that property is weaker than it looks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
