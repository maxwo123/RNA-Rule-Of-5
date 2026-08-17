"""
Step 10: assemble the learning dataset.

Run from the project root:

    uv run python src/ml_dataset.py

Writes data/processed/ml_dataset.parquet (one row per unique compound, with
descriptors, Murcko scaffold and group membership), data/processed/ml_ecfp4.npy
(the 2048-bit Morgan fingerprints, packed, aligned row-for-row with the parquet)
and data/processed/ml_decoy_map.csv (which decoy was matched to which binder).

WHY THIS STEP EXISTS
--------------------
Steps 3-9 asked whether the *published* rules survive a fair control group. They
do not. That leaves an obvious follow-up the published work never ran: the rules
are a hand-made classifier, so what happens if a classifier is *learned* from the
same data instead? Two outcomes are informative and both are reportable:

  learned model beats the rules under matched controls
      there is RNA-binder chemistry in this data; the published rules simply
      failed to capture it, and the descriptor panel was the wrong description

  learned model also collapses to chance under matched controls
      the collapse is a property of the evidence, not of the rule-writing. No
      function of these features separates binders from property-matched decoys

This script builds the inputs. src/ml_models.py does the learning.

THE SAME COMPOUNDS, THE SAME MATCHING
-------------------------------------
Nothing new is curated here. The compound sets, the standardisation ladder and
the pre-specified matching scheme are imported from src/matched_controls.py, so
the learning task is posed on exactly the population the statistics were run on.
The only additions are the fingerprint, the scaffold, and the binder-to-decoy
edges that the stored comparison table drops.

HOW THE SPLIT IS GROUPED, AND WHY THAT WAY
------------------------------------------
A random train/test split of a screening library reports a number that is mostly
memorisation. Vendor libraries are built as analogue series, so splitting at
random leaves near-copies of every test compound in the training set and the
model is scored on compounds it has effectively already seen. Grouping is
therefore on the Bemis-Murcko scaffold: whole scaffold families are held out
together. This is the project's standing rule — "splits are never random where a
scaffold, cluster or temporal split is available" (docs/01-project-plan.md §7) —
and a random split is computed alongside only to measure how much it inflates.

The decoy pairing is deliberately NOT folded into that grouping, for two
reasons. First, it does not leak in the direction that matters: a decoy was
built to resemble its binder on the matched properties while carrying the
opposite label, so seeing the binder in training makes the decoy *harder* to
call, not easier. Second, it percolates. Joining each decoy to its binder and
each compound to its scaffold-mates merges 58% of the library into one connected
block — shared decoys chain unrelated binders together — which leaves nothing
that can be held out. The pairing is handled instead by a paired metric in
src/ml_models.py, where each held-out binder is ranked against its own five
decoys and nothing else. That is the strictest form of the question and it needs
no grouping at all.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, str(Path(__file__).resolve().parent))
from curate import LossLog, standardize_mol  # noqa: E402
from matched_controls import (  # noqa: E402
    MATCH_ON,
    _fpgen,
    build_robin,
    match_decoys,
)
from replication_gate import descriptors  # noqa: E402

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"

FP_BITS = 2048


# --------------------------------------------------------------------------
# scaffolds
# --------------------------------------------------------------------------

def scaffold_of(mol, fallback: str) -> str:
    """
    Bemis-Murcko scaffold as canonical SMILES.

    An acyclic compound has no Murcko scaffold and RDKit returns "". Putting all
    of those in one group would fuse thousands of unrelated compounds into a
    single block and make the split coarser than the data warrants, so each one
    becomes its own group instead. That is the permissive choice, and it is the
    one that works against the conclusion this project is heading towards: it
    can only make held-out performance look better, never worse.
    """
    try:
        s = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:
        s = ""
    return s if s else f"ACYCLIC::{fallback}"


# --------------------------------------------------------------------------
# union-find over leakage edges
# --------------------------------------------------------------------------

class Blocks:
    """Union-find. Joins compounds that must not be split across a fold."""

    def __init__(self, keys: list[str]) -> None:
        self.parent = {k: k for k in keys}

    def find(self, a: str) -> str:
        root = a
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[a] != root:      # path compression
            self.parent[a], a = root, self.parent[a]
        return root

    def union(self, a: str, b: str) -> None:
        if a in self.parent and b in self.parent:
            ra, rb = self.find(a), self.find(b)
            if ra != rb:
                self.parent[ra] = rb


# --------------------------------------------------------------------------
# the approved-drug set
# --------------------------------------------------------------------------

def build_fda() -> pd.DataFrame:
    """
    Rebuild the approved-drug reference set used everywhere else in the project.

    The membership is NOT recomputed. It is taken from
    data/processed/fda_descriptors.parquet, which replication_gate.py produced
    under the published R-BIND molecular-weight window of 140-706 Da. Rebuilding
    it here from the raw file would silently admit the 309 compounds that window
    excludes, and the learned model would then be scored against a different
    control set than the statistics were. Only the structures — canonical SMILES,
    fingerprint, scaffold — are computed fresh, from the same SMILES and the same
    standardisation ladder.
    """
    ref = PROC / "fda_descriptors.parquet"
    if not ref.exists():
        raise SystemExit(f"  !! missing {ref.relative_to(ROOT)}\n"
                         f"     run: uv run python src/replication_gate.py")
    keep = set(pd.read_parquet(ref)["id"].astype(str))

    fda = pd.read_csv(RAW / "fda" / "chembl_approved.csv")
    fda = fda[fda["id"].astype(str).isin(keep)]
    log = LossLog(dataset="FDA", n_input=len(fda))
    rows, seen = [], set()
    for r in fda.itertuples():
        mol = standardize_mol(r.smiles, log, str(r.id), neutralize=False)
        if mol is None:
            continue
        try:
            key = Chem.MolToInchiKey(mol)
        except Exception:
            continue
        if key in seen:
            continue
        seen.add(key)
        rows.append({"id": str(r.id), "inchikey": key,
                     "smiles": Chem.MolToSmiles(mol),
                     "fp": _fpgen.GetFingerprint(mol),
                     "scaffold": scaffold_of(mol, key),
                     **descriptors(mol)})
    df = pd.DataFrame(rows)
    print(f"  approved drugs (step 3 set) {len(keep):,} ids -> "
          f"{len(df):,} unique compounds")
    return df


# --------------------------------------------------------------------------

def add_structure_columns(df: pd.DataFrame, smiles_by_id: dict[str, str]) -> pd.DataFrame:
    """Attach canonical SMILES and Murcko scaffold to a build_robin frame."""
    log = LossLog(dataset="scaffolds")
    smis, scaffs = [], []
    for ident, key in zip(df["id"].astype(str), df["inchikey"]):
        mol = standardize_mol(smiles_by_id.get(ident), log, ident, neutralize=False)
        if mol is None:                      # cannot happen: it parsed once already
            smis.append(None)
            scaffs.append(f"ACYCLIC::{key}")
            continue
        smis.append(Chem.MolToSmiles(mol))
        scaffs.append(scaffold_of(mol, key))
    return df.assign(smiles=smis, scaffold=scaffs)


def pack_fingerprints(fps: list) -> np.ndarray:
    """Morgan bits as a packed uint8 array, one row per compound."""
    out = np.zeros((len(fps), FP_BITS), dtype=np.uint8)
    buf = np.zeros(FP_BITS, dtype=np.uint8)
    for i, fp in enumerate(fps):
        DataStructs.ConvertToNumpyArray(fp, buf)
        out[i] = buf
    return np.packbits(out, axis=1)


def main() -> int:
    PROC.mkdir(parents=True, exist_ok=True)
    print("Assembling the learning dataset\n")

    robin = build_robin()
    smiles_by_id = dict(
        zip(pd.read_csv(RAW / "robin" / "SMM_Target_Hits.csv")["Name"].astype(str),
            pd.read_csv(RAW / "robin" / "SMM_Target_Hits.csv")["Smile"]))
    print("\n  computing scaffolds")
    robin = add_structure_columns(robin, smiles_by_id)

    binders = robin[robin.binds_rna].reset_index(drop=True)
    pool = robin[(~robin.binds_rna) & (robin.dna_hits == 0)].reset_index(drop=True)
    print(f"\n  binders                       {len(binders):,}")
    print(f"  screened non-binders (pool)   {len(pool):,}")

    print("\nMatching decoys (identical scheme to step 4)")
    matched = match_decoys(binders, pool, MATCH_ON, "matched (charge controlled)")

    fda = build_fda()

    # ---- one row per unique compound, with role flags -------------------
    # A compound can hold several roles at once: an approved drug that was also
    # screened is both. Roles are therefore flags on a single row, not separate
    # rows, so that no compound is counted twice inside one comparison.
    decoy_ids = set(matched["id"].astype(str))
    robin_rows = pd.concat([binders, pool], ignore_index=True)
    robin_rows["is_binder"] = robin_rows["binds_rna"].astype(bool)
    robin_rows["in_fair"] = ~robin_rows["is_binder"]
    robin_rows["in_matched"] = robin_rows["id"].astype(str).isin(decoy_ids)
    robin_rows["is_fda"] = False
    robin_rows["source"] = "ROBIN"

    fda = fda.assign(is_binder=False, in_fair=False, in_matched=False,
                     is_fda=True, source="ChEMBL approved",
                     binds_rna=False, rna_hits=0.0, dna_hits=0.0)

    # Where the same structure appears in both sets, keep the screening-library
    # row — it is the one that carries the binding label — and mark it as an
    # approved drug as well.
    both = set(robin_rows.inchikey) & set(fda.inchikey)
    data = pd.concat(
        [robin_rows, fda[~fda.inchikey.isin(both)].reindex(columns=robin_rows.columns)],
        ignore_index=True)
    data.loc[data.inchikey.isin(both), "is_fda"] = True

    # An approved drug that is also an RNA binder in the screen cannot serve as
    # its own negative control. Selecting negatives as `is_fda & ~is_binder`
    # drops it from the naive comparison automatically; it is counted here so
    # the number is on the record rather than buried in a boolean.
    conflict = int((data.is_binder & data.is_fda).sum())
    print(f"\n  approved drugs also present in the screening library: {len(both)}")
    print(f"  of those, RNA binders (dropped from the naive negatives): {conflict}")

    # ---- grouping --------------------------------------------------------
    data["scaffold_group"] = data["scaffold"]

    # Reported, not used. See the module docstring: adding the decoy edges to
    # the scaffold edges collapses most of the library into one block, which is
    # why the pairing is handled by a paired metric instead of by grouping.
    blocks = Blocks(data["inchikey"].tolist())
    first_of_scaffold: dict[str, str] = {}
    for key, scaff in zip(data["inchikey"], data["scaffold"]):
        if scaff in first_of_scaffold:
            blocks.union(key, first_of_scaffold[scaff])
        else:
            first_of_scaffold[scaff] = key
    key_by_id = dict(zip(data["id"].astype(str), data["inchikey"]))
    edges = []
    for decoy_id, binder_id, t in zip(matched["id"].astype(str),
                                      matched["for_binder"].astype(str),
                                      matched["tanimoto"]):
        edges.append({"binder_id": binder_id, "decoy_id": decoy_id, "tanimoto": t})
        blocks.union(key_by_id.get(decoy_id, ""), key_by_id.get(binder_id, ""))
    merged = pd.Series([blocks.find(k) for k in data["inchikey"]])

    n_scaff = data.scaffold_group.nunique()
    biggest_scaff = data.scaffold_group.value_counts().iloc[0]
    print(f"\n  unique compounds        {len(data):,}")
    print(f"  Murcko scaffolds        {n_scaff:,}  (largest holds "
          f"{biggest_scaff:,}, {biggest_scaff / len(data) * 100:.1f}%)")
    print(f"  if decoy edges were added too: {merged.nunique():,} blocks, "
          f"largest {merged.value_counts().iloc[0]:,} "
          f"({merged.value_counts().iloc[0] / len(data) * 100:.0f}%) "
          f"-- unusable, hence the paired metric")
    print(f"  binders / fair / matched / approved: "
          f"{int(data.is_binder.sum()):,} / {int(data.in_fair.sum()):,} / "
          f"{int(data.in_matched.sum()):,} / {int(data.is_fda.sum()):,}")

    # ---- write -----------------------------------------------------------
    fps = pack_fingerprints(data["fp"].tolist())
    data = data.drop(columns=["fp"])
    np.save(PROC / "ml_ecfp4.npy", fps)
    data.to_parquet(PROC / "ml_dataset.parquet", index=False)
    pd.DataFrame(edges).to_csv(PROC / "ml_decoy_map.csv", index=False)

    print(f"\n  wrote {(PROC / 'ml_dataset.parquet').relative_to(ROOT)}")
    print(f"  wrote {(PROC / 'ml_ecfp4.npy').relative_to(ROOT)}  "
          f"{fps.shape[0]:,} x {FP_BITS} bits")
    print(f"  wrote {(PROC / 'ml_decoy_map.csv').relative_to(ROOT)}")
    print("\n  Row order in the .npy matches row order in the .parquet. Nothing")
    print("  downstream may reorder one without the other.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
