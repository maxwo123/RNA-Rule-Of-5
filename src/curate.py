"""
Curation pipeline: raw structure files in, one clean dataset out.

Run from the project root:

    uv run python src/curate.py

Reads nothing but `data/raw/`, writes nothing but `data/processed/`, and edits
no file by hand. Every correction applied to the source data is declared in
CORRECTIONS below, with the evidence that justifies it.

WHY THIS SCRIPT IS THE CENTRE OF THE PROJECT
--------------------------------------------
The project asks whether reported property differences between RNA binders and
other molecules survive a fair comparison. If binders were standardised one way
and controls another, a property difference would appear that this script
created. That is the exact class of error under investigation, so the single
most important property of this code is that EVERY compound set passes through
the identical ladder.

That is enforced structurally: `curate()` is the only way a set gets cleaned,
and it takes no per-dataset options.

THE LADDER
----------
    parse -> normalise -> largest fragment -> uncharge -> canonical tautomer -> InChIKey

Each rung exists for a reason:

  parse             RDKit returns None rather than raising for a bad SMILES, so
                    an unguarded pipeline silently carries nulls downstream.
  normalise         Rewrites equivalent functional-group drawings (nitro groups
                    especially) into one convention.
  largest fragment  Drugs are often sold as salts. "Fluoxetine hydrochloride"
                    should compare as fluoxetine; the chloride is not the drug.
  uncharge          The two R-BIND supporting files store the same compounds in
                    different protonation states. Skipping this step matches
                    only 32% of them, silently.
  canonical tautomer  Keto and enol forms are the same substance but different
                    strings, so they would otherwise count as two molecules.
  InChIKey          A structure fingerprint. Equal keys mean equal molecules,
                    which makes deduplication exact rather than approximate.

LOSSES ARE RESULTS
------------------
Every compound dropped is counted with a reason and written to the log. A run
whose input and output counts match has not cleaned anything and indicates a
fault, not success.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"


# --------------------------------------------------------------------------
# Declared corrections to the source data
# --------------------------------------------------------------------------
# data/raw/ is read-only. Where a published file is demonstrably wrong, the
# correction is made here, in code, with its evidence — never by editing the
# spreadsheet. Each entry must survive a reviewer asking "how do you know?"
#
# Keyed by (source file, compound id), NOT by id alone. A defect belongs to a
# file, not to a compound: R-BIND 0149 is corrupted in Info_A and intact in
# Info_B, so a correction keyed only by id would overwrite a perfectly good
# structure with a reconstructed one and quietly claim credit for it.

CORRECTIONS: dict[tuple[str, str], dict[str, str]] = {
    ("rbind_info_a", "R-BIND (SM) 0149"): {
        "smiles": "Cc1cc2nc3c(=O)[n-]c(=O)nc-3n(CCCc3ccccc3)c2cc1C",
        "why": (
            "Info_A stores this compound across seven rows whose SMILES differ "
            "only in the final ring-closure digit (3,2,4,5,6,7,2) — the "
            "signature of a spreadsheet autofill dragged down a column. Five "
            "are unclosed rings and do not parse."
        ),
        "evidence": (
            "Three independent sources agree on the structure below: (1) the "
            "two Info_A rows that do parse, both '=N2'; (2) the Info_B record "
            "for the same compound, which is intact; (3) PubChem CID 53492509, "
            "7,8-dimethyl-10-(3-phenylpropyl)benzo[g]pteridine-2,4-dione, "
            "C21H20N4O2. All three give neutral InChIKey "
            "LVUMBLZQGDFTPC-UHFFFAOYSA-N. The compound is a flavin analogue, "
            "consistent with its recorded FMN riboswitch target, whose natural "
            "ligand is flavin mononucleotide."
        ),
    },
}


# --------------------------------------------------------------------------
# The loss log
# --------------------------------------------------------------------------


@dataclass
class LossLog:
    """Counts every compound that enters, changes, or is dropped."""

    dataset: str
    n_input: int = 0
    dropped: dict[str, int] = field(default_factory=dict)
    changed: dict[str, int] = field(default_factory=dict)
    examples: dict[str, str] = field(default_factory=dict)

    def drop(self, reason: str, identifier: str = "") -> None:
        self.dropped[reason] = self.dropped.get(reason, 0) + 1
        self.examples.setdefault(reason, identifier)

    def change(self, what: str) -> None:
        self.changed[what] = self.changed.get(what, 0) + 1

    @property
    def n_dropped(self) -> int:
        return sum(self.dropped.values())

    @property
    def n_output(self) -> int:
        return self.n_input - self.n_dropped

    def rows(self) -> list[dict]:
        out = [{"dataset": self.dataset, "kind": "input",
                "detail": "rows read", "count": self.n_input, "example": ""}]
        for reason, n in sorted(self.dropped.items(), key=lambda kv: -kv[1]):
            out.append({"dataset": self.dataset, "kind": "dropped",
                        "detail": reason, "count": n,
                        "example": self.examples.get(reason, "")})
        for what, n in sorted(self.changed.items(), key=lambda kv: -kv[1]):
            out.append({"dataset": self.dataset, "kind": "modified",
                        "detail": what, "count": n, "example": ""})
        out.append({"dataset": self.dataset, "kind": "output",
                    "detail": "unique compounds kept", "count": self.n_output,
                    "example": ""})
        return out

    def report(self) -> str:
        w = 46
        lines = [f"\n{'=' * 66}", f"  {self.dataset}", f"{'=' * 66}",
                 f"  {'rows read':<{w}} {self.n_input:>8,}"]
        if self.changed:
            lines.append("  --- modified in place (not losses) ---")
            for what, n in sorted(self.changed.items(), key=lambda kv: -kv[1]):
                lines.append(f"  {what:<{w}} {n:>8,}")
        lines.append("  --- dropped ---")
        if self.dropped:
            for reason, n in sorted(self.dropped.items(), key=lambda kv: -kv[1]):
                lines.append(f"  {reason:<{w}} {n:>8,}")
        else:
            lines.append(f"  {'(nothing dropped — suspicious)':<{w}} {0:>8,}")
        pct = 100 * self.n_dropped / self.n_input if self.n_input else 0
        lines += [f"  {'total lost':<{w}} {self.n_dropped:>8,}  ({pct:.2f}%)",
                  f"  {'unique compounds kept':<{w}} {self.n_output:>8,}"]
        return "\n".join(lines)


# --------------------------------------------------------------------------
# The ladder
# --------------------------------------------------------------------------

_normalizer = rdMolStandardize.Normalizer()
_fragment_chooser = rdMolStandardize.LargestFragmentChooser()
_uncharger = rdMolStandardize.Uncharger()
# RDKit's tautomer canonicaliser discards sp3 stereochemistry by default, on
# the reasoning that a stereocentre next to a tautomeric system may not be
# configurationally stable. For this project that default is actively harmful:
# it merges L- and D-alanine into one molecule, and it strips stereocentres
# from 23% of ROBIN's stereo compounds but 47% of R-BIND's. Stereocentre count
# is one of the descriptors the published analysis claims separates RNA
# binders, so an uneven loss between the two sets would manufacture exactly the
# artifact this project exists to detect.
#
# Turning it off keeps stereochemistry while still merging keto and enol forms,
# which is the job the step is here to do.
_taut_params = rdMolStandardize.CleanupParameters()
_taut_params.tautomerRemoveSp3Stereo = False
_tautomer = rdMolStandardize.TautomerEnumerator(_taut_params)
_tautomer.SetMaxTautomers(200)


def standardize_mol(smiles: str, log: LossLog, identifier: str = "",
                    neutralize: bool = True):
    """
    Run one SMILES up the ladder and return the standardised molecule, or None.

    `neutralize` exists for one specific reason and should not be treated as a
    general tuning knob. Deduplication needs charge removed, so that a compound
    deposited as a salt and the same compound deposited neutral collapse to one
    entry. Descriptor comparison against the published R-BIND analysis needs
    charge KEPT, because that analysis reports a mean total charge of 1.14 for
    R-BIND and 0.136 for its FDA set — figures only obtainable from structures
    that still carry their charges. Neutralising first would drive both to zero
    and silently destroy the comparison.

    The project's identical-treatment rule is preserved either way: whichever
    setting is used, every compound set in a given comparison is given the same
    one. That is enforced by `curate()` and by `replication_gate.py`, neither of
    which exposes the flag per dataset.
    """
    if not smiles or str(smiles).strip().lower() in {"nan", "none", ""}:
        log.drop("no SMILES recorded", identifier)
        return None

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        log.drop("SMILES will not parse", identifier)
        return None

    try:
        mol = _normalizer.normalize(mol)
    except Exception:
        log.drop("normalisation failed", identifier)
        return None

    # Salt and mixture handling. Counted before the change so the number
    # reported is the number of compounds that actually had a fragment removed.
    if len(Chem.GetMolFrags(mol)) > 1:
        log.change("salt or mixture — kept largest fragment")
        mol = _fragment_chooser.choose(mol)

    if neutralize and Chem.GetFormalCharge(mol) != 0:
        neutral = _uncharger.uncharge(mol)
        if Chem.GetFormalCharge(neutral) != Chem.GetFormalCharge(mol):
            log.change("charge neutralised")
        mol = neutral

    try:
        before = Chem.MolToSmiles(mol)
        mol = _tautomer.Canonicalize(mol)
        if Chem.MolToSmiles(mol) != before:
            log.change("shifted to canonical tautomer")
    except Exception:
        # A tautomer search that blows up is not a reason to discard a
        # perfectly good structure. Keep it, and say so.
        log.change("tautomer search failed — structure kept as-is")

    return mol


def standardize(smiles: str, log: LossLog, identifier: str = "") -> str | None:
    """
    Run one SMILES up the ladder and return its InChIKey, or None if it fails.

    Every failure and every modification is recorded in `log`. Returning None
    rather than raising keeps a single bad structure from halting a run, which
    matters because bad structures are the thing being counted.
    """
    mol = standardize_mol(smiles, log, identifier, neutralize=True)
    if mol is None:
        return None

    try:
        key = Chem.MolToInchiKey(mol)
    except Exception:
        log.drop("InChIKey generation failed", identifier)
        return None

    if not key:
        log.drop("InChIKey generation failed", identifier)
        return None
    return key


def curate(records: pd.DataFrame, dataset: str, id_col: str,
           smiles_col: str) -> tuple[pd.DataFrame, LossLog]:
    """
    Clean one compound set.

    Takes no tuning options, deliberately. Every set this project compares must
    receive byte-identical treatment, and the cheapest way to guarantee that is
    to leave no knob to turn.

    Returns the cleaned frame (one row per unique compound) and its loss log.
    """
    log = LossLog(dataset=dataset, n_input=len(records))
    rows: list[dict] = []

    for _, r in records.iterrows():
        identifier = str(r[id_col])
        smiles = r[smiles_col]

        if r.get("corrected", False):
            log.change("declared correction applied (see CORRECTIONS)")

        key = standardize(smiles, log, identifier)
        if key is None:
            continue
        rows.append({"id": identifier, "inchikey": key,
                     "smiles_in": str(r[smiles_col])})

    clean = pd.DataFrame(rows)

    # Deduplicate last, so the count reflects genuinely distinct structures
    # rather than distinct spellings of the same structure.
    #
    # Sorting by id before dropping duplicates matters more than it looks. With
    # the natural file order, WHICH of two identical structures survives
    # depends on which happened to be listed first, and 46 ROBIN compounds
    # change identity if the input rows are shuffled. Sorting makes the choice
    # reproducible.
    #
    # Reproducible is still not the same as safe. 17 of ROBIN's duplicate
    # groups disagree about whether the compound binds RNA — the same molecule
    # is recorded twice under different names with different results. Silently
    # keeping one would let row order decide a binder label. So every merged id
    # is carried forward in `merged_ids`, and the caller is expected to check
    # them for conflicting labels before treating the set as ground truth.
    if not clean.empty:
        before = len(clean)
        clean = clean.sort_values("id", kind="stable").reset_index(drop=True)
        grouped = clean.groupby("inchikey", sort=False)["id"].apply(list)
        clean = clean.drop_duplicates("inchikey", keep="first").reset_index(drop=True)
        clean["merged_ids"] = clean["inchikey"].map(
            lambda key: ";".join(grouped[key]))
        clean["n_merged"] = clean["merged_ids"].str.count(";") + 1
        n_dup = before - len(clean)
        for _ in range(n_dup):
            log.drop("duplicate structure (same InChIKey)")
        for _ in range(int((clean.n_merged > 1).sum())):
            log.change("absorbed a duplicate entry — see merged_ids")

    return clean, log


# --------------------------------------------------------------------------
# Loaders
# --------------------------------------------------------------------------


def load_rbind_charged() -> pd.DataFrame:
    """
    R-BIND's compounds from Info_A, which stores structures in charged form.

    Info_B is the structure source of record for curation, because it is
    neutral and one row per compound. But the published cheminformatics were
    computed on charged structures — Table S6 reports a mean total charge of
    1.14, unobtainable from neutral forms — so reproducing that analysis needs
    Info_A.

    Info_A is also the file carrying the compound 0149 autofill defect, which
    is why CORRECTIONS is keyed to it. Six compounds appear twice with A and B
    suffixes; the suffix is stripped so both carry the canonical number.
    """
    path = RAW / "rbind" / "NIHMS1824842-supplement-RBIND_Info_A.xlsx"
    df = pd.read_excel(path, sheet_name="SM", header=1)
    smiles_col = next(c for c in df.columns if "smile" in str(c).lower())
    id_col = df.columns[0]
    df = df.rename(columns={id_col: "id", smiles_col: "smiles"})[["id", "smiles"]]
    df["id"] = df["id"].astype(str).str.strip().str.replace(
        r"^(R-BIND \(SM\) \d{4})[AB]$", r"\1", regex=True)
    # Info_A holds one row per measurement; collapse to one row per compound.
    df = df[df["id"].str.startswith("R-BIND")].drop_duplicates("id")
    return _apply_corrections(df, "rbind_info_a")


def _apply_corrections(df: pd.DataFrame, source: str) -> pd.DataFrame:
    """
    Substitute any declared correction for this source, flagging the rows.

    Raises if a declared correction matches no row. A correction that silently
    does nothing is worse than no correction at all: the log would report the
    data as cleaned while the original defect passed straight through. This
    fires if an id is mistyped, or if a publisher reissues a file with
    different identifiers.
    """
    df = df.copy()
    df["corrected"] = False
    for (src, identifier), fix in CORRECTIONS.items():
        if src != source:
            continue
        hit = df["id"].astype(str).str.strip() == identifier
        if not hit.any():
            raise ValueError(
                f"Declared correction for {identifier!r} in source {src!r} "
                f"matched no row. Either the identifier is wrong or the source "
                f"file has changed; both need looking at before the output can "
                f"be trusted."
            )
        df.loc[hit, "smiles"] = fix["smiles"]
        df.loc[hit, "corrected"] = True
    return df


def load_robin() -> pd.DataFrame:
    """ROBIN's screening library: 24,572 molecules, one row each."""
    path = RAW / "robin" / "SMM_Target_Hits.csv"
    df = pd.read_csv(path)
    df = df.rename(columns={"Name": "id", "Smile": "smiles"})[["id", "smiles"]]
    return _apply_corrections(df, "robin")


def load_rbind() -> pd.DataFrame:
    """
    R-BIND's curated compounds, from Info_B.

    Info_B is the structure source of record: it holds one row per compound in
    neutral form, and its record for compound 0149 is intact where Info_A's is
    corrupted. Info_A remains the source for per-measurement assay data.

    header=1 is required — the sheet has a two-row header whose first row is a
    merged banner. Reading with defaults yields a compound whose SMILES is the
    literal string "SMILES".

    Six compounds are entered twice with A and B suffixes for separate assay
    contexts. The suffix is stripped here so both entries carry R-BIND's
    canonical compound number: they are the same substance, and the cleaned
    dataset should say so before deduplication rather than after.
    """
    path = RAW / "rbind" / "NIHMS1824842-supplement-RBIND_Info_B.xlsx"
    df = pd.read_excel(path, sheet_name="SM", header=1)
    smiles_col = next(c for c in df.columns if "smile" in str(c).lower())
    df = df.rename(columns={"Database ID": "id", smiles_col: "smiles"})[["id", "smiles"]]
    df["id"] = df["id"].astype(str).str.strip().str.replace(
        r"^(R-BIND \(SM\) \d{4})[AB]$", r"\1", regex=True)
    return _apply_corrections(df, "rbind_info_b")


# --------------------------------------------------------------------------


def main() -> int:
    PROC.mkdir(parents=True, exist_ok=True)

    sets = [("ROBIN screening library", load_robin, "robin"),
            ("R-BIND curated binders", load_rbind, "rbind")]

    logs: list[LossLog] = []
    for label, loader, slug in sets:
        try:
            raw = loader()
        except FileNotFoundError as e:
            print(f"  !! {label}: missing input — {e}", file=sys.stderr)
            print("     See data/raw/PROVENANCE.md for how to obtain it.",
                  file=sys.stderr)
            return 1

        clean, log = curate(raw, label, id_col="id", smiles_col="smiles")
        clean.to_parquet(PROC / f"{slug}_curated.parquet", index=False)
        print(log.report())
        logs.append(log)

    rows = [r for log in logs for r in log.rows()]
    pd.DataFrame(rows).to_csv(PROC / "curation_log.csv", index=False)

    print(f"\n{'=' * 66}")
    print(f"  wrote {PROC.relative_to(ROOT)}/curation_log.csv")
    for log in logs:
        print(f"  wrote {PROC.relative_to(ROOT)}/"
              f"{'robin' if 'ROBIN' in log.dataset else 'rbind'}_curated.parquet"
              f"  ({log.n_output:,} compounds)")

    if any(log.n_dropped == 0 for log in logs):
        print("\n  WARNING: a dataset lost nothing. Real data always loses "
              "something.\n  Check that the ladder is actually running.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
