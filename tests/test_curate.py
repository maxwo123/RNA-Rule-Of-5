"""
Known-answer tests for the curation pipeline.

Run:
    uv run pytest tests/ -v

WHY THESE EXIST
---------------
A cleaning pipeline cannot be checked by reading its output, because its output
is 24,000 structure fingerprints that no human can eyeball. The only way to
know it works is to feed it molecules whose correct answer is already known and
assert it produces that answer.

The cases below are chosen so that a plausible bug breaks at least one of them.
Two kinds matter equally:

  MUST COLLAPSE      the same substance written two ways. Failing to merge
                     these inflates compound counts and leaves duplicates in
                     what is meant to be a deduplicated set.

  MUST STAY DISTINCT different substances that a careless pipeline would merge.
                     These are the dangerous ones: merging real molecules is
                     silent, and it shrinks a dataset in a way that looks like
                     successful cleaning.

The L/D-alanine case is here because it caught a real bug. RDKit's tautomer
canonicaliser discards sp3 stereochemistry by default, which merged the two
enantiomers and stripped stereocentres from 23% of ROBIN's stereo compounds
against 47% of R-BIND's. Since stereocentre count is one of the descriptors the
published analysis claims separates RNA binders, that uneven loss would have
manufactured the exact artifact this project exists to detect.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from curate import CORRECTIONS, LossLog, standardize  # noqa: E402


def key(smiles: str) -> str | None:
    return standardize(smiles, LossLog(dataset="test"))


MUST_COLLAPSE = [
    ("two valid spellings of aspirin",
     "CC(=O)Oc1ccccc1C(=O)O", "O=C(C)Oc1ccccc1C(=O)O"),
    ("a drug and its hydrochloride salt",
     "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1",
     "CNCCC(Oc1ccc(cc1)C(F)(F)F)c1ccccc1.Cl"),
    ("an acid and its sodium salt",
     "OC(=O)c1ccccc1", "[Na+].[O-]C(=O)c1ccccc1"),
    ("keto and enol tautomers",
     "CC(=O)CC(=O)C", "CC(O)=CC(=O)C"),
    ("charged and neutral forms of the same amine",
     "CCN", "CC[NH3+]"),
]

MUST_STAY_DISTINCT = [
    ("ethanol and methanol", "CCO", "CO"),
    ("L- and D-alanine", "C[C@@H](N)C(=O)O", "C[C@H](N)C(=O)O"),
    ("cis and trans 2-butene", "C/C=C\\C", "C/C=C/C"),
    ("benzene and toluene", "c1ccccc1", "Cc1ccccc1"),
]

REJECTED = ["", "   ", "banana", "C1CCCCC", "CC(=O", "nan", None]


@pytest.mark.parametrize("desc,a,b", MUST_COLLAPSE, ids=[c[0] for c in MUST_COLLAPSE])
def test_same_substance_collapses(desc, a, b):
    ka, kb = key(a), key(b)
    assert ka is not None and kb is not None, f"{desc}: a structure failed to standardise"
    assert ka == kb, f"{desc}: should be one compound, got two ({ka} vs {kb})"


@pytest.mark.parametrize("desc,a,b", MUST_STAY_DISTINCT, ids=[c[0] for c in MUST_STAY_DISTINCT])
def test_different_substances_stay_distinct(desc, a, b):
    ka, kb = key(a), key(b)
    assert ka is not None and kb is not None, f"{desc}: a structure failed to standardise"
    assert ka != kb, f"{desc}: two different molecules were merged into {ka}"


@pytest.mark.parametrize("junk", REJECTED, ids=[repr(j) for j in REJECTED])
def test_unusable_input_is_rejected_not_silently_kept(junk):
    log = LossLog(dataset="test")
    assert standardize(junk, log) is None, f"{junk!r} should not produce a key"
    assert log.n_dropped == 1, f"{junk!r} was rejected without being counted"


def test_standardisation_is_deterministic():
    """The same input must give the same answer every time it is run."""
    s = "CN1C=NC2=C1C(=O)N(C)C(=O)N2C"
    assert len({key(s) for _ in range(5)}) == 1


def test_losses_are_always_counted():
    """Every drop must carry a reason, or the loss log understates the loss."""
    log = LossLog(dataset="test")
    for s in ["banana", "", "CC(=O"]:
        standardize(s, log)
    assert log.n_dropped == 3
    assert all(reason and count > 0 for reason, count in log.dropped.items())


def test_every_declared_correction_is_valid_and_evidenced():
    """A correction to published data must parse and must state its evidence."""
    from rdkit import Chem
    for (source, identifier), fix in CORRECTIONS.items():
        assert Chem.MolFromSmiles(fix["smiles"]) is not None, \
            f"{identifier}: the corrected SMILES does not parse"
        assert fix.get("why") and fix.get("evidence"), \
            f"{identifier}: a correction without stated evidence is a silent edit"
        assert source, f"{identifier}: correction must name the file it applies to"


# --------------------------------------------------------------------------
# Regression tests for defects found by adversarial testing on 2026-08-03
# --------------------------------------------------------------------------

import pandas as pd  # noqa: E402

from curate import _apply_corrections, curate  # noqa: E402


def _toy() -> pd.DataFrame:
    """Three rows where the first and last are the same substance."""
    return pd.DataFrame({
        "id": ["B_second", "A_other", "C_first"],
        "smiles": ["CCO", "CCC", "OCC"],
        "corrected": [False, False, False],
    })


def test_deduplication_does_not_depend_on_row_order():
    """
    Which of two identical structures survives must not depend on file order.

    Before this was fixed, shuffling ROBIN's rows changed the surviving
    identifier for 46 compounds.
    """
    df = _toy()
    a, _ = curate(df, "a", "id", "smiles")
    b, _ = curate(df.iloc[::-1].reset_index(drop=True), "b", "id", "smiles")
    assert set(a["id"]) == set(b["id"])
    assert a.sort_values("inchikey")["merged_ids"].tolist() == \
           b.sort_values("inchikey")["merged_ids"].tolist()


def test_merged_duplicates_are_recorded_not_discarded():
    """
    Every identifier absorbed by deduplication must remain visible.

    17 of ROBIN's duplicate groups disagree about whether the compound binds
    RNA. Dropping the losing row silently would let row order decide a binder
    label, so the caller must be able to see what was merged.
    """
    clean, _ = curate(_toy(), "t", "id", "smiles")
    merged = clean.set_index("id")["merged_ids"]
    row = next(v for v in merged if ";" in v)
    assert set(row.split(";")) == {"B_second", "C_first"}
    assert clean["n_merged"].max() == 2


def test_correction_matching_nothing_is_an_error_not_a_silent_no_op():
    """A declared correction that matches no row must fail loudly."""
    from curate import CORRECTIONS
    CORRECTIONS[("toy_source", "NOT_PRESENT")] = {
        "smiles": "CCO", "why": "test", "evidence": "test"}
    try:
        with pytest.raises(ValueError, match="matched no row"):
            _apply_corrections(pd.DataFrame({"id": ["X"], "smiles": ["CCC"]}),
                               "toy_source")
    finally:
        del CORRECTIONS[("toy_source", "NOT_PRESENT")]


def test_isotopes_are_not_merged():
    """Deuterated and ordinary ethanol are different compounds."""
    assert key("CCO") != key("[2H]C([2H])([2H])CO")


def test_mixture_result_does_not_depend_on_how_it_was_typed():
    """A.B and B.A must give the same answer."""
    assert key("CCO.CCC") == key("CCC.CCO")
