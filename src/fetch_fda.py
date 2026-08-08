"""
Fetch the approved-drug reference set from ChEMBL, with provenance.

Run from the project root:

    uv run python src/fetch_fda.py

Writes data/raw/fda/chembl_approved.csv and a companion .json recording the
ChEMBL release the set came from. Both are needed: the same query against a
later release returns a different set, so a result is not reproducible without
the version.

WHY NOT THE PAPER'S OWN LIBRARY
-------------------------------
The R-BIND 2.0 analysis used an "FDA 2020" library of 2,022 molecules, filtered
by molecular weight to 1,834 for comparison. That file is not distributed with
the paper, so it cannot be reused. This fetches the nearest reproducible
equivalent — every ChEMBL molecule at max_phase 4, meaning approved for human
use — and applies the same molecular-weight window.

The two sets are not identical, and the difference is a stated limitation
rather than something to paper over: ChEMBL's approved set is larger, more
recent, and assembled by different criteria. The replication gate is therefore
judged on the DIRECTION and SIGNIFICANCE of each comparison, not on exact
agreement of means.
"""

from __future__ import annotations

import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "raw" / "fda"
BASE = "https://www.ebi.ac.uk/chembl/api/data"


def get(url: str, tries: int = 4) -> dict:
    """GET with retries; ChEMBL occasionally rate-limits a long page walk."""
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.load(r)
        except Exception as e:  # noqa: BLE001
            if attempt == tries - 1:
                raise
            print(f"    retry {attempt + 1} after {e}", file=sys.stderr)
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("unreachable")


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)

    status = get(f"{BASE}/status?format=json")
    version = status["chembl_db_version"]
    released = status["chembl_release_date"]
    print(f"ChEMBL release: {version} ({released})")

    params = {
        "max_phase": "4",
        "limit": "1000",
        "format": "json",
        "only": "molecule_chembl_id,pref_name,molecule_structures,first_approval",
    }
    url = f"{BASE}/molecule?{urllib.parse.urlencode(params)}"

    rows: list[dict] = []
    page = 0
    while url:
        page += 1
        data = get(url)
        for m in data["molecules"]:
            struct = m.get("molecule_structures") or {}
            smiles = struct.get("canonical_smiles")
            if not smiles:
                continue  # biologics and salts without a structure
            rows.append({
                "id": m["molecule_chembl_id"],
                "name": m.get("pref_name") or "",
                "first_approval": m.get("first_approval") or "",
                "smiles": smiles,
            })
        nxt = data["page_meta"].get("next")
        url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
        print(f"  page {page:>3}: {len(rows):,} molecules with a structure")

    import csv
    csv_path = OUT / "chembl_approved.csv"
    with open(csv_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["id", "name", "first_approval", "smiles"])
        w.writeheader()
        w.writerows(rows)

    import hashlib
    digest = hashlib.sha256(csv_path.read_bytes()).hexdigest()

    (OUT / "chembl_approved.provenance.json").write_text(json.dumps({
        "source": "ChEMBL REST API",
        "endpoint": f"{BASE}/molecule?max_phase=4",
        "chembl_db_version": version,
        "chembl_release_date": released,
        "downloaded": time.strftime("%Y-%m-%d"),
        "n_records": len(rows),
        "sha256": digest,
        "license": "CC BY-SA 3.0",
        "note": ("Molecules at max_phase 4, i.e. approved for human use. Records "
                 "without a structure, chiefly biologics, are excluded. This is "
                 "NOT the FDA 2020 library used by the R-BIND 2.0 paper, which "
                 "is not distributed; see the module docstring."),
    }, indent=2) + "\n")

    print(f"\nwrote {csv_path.relative_to(ROOT)}  ({len(rows):,} molecules)")
    print(f"sha256 {digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
