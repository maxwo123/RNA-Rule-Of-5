# Data Provenance

Every file in `data/raw/` must have a row here before it is used in any analysis.
`data/raw/` is **read-only**. Every transformation happens in code, in `src/`.

To generate a checksum: `shasum -a 256 <file>`

| File | Source URL | Downloaded | SHA-256 | License | Citation |
|---|---|---|---|---|---|
| *(example — delete once real)* `robin_hits.csv` | https://github.com/ky66/ROBIN | 2026-08-?? | `…` | CC BY 4.0 | Yazdani K *et al.*, *Angew Chem Int Ed* 2023, 62, e202211358 |

---

## Datasets planned for this project

See [`../../docs/00-research-brief.md`](../../docs/00-research-brief.md) §5 for the full inventory, licenses, and known data-quality traps.

**Tier 1 — required:**
- ROBIN — [github.com/ky66/ROBIN](https://github.com/ky66/ROBIN) + [Figshare](https://doi.org/10.6084/m9.figshare.20401974) — CC BY 4.0
- R-BIND 2.0 — ACS supporting information `cb2c00224_si_002.xlsx` / `_si_003.xlsx`
- HARIBOSS — [hariboss.pasteur.cloud](https://hariboss.pasteur.cloud/) — CC0 1.0
- ChEMBL protein-binder reference set — via `chembl_webresource_client` — CC BY-SA 3.0
- FDA-approved drug set (for the replication check)

**Tier 2 — supporting:**
- PubChem BioAssay cross-target activity — public domain
- RNALigands — [github.com/SaisaiSun/RNALigands](https://github.com/SaisaiSun/RNALigands) — CC BY-NC

---

## Notes and gotchas

Record anything surprising here as you download. Starting entries:

- **R-BIND count discrepancy.** Published text says 153 SM + 35 LM; the SI spreadsheet has 164 SM rows (multiple records per ligand in one file); at least one secondary source claims 175 SM + 48 LM for a "v2.1". **Resolve this and record the answer here — it goes in the methods section.**
- **ChEMBL RNA trap.** Of ~66,193 activity records against RNA-named targets, ~64,732 are miR-21 alone. Everything else combined is ~1,461 records.
- **RCSB ligand-count trap.** `nonpolymer_entity_count` includes Mg²⁺, Na⁺ and glycerol — it overcounts real RNA–ligand complexes by roughly 3.5× versus HARIBOSS.
- **RNAsolo strips non-RNA chains by design.** Ligands must be re-attached from the parent PDB entry.
- **R-BIND website is dead** (`rbind.chem.duke.edu`, NXDOMAIN). The ACS supporting information is the only source.
