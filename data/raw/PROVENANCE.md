# Where the Data Came From

Every file in this folder requires a row in the table below **before** it is used for anything.

**Rule:** this folder is read-only. Never edit these files by hand. Every change happens in code, in `src/`.

To generate a file's checksum — a fingerprint proving it has not changed since download:

```bash
shasum -a 256 filename.csv
```

| File | Where it came from | Downloaded | Checksum (SHA-256) | License | Paper to cite |
|---|---|---|---|---|---|
| `robin/SMM_Target_Hits.csv` | [ROBIN GitHub](https://github.com/ky66/ROBIN/tree/main/SMM_full_results) | 2026-07-30 | `3c5d76c1d522c5e5bbc7b4111e9683b62a5cc4b6456f2e44d6b05d0bf354092c` | CC BY 4.0 | Yazdani et al., *Angew Chem Int Ed* 2023, 62, e202211358 |
| `robin/SMM_Sequence_Table_hit_rates.csv` | same | 2026-07-30 | `811dabb9508e6d254bc2247e91a68ccf7b753e97ea6eb280f0e1290d0cf216ae` | CC BY 4.0 | same |
| `robin/SMM_Biomolecule_Hits.csv` | same | 2026-07-30 | `bf921059ee79b6a5c05311309af0d3b26251a2fcbcde5da4f197c9c2d4c57a82` | CC BY 4.0 | same |
| `rbind/NIHMS1824842-supplement-RBIND_Info_A.xlsx` | Supporting information to [10.1021/acschembio.2c00224](https://doi.org/10.1021/acschembio.2c00224), via [PMC9343015](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9343015/) | 2026-08-02 | `cf287b9dca0d57bde4bda9aa8b52d455c55dddae41b5787d16abc96137600177` | © ACS — not redistributed | Donlic et al., *ACS Chem Biol* 2022, 17, 1556–1566 |
| `rbind/NIHMS1824842-supplement-RBIND_Info_B.xlsx` | same | 2026-08-02 | `adb6bd799f7e2dbae3b6af6351090d5066d4ed54c05ada2ef68790b27f39248a` | © ACS — not redistributed | same |
| `rbind/NIHMS1824842-supplement-SI_Figures_Methods.pdf` | same | 2026-08-02 | `451ab1fcb2af90e01f1dded21ff5f58b8558c8ff79cb8a4e2aafe2cf2ff491e0` | © ACS — not redistributed | same |
| `wen2026/ci6c00360_si_001.pdf` | Supporting information to [10.1021/acs.jcim.6c00360](https://doi.org/10.1021/acs.jcim.6c00360) | 2026-08-02 | `69ad1230fba4cde3ce72a833bdef177761e9826ba088e5ecfb025887de0d33d3` | © ACS — not redistributed | Wen, Han & Wang, *J Chem Inf Model* 2026, 66, 6403–6417 |

**What each ROBIN file holds**

- `SMM_Target_Hits.csv` — 24,572 molecules × 36 targets. Columns: `Name`, `Smile`, then one `<target>_hit` column per target holding 0 or 1. **This is the main file.**
- `SMM_Sequence_Table_hit_rates.csv` — one row per target, with `Biomolecule Type` (RNA or DNA), `Structure Type` (hairpin, G-quadruplex, …), the sequence, and hit rates. **This is the only reliable way to separate RNA targets from DNA ones.**
- `SMM_Biomolecule_Hits.csv` — hits aggregated by biomolecule.

To re-download and verify:

```bash
cd data/raw/robin
B="https://raw.githubusercontent.com/ky66/ROBIN/main/SMM_full_results"
for f in SMM_Target_Hits.csv SMM_Sequence_Table_hit_rates.csv SMM_Biomolecule_Hits.csv; do
  curl -sSL -o "$f" "$B/$f"
done
shasum -a 256 *.csv   # compare against the table above
```

**What each R-BIND file holds**

Both spreadsheets carry two sheets: **`SM`** (small molecules — the sheet this project uses) and **`LM`** (large molecules: oligonucleotides, peptides and other non-drug-like binders, excluded here).

- `Info_A.xlsx`, sheet `SM` — 1,494 data rows, one per reported measurement, structures in **charged/protonated** form.
- `Info_B.xlsx`, sheet `SM` — 159 data rows, one per compound ID, structures in **neutral** form.
- `SI_Figures_Methods.pdf` — the curation criteria and the published property analysis. The reference against which the replication gate (step 3) is judged.

The two spreadsheets store the same compounds in different chemical forms. See the warning below before joining them.

⚠️ **Both sheets have a two-row header.** Row 1 is a merged banner (`LIGAND INFORMATION`, `IN VITRO ASSAYS`, …) and row 2 holds the real column names (`#`, `SMILES`, `Name`, …). Reading with pandas defaults takes the banner as column names and turns the real header into a data row — giving 1,495 and 160 rows, and a first "compound" whose SMILES is the literal string `SMILES`. Always pass `header=1`:

```python
pd.read_excel(path, sheet_name="SM", header=1)
```

⚠️ **The two files name their identifier column differently.** Info_A uses `#`; Info_B uses `Database ID`. Both hold values of the form `R-BIND (SM) 0001`. Any join must rename one side first — there is no shared column name to merge on.

**What the Wen 2026 file holds**

- `ci6c00360_si_001.pdf` — three pages of supporting information. Table S1 carries the AUROC values for matched versus mismatched negative sets, the result that motivates this project's control-group design.

**On the publisher files.** The four ACS files are excluded from version control by `.gitignore`; only their DOIs and checksums appear here. Anyone reproducing this work downloads their own copies from the DOIs above and verifies them against these checksums.

> **Known exception.** `SI_Figures_Methods.pdf` was committed in error early in the project. It was removed from the working tree on 2026-08-03 and purged from the branch history on 2026-08-08. A clone of this repository does not contain it at any commit.
>
> GitHub retains unreachable objects after a force-push and continues serving them to anyone who knows the original commit hash, until it garbage-collects on its own schedule. Removal from that cache has been requested from GitHub Support.

---

## Datasets used

Full details, including the traps in each dataset, are in section 6 of [`../../docs/00-research-brief.md`](../../docs/00-research-brief.md).

**The essential ones:**

- **ROBIN** — the primary dataset. 24,572 molecules tested against 36 targets. [github.com/ky66/ROBIN](https://github.com/ky66/ROBIN)
- **R-BIND 2.0** — 153 curated RNA-binding molecules. Exists only as spreadsheets attached to the published paper ([10.1021/acschembio.2c00224](https://doi.org/10.1021/acschembio.2c00224)).
- **HARIBOSS** — structures of RNA with molecules bound. [hariboss.pasteur.cloud](https://hariboss.pasteur.cloud/)
- **ChEMBL** — protein-binding molecules, for comparison.
- **A set of FDA-approved drugs** — needed to reproduce the original published analysis.

---

## Things to watch out for

Anything surprising encountered during acquisition or curation is recorded here. Known issues so far:

**The R-BIND count is RESOLVED: 153 compounds.** Verified 2026-08-02 with `notebooks/02_rbind_count.py`. The competing numbers count different things: **1,494** = rows, one per measurement; **159** = unique IDs, because six compounds (0022, 0027, 0033, 0046, 0055, 0132) are entered twice with A/B suffixes for separate assay contexts — confirmed identical structures by InChIKey; **153** = distinct compounds, IDs 0001–0153 with no gaps. Use 153.

**The two R-BIND files store structures in different chemical forms.** Both files carry the same 159 unique identifiers. Info_A uses charged/protonated forms: of its 158 parseable structures — one, compound 0149, does not parse at all — only 37 are neutral, with charges spanning −2 to +6. Info_B uses neutral forms: all 159 parse, and 134 are neutral. Joining them on structure without neutralising matches only **32%** of compounds. After neutralising: **94%**. After canonical tautomers: **97%**. Four still fail and need manual inspection. **Never join these files without standardising both sides identically.**

**Compound 0149 (BRX1555) is corrupted by what appears to be spreadsheet autofill.** Verified 2026-08-03 with `notebooks/03_rbind_loose_ends.ipynb`. It carries six SMILES strings across seven rows, identical except for the final ring-closure digit, which increments 2, 3, 4, 5, 6, 7. **Only `=N2` is chemically valid; the other five fail to parse** ("unclosed ring"). Dragging a cell downward in Excel increments trailing digits, which is the most plausible mechanism.

The valid structure is a 7,8-dimethyl-10-(3-phenylpropyl)isoalloxazine — a flavin analogue, C21H19N4O2−, MW 359.4. This is chemically consistent with its recorded target, the FMN riboswitch, whose natural ligand is flavin mononucleotide. It shares 23 atoms and 25 bonds with riboflavin. Source paper: [10.1021/acschembio.8b00533](https://doi.org/10.1021/acschembio.8b00533).

**RESOLVED 2026-08-03: corrected, not dropped.** Three independent sources agree on the structure, so the source paper was not needed:

1. Two of the seven Info_A rows do parse, and both give `=N2`.
2. **Info_B's record for the same compound is intact** and yields the identical neutral InChIKey.
3. **PubChem CID 53492509** registers exactly this structure: 7,8-dimethyl-10-(3-phenylpropyl)benzo[g]pteridine-2,4-dione, C21H20N4O2, MW 360.4.

All three give neutral InChIKey `LVUMBLZQGDFTPC-UHFFFAOYSA-N`. The correction is declared in `src/curate.py` under `CORRECTIONS`, keyed by **file and compound**, not compound alone — the defect belongs to Info_A, and Info_B must not be "corrected" against a structure it already has right.

Do not select the first SMILES encountered — five times out of seven that is a broken string.

**Four compounds disagree between Info_A and Info_B even after full standardisation.** Three distinct kinds of disagreement, read from the InChIKey blocks:

| Compound | Disagreement | Evidence |
|---|---|---|
| **0023** | **Genuinely different molecules** | First InChIKey block differs (`TZRXNW…` vs `UTNLBW…`). Info_A is a bis-amidine with an indole; Info_B is an N-methylpyridinium with an amide linker. **This is an error in the published dataset, not a formatting difference.** |
| **0107** | Different protonation state | Only the final InChIKey character differs (`-N` vs `-O`). Info_A writes `C([O-])=O` and `[NH2+]`; Info_B writes the neutral forms. |
| **0142** | Different stereochemistry | Middle InChIKey block differs (`UHFFFAOYSA` vs `CXUHLZMHSA`). Info_B specifies the alkene as E via `/C=C/`; Info_A omits geometry entirely. |
| **0149** | Unparseable in Info_A | The autofill defect above. |

**Why these specific defects matter to this project.** The descriptors they corrupt — formal charge, hydrogen bond donors, TPSA (0107), and stereocenter count (0142) — are the same descriptors the literature reports as distinguishing RNA binders. A pipeline handling charge or stereochemistry inconsistently between binders and controls could reproduce the published finding with no RNA involved. Every cleaning step must therefore be applied identically to every compound set.

**ChEMBL's RNA data is misleading.** It looks like there are ~66,000 measurements against RNA targets. About 64,700 of those are against a single target. Everything else combined is around 1,461.

**Structure databases overcount.** A query for RNA structures with "a molecule" bound returns counts that include magnesium ions and cryoprotectants left over from the experiment, overstating real drug-like ligands by roughly 3.5×.

**ROBIN contains duplicate molecules whose binding results disagree.** Found 2026-08-03 by adversarial testing of `src/curate.py`. After standardisation, 97 ROBIN entries are duplicate structures — the same molecule listed twice under different names. **In 17 of those pairs, one copy is recorded as binding an RNA target and the other is not.**

Example: `3672-0063` and `6449006` are the same structure (`AHGIYOMXVURRRU-UHFFFAOYSA-N`); the first registers hits against two RNA targets, the second against none.

Deduplicating naively keeps whichever row appears first, so **row order alone would decide whether these 17 molecules count as binders**. The pipeline therefore sorts before deduplicating, and carries every absorbed identifier in a `merged_ids` column so the conflicts remain visible.

**What the duplicate pairs are.** The paired names are different vendor catalogue numbers, so these are two physical samples of the same molecule screened independently, not a clerical error. In 14 of the 17 the two copies were screened against different numbers of RNA targets (usually 27 versus 26), and in none were both copies screened against all 27. In 11 of the 17 the positive copy hit exactly one target, close to the noise floor of a screen whose overall binder rate is 8.1%.

**Handling: excluded**, with sensitivity to that choice reported. Treating them as binders would place 17 unreplicated single-hit compounds in the positive set; treating them as non-binders would place demonstrably active compounds in the control set. Exclusion costs 0.07% of the dataset and contaminates neither group. **This rule was fixed before any comparison was run on the affected compounds.**

⚠️ **Do not claim that ROBIN's hits fail to replicate.** Across all 97 duplicate pairs, 80 are negative in both copies, 17 disagree, and none are positive in both. Zero replications sounds decisive but is not: at an 8.1% binder rate, pure independence predicts only 1.4 replications among 17, and the probability of observing zero is 0.24. The duplicate set is too small to estimate reproducibility in either direction. The defensible statement is that the dataset contains no confirmed replicate hits, so it offers no internal evidence of reproducibility — a limitation, not a result.

**ROBIN's hit rates have no units label.** A value of `0.53` means **0.53 percent**, not 53%. Misreading it as a fraction implies half the library binds that target, which is impossible for a screen.

**The R-BIND website is dead.** `rbind.chem.duke.edu` no longer exists. The supporting information files attached to the paper are the only source.

**RNA structure files often come stripped.** Some databases remove everything that is not RNA, including the bound ligand itself, which must then be recovered from the parent entry.

**The published R-BIND cheminformatics were computed on charged structures.** Table S6 reports a mean total charge of 1.14 for R-BIND and 0.136 for its FDA reference set. Those figures are only obtainable from Info_A, which stores protonated forms; Info_B is neutral and yields a mean charge near 0.2. Reproducing the published comparison therefore requires Info_A, while deduplication requires Info_B's neutral forms. `src/curate.py` exposes both through `load_rbind` and `load_rbind_charged`, and `standardize_mol(neutralize=...)` controls which ladder is applied. Whichever is chosen, it is applied identically to every compound set in a comparison.

Using the wrong file is not a subtle error: with Info_B the recomputed logP difference points the wrong way against the published result, and total charge misses by a factor of five.
