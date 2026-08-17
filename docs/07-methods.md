# Methods

*Draft for the manuscript. Every number below is produced by a named script and
written to a named file, so any claim here can be checked by running the code.*

---

## 2.1 Data sources

Three compound sets were used. All are public; none is redistributed in this
repository. Sources, download dates, SHA-256 checksums and licences are recorded
in `data/raw/PROVENANCE.md`.

**ROBIN.** A small-molecule microarray screen of 24,572 compounds against 36
nucleic acid targets, of which 27 are RNA and 9 DNA (Yazdani et al., *Angew Chem
Int Ed* 2023, 62, e202211358). Obtained from the authors' GitHub repository.
RNA targets were distinguished from DNA targets using the `Biomolecule Type`
column of the sequence table; the hit matrix itself does not carry that
distinction.

**R-BIND 2.0.** 153 literature-curated small molecules with demonstrated
activity through an RNA target (Donlic et al., *ACS Chem Biol* 2022, 17,
1556–1566). Distributed only as supporting-information spreadsheets.

**Approved drugs.** All ChEMBL molecules at `max_phase = 4`, retrieved from the
ChEMBL REST API (release **ChEMBL_37**, 2026-05-01; 3,417 records with a
structure). The R-BIND analysis used an "FDA 2020" library that is not
distributed with the paper and could not be reused; this is the nearest
reproducible substitute and the difference is treated as a limitation
throughout. Retrieved by `src/fetch_fda.py`, which records the release version
and a checksum, because the same query against a later release returns a
different set.

### 2.1.1 Defects found in the R-BIND supporting information

Three were identified during curation and are documented in full in
`data/raw/PROVENANCE.md`.

1. **The two supporting files store structures in different chemical forms.**
   Info_A is protonated, Info_B neutral. Joining them on structure without
   neutralising both sides matches only 32% of compounds — silently. After
   neutralisation, 94%; after canonical tautomers, 97%.
2. **Compound 0149 carries seven rows whose SMILES differ only in the final
   ring-closure digit** (3, 2, 4, 5, 6, 7, 2), of which five leave a ring
   unclosed and do not parse. The pattern is consistent with a spreadsheet
   autofill. The structure was recovered rather than dropped: the two rows that
   parse, Info_B's intact record, and PubChem CID 53492509 all give neutral
   InChIKey `LVUMBLZQGDFTPC-UHFFFAOYSA-N`, a flavin analogue consistent with the
   compound's recorded FMN riboswitch target.
3. **Four compounds disagree between the two files after full standardisation.**
   Read from the InChIKey blocks: compound 0107 differs in protonation, 0142 in
   alkene stereochemistry, 0149 by the defect above, and **0023 in the first
   block — two structurally different molecules recorded under one identifier.**

Both spreadsheets also carry a two-row header, and name their identifier column
differently (`#` versus `Database ID`). Reading with default settings yields a
compound whose SMILES is the literal string `SMILES`.

### 2.1.2 Contradictory duplicate entries in ROBIN

After standardisation, 97 ROBIN entries are duplicate structures — the same
molecule listed twice under different supplier catalogue numbers. **In 17 of
those pairs the two copies disagree about whether the compound binds RNA**, one
recorded as active and the other as inactive. In 14 of the 17 the copies were
screened against different numbers of targets, and in none were both screened
against all 27.

Because deduplication would otherwise let file order decide a binder label,
these 17 compounds were **excluded**, and the rule was fixed before any
comparison involving them was run. The alternatives were rejected as
contaminating: treating them as binders seeds the positive set with
unreplicated single hits, and treating them as non-binders places demonstrably
active compounds in the control set. The exclusion costs 0.07% of the dataset.

No claim is made about ROBIN's reproducibility on this basis. Across all 97
duplicate pairs none is positive in both copies, but at an 8.1% binder rate
independence alone predicts only 1.4 replications among 17, and the probability
of observing zero is 0.24. The duplicate set is too small to estimate
reproducibility in either direction.

---

## 2.2 Structure curation

All compound sets pass through one function, `curate.standardize_mol`, which
takes no per-dataset options. This is deliberate: if binders were standardised
differently from controls, a property difference would appear that the pipeline
created, which is the precise class of error this study exists to characterise.

The ladder is applied in order:

| Step | Purpose |
|---|---|
| parse | RDKit returns `None` rather than raising on an invalid SMILES |
| normalise | one convention for equivalent functional-group drawings |
| largest fragment | salts and mixtures reduced to the parent compound |
| uncharge | *deduplication only* — see below |
| canonical tautomer | keto and enol forms treated as one substance |
| InChIKey | exact structure identity for deduplication |

**Stereochemistry is preserved through tautomer canonicalisation**
(`tautomerRemoveSp3Stereo = False`). RDKit's default discards sp³
stereochemistry, which merges enantiomers — L- and D-alanine collapse to one
compound — and strips stereocentres from 23% of ROBIN's stereo-bearing
compounds against 47% of R-BIND's. Since stereocentre count is one of the
descriptors the published claim rests on, that uneven loss would have
manufactured a difference no chemistry accounts for. With the setting disabled,
residual stereocentre loss falls to 40 of 3,343 and 0 of 17.

**Charge is retained for descriptor calculation and removed only for
deduplication.** The published analysis reports a mean total charge of 1.14 for
R-BIND and 0.136 for its reference set, values obtainable only from structures
that still carry their charges. Whichever setting is used, it is applied
identically to every set in a comparison.

Corrections to published data are declared in code, keyed by **file and
compound** rather than compound alone, each with its evidence; a correction that
matches no row raises rather than passing silently. `data/raw/` is never edited.

### 2.2.1 Curation losses

Losses are reported because they are results. Produced by `src/curate.py` to
`data/processed/curation_log.csv`.

| | ROBIN | R-BIND |
|---|---|---|
| rows read | 24,572 | 159 |
| salt or mixture reduced | 400 | 0 |
| charge neutralised | 48 | 4 |
| shifted to canonical tautomer | 3,066 | 25 |
| dropped — will not parse | 2 | 0 |
| dropped — duplicate structure | 97 | 6 |
| **unique compounds** | **24,473** | **153** |

The R-BIND figure of 153 is reached here by standardising structures and
comparing InChIKeys. It agrees with the count reached independently by
identifier analysis in `notebooks/02_rbind_count.py`, where the six discarded
entries are the A/B-suffixed duplicates.

Standardisation **raises** ROBIN's duplicate count from 78 to 97. The direction
is the correctness check: cleaning should reveal molecules that were always
identical but drawn differently, never conceal distinct ones.

---

## 2.3 Descriptors

Sixteen descriptors were computed with RDKit: molecular weight, cLogP
(Crippen), topological polar surface area, hydrogen bond acceptors and donors,
rotatable bonds, nitrogen and oxygen counts, total rings, aromatic rings,
heterocyclic rings, fraction sp³, stereocentres (including unassigned), Labute
accessible surface area, relative polar surface area, and net formal charge.

Four of the twenty parameters in the published table were **omitted rather than
approximated**: LogD (pH-dependent, no RDKit equivalent), number of ring systems
and ring complexity (not defined precisely enough in the source to reimplement),
and van der Waals surface area (implementation-specific).

---

## 2.4 Comparison groups

Three control groups of increasing fairness, constructed by
`src/matched_controls.py`:

**Naive** — approved drugs, as the published analyses used.

**Fair** — the 22,287 ROBIN compounds screened in the same experiment that bound
no RNA and no DNA target. Compounds binding DNA only were excluded, since a DNA
binder is not a clean negative for an RNA question.

**Matched** — decoys drawn from that same pool, selected per binder to be
property-similar but structurally dissimilar.

### 2.4.1 The matching scheme, fixed in advance

The properties matched on were **pre-specified before any result was computed**
(recorded in `docs/01-project-plan.md`, 2026-08-09) and follow the DUD-E
convention (Mysinger et al., *J Med Chem* 2012, 55, 6582):

- **matched:** molecular weight, cLogP, hydrogen bond acceptors, hydrogen bond
  donors, rotatable bonds, net charge
- **left free:** fraction sp³, aromatic rings, stereocentres, TPSA

Leaving the shape descriptors unmatched is the point: they carry the claim under
test, and matching on them would define it out of existence. The field
convention was used rather than a bespoke set because a scheme chosen by this
study could always be argued to have been selected for a congenial answer.

Distance is Euclidean in property space z-scored on the pool, so that no single
wide-ranging descriptor dominates. Five decoys were selected per binder from the
200 nearest candidates, **rejecting any candidate with ECFP4 Tanimoto > 0.35**
to its binder. Without that condition the nearest non-binder is frequently a
close analogue, which is a negative result about a scaffold rather than a
control.

Matching on net charge was pre-registered as the scheme's weakest point, since
positive charge is a plausible *mechanism* for binding polyanionic RNA rather
than a nuisance correlate. The analysis was therefore repeated with charge left
free. On ROBIN the question is moot — its RNA binders have a mean net charge of
0.007 — and the two decoy sets behave identically. The objection remains live
for R-BIND, whose mean charge is 1.11.

---

## 2.5 Statistics

Effect sizes are reported in preference to p-values. With 22,287 controls almost
any difference reaches significance, so a p-value certifies little.

**Cliff's delta** was used, computed from the Mann-Whitney U statistic as
δ = 2U/(n₁n₂) − 1. It is nonparametric, bounded in [−1, 1], and does not inflate
with sample size. Magnitudes follow Romano et al. 2006: |δ| < 0.147 negligible,
0.147–0.33 small, 0.33–0.474 medium, > 0.474 large.

Confidence intervals are **percentile bootstrap, 2,000 resamples**, seeded for
reproducibility. An interval spanning zero is reported as such: the direction of
the difference is not established.

Mann-Whitney U p-values are reported alongside, corrected by
**Benjamini-Hochberg** across every test in a family — 42 in the main comparison,
68 in the stratified analysis. Correcting the stratified panel matters
particularly, since scanning five structural classes uncorrected is a fishing
expedition dressed as a subgroup analysis.

---

## 2.6 Replication gate

Before any novel comparison, the published R-BIND versus approved-drugs analysis
was reproduced (`src/replication_gate.py`) against **Table S6** of the R-BIND 2.0
supporting information.

Because the reference set and the descriptor implementations both differ from
the original, exact agreement of means is neither expected nor the criterion. A
descriptor passes when the **sign** of the difference and the **significance
verdict** at α = 0.05 both match the published values.

---

## 2.7 Learned classifiers

The rule evaluation in §2.6 tests classifiers somebody wrote by hand. To
establish that a negative result there is a fact about the evidence rather than
about the rule-writing, the same three comparisons were repeated with the
decision boundary **fitted** rather than asserted (`src/ml_dataset.py`,
`src/ml_models.py`). The design was fixed in advance and is recorded in
`docs/10-ml-extension-plan.md`.

No model here is offered as a predictor. Nothing is tuned, nothing is released,
and a high score is treated as an artifact to be explained rather than as a
result. The model is an instrument for measuring how much separable signal each
control group leaves behind, used exactly as enrichment factor is used in §2.6.

**Compounds.** Unchanged. The sets, the standardisation ladder and the matching
scheme are imported from `src/matched_controls.py`, and the approved-drug set is
taken by identifier from the Step 3 table so that its 140–706 Da window is
preserved. 490 approved drugs also appear in the ROBIN screening library; the
22 of those that are RNA binders are excluded from the naive negative set, since
a compound cannot serve as its own control.

**Features.** Three sets: the 14-descriptor panel of §2.3; ECFP4 (Morgan,
radius 2, 2,048 bits); and the two concatenated. ASA and relPSA are withheld for
the reason given in §2.3 — the surface-area convention is unresolved, and a
model must not be handed a feature the descriptor analysis declined to use.

**Models.** L2-regularised logistic regression and histogram gradient boosting,
both at library defaults with `class_weight='balanced'`. **No hyperparameter was
tuned at any point**, which is a design commitment rather than an economy: a
tuned model measures the tuner. Logistic regression is included because it *is*
a rule — one weight per descriptor and one threshold — so its coefficients can
be read directly against what the published rules assert.

**Validation.** Five folds grouped on **Bemis-Murcko scaffold**, so that whole
analogue series are held out together. Vendor libraries are built as analogue
series, and a random split leaves near-copies of every test compound in the
training set. A random split is computed alongside solely to measure how much it
inflates, and is never reported as a result.

**AUROC** is the primary metric, with stratified percentile bootstrap intervals
over 1,000 resamples. Average precision is reported against prevalence, and
accuracy is never reported: the negative sets range from 2,142 to 22,287
compounds against 1,985 binders, and on the fair comparison a model that calls
everything a non-binder is 92% accurate.

### 2.7.1 Three ways the score could be wrong, and the control for each

Fixed before the evaluation so that none could be added or dropped afterwards.

**Learning the matching scheme.** Each decoy was selected to resemble one
particular binder, so a pooled score mixes that structure into the estimate. The
**paired test** removes it: each held-out binder is ranked against its own five
decoys and nothing else, and the statistic is the proportion of those pairs it
wins. This is the strictest form of the question and needs no grouping, because
the comparison is within-set.

Folding the pairing into the fold assignment was tried first and abandoned:
joining every decoy to its binder and every compound to its scaffold-mates
merges **59% of the library into one connected block**, because shared decoys
chain unrelated binders together, leaving nothing that can be held out. It is
also the wrong instinct — a decoy resembles its binder while carrying the
opposite label, so seeing the binder in training makes the decoy harder to call,
not easier.

**Fitting noise.** Labels were permuted and the entire scaffold-grouped
procedure rerun 20 times per control group. A pipeline that scores above chance
on scrambled labels is leaking through the evaluation itself.

**Reading class imbalance.** Handled by the metric choice above.

---

## 2.8 Software

Python 3.14.6, RDKit 2026.03.4, pandas 3.0.5, SciPy 1.18.0, NumPy 2.5.1,
scikit-learn 1.9.0.
Dependencies are pinned in `uv.lock`. All random seeds are fixed. The analysis
is reproducible from a clean clone given the data-acquisition step in the
README; 24 known-answer tests covering the curation ladder run with
`uv run pytest`.
