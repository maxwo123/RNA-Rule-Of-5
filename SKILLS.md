# Skills Ledger

The skills this project required, with proof of each in this repository.

**The rule:** something is ticked off only when it links to something here that shows it. Reading about it doesn't count.

**A second rule, specific to this course:** several skills below are about *catching mistakes* rather than producing output. For those, the proof is a written note explaining what was found — a bug caught, a decision defended, a result not reported. Those notes are worth more than working code.

**Status:** ⬜ not started · 🟡 partly · ✅ done, with a link

*Terms are explained in [`docs/04-glossary.md`](docs/04-glossary.md). What to delegate vs. own is in [`docs/02-curriculum.md`](docs/02-curriculum.md).*

---

## Progress

| When | Module | Skills | Status |
|---|---|---|---|
| Summer | 1 · Reading code | 3 / 4 | 🟡 |
| Summer | 2 · Knowing your data | 3 / 3 | ✅ |
| Summer | 3 · What clean data means | 6 / 6 | ✅ |
| Summer | 4 · Statistical judgment | 5 / 5 | ✅ |
| Fall | 5 · Designing a fair comparison | 4 / 4 | ✅ |
| Fall | 6 · The main result | 3 / 3 | ✅ |
| Fall | 7 · How people fool themselves | 4 / 5 | 🟡 |
| Winter | 8 · Reading claims critically | 3 / 3 | ✅ |
| Winter | 9 · RNA chemistry, knowing when to stop | 2 / 3 | 🟡 |
| Spring | 10 · Writing it up honestly | 3 / 3 | ✅ |
| Spring | 11 · Publishing | 0 / 2 | ⬜ |
| | **Total** | **36 / 41** | |

The five open entries are concentrated in two places. **Module 7** is about how machine-learning models fool themselves, and it was open because the project deliberately does not build a predictor. Steps 10 and 11 closed three of its five entries without changing that: a classifier fitted purely as a measuring instrument still has to be split, scrambled and checked for leakage, and doing it properly is the skill. See [`docs/10-ml-extension-plan.md`](docs/10-ml-extension-plan.md) for why this is an audit rather than a model. **Module 11** is publication, which comes after the write-up now in progress.

---

## Module 1 · Reading code

| Skill | Status | Proof | Date |
|---|---|---|---|
| Read a script and predict what it does before running it | 🟡 | Predictions were recorded before each analysis ([`01-project-plan.md`](docs/01-project-plan.md)), but for results rather than for code behaviour | |
| Understand what filtering, grouping, and merging do to a table | ✅ | Caught a join that silently matched 32% of R-BIND because the two files store different protonation states — [`07-methods.md` §2.1.1](docs/07-methods.md) | 2026-08-03 |
| Notebook discipline — restart and rerun before trusting a number | ✅ | [`notebooks/03_rbind_loose_ends.ipynb`](notebooks/03_rbind_loose_ends.ipynb) repaired to run top to bottom, then its output recorded from a clean kernel | 2026-08-07 |
| Keep raw data untouched; save and push work to GitHub | ✅ | [`.gitignore`](.gitignore) excludes all raw data; [`src/curate.py`](src/curate.py) reads only `data/raw/` and writes only `data/processed/` | 2026-08-07 |

## Module 2 · Knowing your data

| Skill | Status | Proof | Date |
|---|---|---|---|
| Know what each file format leaves out | ✅ | R-BIND's spreadsheets carry a two-row header and name their ID column differently; read with defaults, one compound's SMILES is the literal string `SMILES` — [`07-methods.md` §2.1.1](docs/07-methods.md) | 2026-08-03 |
| Judge whether a dataset can answer a given question | ✅ | [`src/coverage.py`](src/coverage.py) established that R-BIND cannot be matched against this screening library at all, so the test was reported as impossible rather than run — [`08-results.md` §3.3](docs/08-results.md) | 2026-08-09 |
| Record provenance — link, date, checksum, license — before using a file | ✅ | [`data/raw/PROVENANCE.md`](data/raw/PROVENANCE.md); [`src/fetch_fda.py`](src/fetch_fda.py) records the ChEMBL release, since the same query later returns a different set | 2026-08-03 |

## Module 3 · What clean data means

| Skill | Status | Proof | Date |
|---|---|---|---|
| Explain what standardization does chemically (salts, tautomers, charges) | ✅ | [`src/curate.py`](src/curate.py) header and [`07-methods.md` §2.2](docs/07-methods.md) | 2026-08-07 |
| Explain why inconsistent cleaning manufactures fake differences | ✅ | RDKit's default tautomer canonicalisation discards sp³ stereochemistry — it would have stripped stereocentres from 23% of ROBIN against 47% of R-BIND, manufacturing a difference in a descriptor under test — [`08-results.md` §3.5](docs/08-results.md) | 2026-08-07 |
| Recognize the classic mistakes — mixed units, duplicates, censored values | ✅ | Four dataset defects characterised in [`data/raw/PROVENANCE.md`](data/raw/PROVENANCE.md) and [`08-results.md` §3.5](docs/08-results.md) | 2026-08-07 |
| Decide how to handle repeated and disagreeing measurements | ✅ | 17 ROBIN compounds appear twice with contradictory binding labels; deduplication was made deterministic so file order cannot decide the answer — [`07-methods.md` §2.1.2](docs/07-methods.md) | 2026-08-07 |
| **Audit a pipeline you didn't write and find a bug in it** | ✅ | R-BIND compound 0023 is two structurally different molecules under one identifier, and 0149 carries seven SMILES of which five do not parse — both are errors in the published dataset, and 0149's structure was recovered against PubChem CID 53492509 rather than dropped | 2026-08-07 |
| Read a cleaning log and account for every molecule lost | ✅ | [`data/processed/curation_log.csv`](data/processed/curation_log.csv), written by the `LossLog` in [`src/curate.py`](src/curate.py) | 2026-08-07 |

## Module 4 · Statistical judgment

| Skill | Status | Proof | Date |
|---|---|---|---|
| Explain why a p-value alone isn't a finding | ✅ | Every comparison is reported as an effect size against a negligibility threshold, not as significance — [`src/core_comparison.py`](src/core_comparison.py) | 2026-08-09 |
| Read a confidence interval and say what it means for the claim | ✅ | "9 of 14 have confidence intervals spanning zero — the direction of the difference is no longer established" — [`08-results.md` §3.2](docs/08-results.md) | 2026-08-09 |
| Know why testing many properties creates false positives | ✅ | Benjamini-Hochberg applied across 42 tests in the core comparison and 68 in the stratified analysis | 2026-08-09 |
| Choose the right test for data that isn't a bell curve | ✅ | Mann-Whitney U with Cliff's delta and 2,000-resample bootstrap intervals — [`src/core_comparison.py`](src/core_comparison.py) | 2026-08-09 |
| 🚩 **Reproduced a published result** | ✅ | [`src/replication_gate.py`](src/replication_gate.py) → [`replication_gate.csv`](data/processed/replication_gate.csv): 15 of 16 descriptors match the published direction and verdict, means within a median 0.9% | 2026-08-07 |

## Module 5 · Designing a fair comparison

| Skill | Status | Proof | Date |
|---|---|---|---|
| Explain what a molecular fingerprint captures and what it misses | ✅ | Candidates above ECFP4 Tanimoto 0.35 are rejected, because above that a "decoy" is a close analogue rather than a control — [`src/matched_controls.py`](src/matched_controls.py) | 2026-08-09 |
| Explain why a matched control group fixes confounding | ✅ | [`07-methods.md` §2.4](docs/07-methods.md) | 2026-08-09 |
| **Decide what to match on — and defend it in writing** | ✅ | The matching scheme was fixed in advance and recorded before any Step 4 result was computed — [`07-methods.md` §2.4.1](docs/07-methods.md), [`01-project-plan.md`](docs/01-project-plan.md) | 2026-08-09 |
| Verify that matching actually worked | ✅ | [`matching_quality.csv`](data/processed/matching_quality.csv); the check is what caught R-BIND's matching failing outright — four of six properties still differing by more than 0.25 SD | 2026-08-09 |

## Module 6 · The main result

| Skill | Status | Proof | Date |
|---|---|---|---|
| Choose the comparison that answers the question | ✅ | [`src/core_comparison.py`](src/core_comparison.py) → [`core_comparison.csv`](data/processed/core_comparison.csv) | 2026-08-09 |
| Make a figure that makes one claim clearly | ✅ | [`figures/fig1_degradation.png`](figures/fig1_degradation.png) — effect size under each control, one row per descriptor | 2026-08-09 |
| Report a result honestly when it isn't what you hoped | ✅ | The R-BIND test could not be constructed, and is reported as untestable rather than as a null — "neither confirmed nor refuted here" — [`08-results.md` §3.3](docs/08-results.md) | 2026-08-09 |

## Module 7 · How people fool themselves

*Opened up by Steps 10 and 11, which fit classifiers as instruments for measuring the control groups rather than as predictors — [`docs/10-ml-extension-plan.md`](docs/10-ml-extension-plan.md).*

| Skill | Status | Proof | Date |
|---|---|---|---|
| Explain why splitting method matters more than model choice | ✅ | Random folds inflate the same model by only +0.007–0.011 against approved drugs but **+0.028–0.042** against the fair and matched controls — the inflation is largest exactly where the signal is weakest, and would have turned a 0.537 into a 0.579 — [`08-results.md` §3.6.4](docs/08-results.md), [`ml_performance.csv`](data/processed/ml_performance.csv) | 2026-08-17 |
| **Spot data leakage in code you didn't write** | 🟡 | Found the leak the matched-decoy design creates — each decoy is selected to resemble one specific binder — and established that the obvious fix fails: grouping on scaffold *and* decoy edges merges 59% of the library into one block. Replaced with a paired test — [`ml_dataset.py`](src/ml_dataset.py), [`07-methods.md` §2.7.1](docs/07-methods.md). Found in this project's own design, not in a stranger's code; the full skill wants an external audit | |
| Demonstrate what leakage does to a score, on purpose | ✅ | Ran the identical model under random and scaffold-grouped folds and reported both, so the size of the inflation is measured rather than asserted — [`src/ml_models.py`](src/ml_models.py) → `SPLIT INFLATION` table in [`ml_performance.csv`](data/processed/ml_performance.csv) | 2026-08-17 |
| Know why accuracy is meaningless when hits are rare | ✅ | The fair comparison is 1,985 binders against 22,287 controls, where a classifier that calls everything a non-binder is 92% accurate. Accuracy is never reported; average precision is reported against prevalence and every model is class-weighted — [`07-methods.md` §2.7](docs/07-methods.md) | 2026-08-17 |
| Recognize a result that's too good to be true | ✅ | Took apart an AUROC of 0.87 that swings to 0.899 or 0.784 on the choice of negative set alone — [`00-research-brief.md`](docs/00-research-brief.md) | 2026-08-02 |

## Module 8 · Reading claims critically

| Skill | Status | Proof | Date |
|---|---|---|---|
| Implement a published rule from its description alone | ✅ | [`src/star_rules.py`](src/star_rules.py) — and established that it cannot be done unambiguously, because the fourth criterion's denominator is unspecified and the two plausible conventions each reproduce one publication while contradicting the other | 2026-08-09 |
| Explain what enrichment means and when it's meaningless | ✅ | The rule reaches 1.15× random under its most favourable reading and 1.00× under the other — [`08-results.md` §3.4](docs/08-results.md) | 2026-08-09 |
| Put an honest uncertainty range on a screening claim | ✅ | Bootstrap intervals on every enrichment figure — [`star_rules.csv`](data/processed/star_rules.csv) | 2026-08-09 |

## Module 9 · RNA chemistry, and knowing when to stop

| Skill | Status | Proof | Date |
|---|---|---|---|
| RNA structure vocabulary — motifs, base pairing, stacking | ✅ | Five structural classes analysed separately in [`src/stratified.py`](src/stratified.py); terms defined in [`04-glossary.md`](docs/04-glossary.md) | 2026-08-09 |
| **Interpret a chemical result — explain *why* a property would matter** | 🟡 | Oxygen count survives in three of five structural classes, and is independently the largest and only sign-stable logistic coefficient under all three controls — two methods agreeing on one descriptor of fourteen. Still no mechanism offered, which is what the skill asks for — [`08-results.md` §3.2.2, §3.6.3](docs/08-results.md) | |
| Recognize when a subgroup is too small, and say so | ✅ | All five classes were checked against the analysis threshold first — the situation the published R-BIND analyses could not reach, several of their classes having fewer than five compounds | 2026-08-09 |

## Module 10 · Writing it up honestly

| Skill | Status | Proof | Date |
|---|---|---|---|
| Structure a computational write-up | ✅ | [`07-methods.md`](docs/07-methods.md), [`08-results.md`](docs/08-results.md), [`09-informal-paper.pdf`](docs/09-informal-paper.pdf) | 2026-08-10 |
| Make your work reproducible by a stranger | ✅ | Pinned environment, checksummed provenance, a documented run order, and known-answer tests in [`tests/test_curate.py`](tests/test_curate.py) | 2026-08-10 |
| **Name the limitation that actually worries you** | ✅ | The approved-drug set is a ChEMBL substitute for an undistributed library and is treated as a limitation throughout; the frequent-hitter objection is stated as unanswerable from ROBIN and left untested — [`08-results.md` §3.2.1](docs/08-results.md) | 2026-08-09 |

## Module 11 · Publishing

| Skill | Status | Proof | Date |
|---|---|---|---|
| Publish a dataset with a permanent citable ID | ⬜ | Pending — no DOI minted yet | |
| Post a preprint and defend its central claim | ⬜ | Pending — write-up in progress | |

---

## The skills in **bold** are the ones that matter most

Five of them. If nothing else is learned from this project, learn these:

1. **Audit a pipeline you didn't write and find a bug in it** (Module 3) — ✅
2. **Decide what to match on, and defend it** (Module 5) — ✅
3. **Spot data leakage in unfamiliar code** (Module 7) — ⬜
4. **Interpret a chemical result** (Module 9) — 🟡
5. **Name the limitation that actually worries you** (Module 10) — ✅

These are the ones that stay valuable no matter how good the tools get, because each requires knowing what a right answer looks like in this specific field.

---

## Learning log

What broke, and what was caught — the entries this project was run to produce. Newest first.

| Date | What broke, what was caught |
|---|---|
| 2026-08-09 | Matched controls for R-BIND produced clean-looking effect sizes that were meaningless: only 249 unique decoys served 152 binders, and several descriptors ended up *further* from the binders after matching. Checking coverage rather than trusting the output is what caught it. |
| 2026-08-09 | The STaR rules could not be implemented from their description. The fourth criterion divides by an unspecified surface area, and the two conventions disagree so completely that each reproduces one publication and contradicts the other. |
| 2026-08-09 | A decoy-matching scheme was fixed *before* any Step 4 result was computed, so the choice could not be tuned toward a preferred answer. |
| 2026-08-07 | RDKit's default tautomer canonicalisation silently discards sp³ stereochemistry — and would have hit R-BIND twice as hard as ROBIN, manufacturing a difference in a descriptor under test. Caught by known-answer tests. |
| 2026-08-07 | 17 ROBIN compounds carry contradictory binding labels across duplicate rows. Deduplicating naively lets file order decide whether a compound counts as a binder. |
| 2026-08-03 | Joining R-BIND's two supplementary files matched only 32% of compounds, silently, because one stores protonated structures and the other neutral ones. |
| 2026-08-02 | The R-BIND compound count was ambiguous across sources; resolved at 153 by separating rows, identifiers and structures. |
