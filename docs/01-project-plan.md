# The Plan

*What the project does, in order. [`00-research-brief.md`](00-research-brief.md) provides the background.*

**Working title:** *Do the "rules" for RNA-binding molecules hold up under a fair comparison group?*

**Timeline:** August 2026 → June 2027
**Intended output:** a preprint, a cleaned public dataset, and reproducible code.

---

## 1. The question

> **When RNA binders are compared against non-binders chosen fairly, how much of the reported difference between them remains?**

Everything below is a means of answering that carefully.

---

## 2. Hypotheses

These are stated so that they can turn out to be wrong. A hypothesis whose falsifying result cannot be pictured is not a hypothesis.

| | Statement | Falsified if… |
|---|---|---|
| **H1** | The differences between RNA binders and non-binders shrink substantially when the comparison group is chosen fairly rather than taken to be FDA-approved drugs. | Effect sizes remain comparable regardless of which comparison group is used. |
| **H2** | Much of what appears to be "RNA-binding character" is instead general promiscuity — molecules that bind many things non-specifically. | Removing promiscuous compounds leaves the property differences unchanged. |
| **H3** | The STaR rules barely outperform random selection on public data, with uncertainty wide enough to matter. | The rules reliably outperform random selection, with a confidence interval clearly excluding 1.0. |
| **H4** | Whatever signal survives is not uniform across RNA structural classes or assay formats. | The pattern is statistically consistent however the data is stratified. |

### Current status

A feasibility analysis (see [`05-scouting-report.md`](05-scouting-report.md)) has already produced provisional readings on all four. These are exploratory and require independent re-derivation, but they carry planning implications:

| | Provisional status | Consequence |
|---|---|---|
| **H1** | Strongly supported. Mean effect size fell from 0.174 to 0.074; 7 of 16 descriptors non-negligible became 1 of 16. | Remains the central result. |
| **H2** | **Not supported.** Restricting to selective binders left effects unchanged or slightly larger, and only 86 of 2,002 binders engage more than five targets. | **Demote to a single robustness paragraph.** |
| **H3** | Supported with nuance. Enrichment 0.93× against approved drugs, 1.42× (CI 1.32–1.53) against a fair control. | Proceed as planned. |
| **H4** | Untested, but newly feasible — 228 to 1,068 binders per structural class, where R-BIND had fewer than five for some. | **Promote.** Likely the most distinctive component. |

Neither H1 nor H4 has been established. Both require the full pipeline.

---

## 3. Why this question is well-suited to the available resources

| Requirement | Status |
|---|---|
| Data is free and public | ✅ All of it, and small |
| Runs on a laptop | ✅ No GPU, simulation, or cluster |
| Does not require prior computational experience | ✅ Skills acquired alongside |
| Cannot be pre-empted by a better-resourced group | ✅ An audit of public data cannot be scooped by holders of private data |
| Publishable either way | ✅ See §2 |
| Bounded in scope | ✅ Fixed datasets, fixed descriptor panel, fixed comparisons |

**The principal risk is drift into building a predictive model.** That would mean competing against funded groups holding private data. The defensible position is auditing.

---

## 4. Work packages

Each maps to a module in [`02-curriculum.md`](02-curriculum.md).

### Step 0 — Reproducible foundation
**~2 weeks · complete**

Version control, a pinned environment, and a strict separation between raw data — never edited — and processed data, produced only by code. Provenance recorded for every file: source, date, checksum, licence.

---

### Step 1 — Data acquisition
**~1 week · substantially complete**

ROBIN, the R-BIND supporting spreadsheets, structural data, and a protein-binder reference set.

**Completed:** ROBIN acquired and checksummed. The published binder count of 2,003 independently reproduced. The R-BIND compound count resolved at 153, settling a discrepancy the literature had left open.

**Outstanding:** three anomalies in R-BIND — one unparseable structure, four compounds that fail to reconcile between the two supporting files even after full standardisation, and one compound carrying six different structure strings.

---

### Step 2 — Curation pipeline
**~3 weeks · the most consequential step · first working version built, review outstanding**

A single script taking raw files to a clean dataset with no manual intervention: structure parsing, normalisation, salt removal, charge neutralisation, tautomer canonicalisation, and deduplication by InChIKey — **counting and recording every compound lost at each stage**.

**Done when** the log shows losses at several stages, each of which can be explained. A log reporting equal input and output counts indicates a fault.

> **Why this dominates the project.** If binders are standardised differently from controls, a property difference appears that the pipeline created. That is precisely the class of error under investigation, so committing it would be self-defeating.
>
> This is not hypothetical. The two R-BIND supporting files store identical compounds in different charge states; joining them without neutralisation matches only 32% of compounds, silently. Verified in `notebooks/02_rbind_count.py`.

---

### Step 3 — Replication gate 🚩
**~2 weeks · PASSED 2026-08-09**

> **Decision record.** Evaluated against Table S6 with `src/replication_gate.py`. **15 of 16** reproducible descriptors match the published direction and significance verdict.
>
> The deciding evidence is which side deviates. A curation defect would appear on the R-BIND side, standardised from the authors' own files; a different reference library appears only on the reference side. The R-BIND side reproduces the published means to a **median of 0.9%**, all 14 comparable descriptors within 10% — MW 404 vs 405, tPSA 103 vs 102, N 5.12 vs 5.13, total charge 1.11 vs 1.14. The reference side sits at 4.4% with four outside 10%.
>
> The single failure, HBA, deviates 0.5% on the R-BIND side against 17% on the reference side. No curation defect produces that asymmetry; a substituted reference set does.
>
> **Stated limitations of this verdict.** The paper's FDA 2020 library is not distributed, so ChEMBL_37 approved drugs were substituted — the largest deviation from the published method, and the strongest available objection to calling this a replication. ASA and relative PSA deviate ~73% on *both* sides, a surface-area definition difference that could not be resolved; direction is preserved but these two are not independently verified. Four of the paper's 20 parameters (LogD, SysRings, SysRR, VWSA) are not reproducible from their published definitions and were omitted rather than guessed.
>
> Recorded before any Step 4 analysis was run.

**Before anything novel, an already-published result must be reproduced.**

The original R-BIND versus FDA-drugs property comparison is recomputed and checked against **Table S6** of the R-BIND 2.0 supporting information — v2.0 against the FDA 2020 library filtered to the R-BIND molecular-weight range 140–706 Da, n = 1,834, compared by Mann-Whitney U.

Published means to reproduce: fraction sp³ 0.277 vs 0.453, aromatic rings 3.23 vs 1.53, stereocentres 0.409 vs 2.123, logP **1.66 vs 2.06** (RNA binders *less* lipophilic), TPSA 102 vs 79.7, MW 405 vs 349 — all P < 0.02. The only two parameters **not** significantly different are rotatable bonds (P = 0.329) and relative polar surface area (P = 0.100).

**Rationale:** an inability to reproduce a known answer means no new answer can be interpreted, since a genuine finding could not be distinguished from a defect in the code.

**Done when** a table places the recomputed values beside the published ones and any discrepancy has a stated explanation.

⚠️ This gate is evaluated against the **published** figures, not against the scouting report, which has already established expectations that could bias it.

---

### Step 4 — Matched controls
**~3 weeks · the methodological core**

For each RNA binder, non-binders are selected that are comparable in size, lipophilicity and hydrogen-bonding capacity, but structurally distinct. Any difference surviving this construction cannot be attributed to those basic properties.

Three comparison groups make this a controlled experiment rather than a single measurement:

1. **Naive** — FDA-approved drugs, as used in the original analyses
2. **Fair** — the 22,383 compounds screened in the same experiment that bound nothing
3. **Matched** — decoys constructed to match the binders on basic properties

**Done when** a figure shows all four distributions, with groups 1 and 3 visibly distinct.

The substantive decision is *which* properties to match on. Matching too few leaves confounders intact; matching too many removes the effect being measured. This judgment, and its written justification, is the intellectual centre of the work.

> **Decision record, fixed 2026-08-09, before any Step 4 result was computed.**
>
> **Matched on:** molecular weight, logP, hydrogen bond acceptors, hydrogen bond donors, rotatable bonds, net charge — the DUD-E convention (Mysinger et al., *J Med Chem* 2012, 55, 6582).
>
> **Left free to vary:** fraction sp³, aromatic ring count, stereocentre count, TPSA.
>
> **The question this makes answerable:** once size, lipophilicity, hydrogen-bonding capacity and charge are controlled, are RNA binders still flatter and more aromatic than other molecules? That is the field's central structural claim, and leaving those descriptors unmatched is what keeps it testable.
>
> **Why the field convention rather than a bespoke set.** Any scheme chosen by this project could be argued to have been picked because it produced a congenial answer. An established convention, fixed in advance and cited, cannot.
>
> **The strongest objection, stated rather than avoided.** Matching on net charge may remove real signal instead of a confounder. Positive charge is a plausible *mechanism* for binding polyanionic RNA, not merely a nuisance correlate — R-BIND's mean charge is 1.11 against 0.136 for approved drugs. Controlling for it risks subtracting the very thing that makes these molecules bind.
>
> **Mitigation:** the identical analysis is repeated with charge left free and reported alongside. If the two disagree, that disagreement is a result about mechanism and is reported as one, not resolved by preferring whichever is tidier.

---

### Step 5 — Core comparison 🎯
**~3 weeks**

The same comparison run against all three control groups, reporting for each descriptor the **effect size with bootstrap confidence intervals**, corrected for multiple testing across the panel, and the degradation curve from naive to matched controls.

**This table is the paper.** Everything preceding it is preparation; everything following is robustness.

---

### Step 6 — Promiscuity control
**~1 week · reduced from 3**

Per-compound target counts, cross-referenced against PubChem for general frequent-hitter behaviour, with the main comparison re-run on selective binders alone.

Scouting indicates this will not explain the signal. It remains in the paper as a single paragraph closing an obvious reviewer objection, rather than as a main analysis.

The narrow form of promiscuity — binding many targets within this one experiment — has been checked. The broader form, activity across unrelated assays elsewhere, has not, and is the more useful half.

---

### Step 7 — Rule evaluation
**~3 weeks**

The published STaR rules implemented exactly as specified, evaluated on public data with enrichment factors and bootstrap confidence intervals, against baselines of random selection, Lipinski's rule, QED, and a simple model. Reported under random, scaffold and cluster splits.

An unresolved definitional question sits here: relative polar surface area is not specified precisely enough in the source to reproduce. Establishing it is a methodological contribution in itself.

---

### Step 8 — Stratified analysis
**~2 weeks · promoted**

The key comparison repeated separately by RNA structural class and by assay format.

⚠️ **Group sizes are reported before any statistic drawn from them.** Where data cannot support an analysis, that is stated and the analysis stops — a legitimate finding, and the one R-BIND was forced to report.

Feasibility is established: hairpins 1,068 binders, G-quadruplexes 748, pseudoknots 444, triple helices 277, three-way junctions 228. The two datasets use different structural vocabularies, and reconciling them belongs in the methods.

---

### Step 9 — Write-up and release
**~6 weeks**

Dataset deposited with a DOI, code tagged, manuscript written, preprint posted.

Structure: the question → data provenance → curation and its losses → method → validation → results with uncertainty → limitations.

Candidate venues: *J Cheminform*, *JCIM*, *RNA*, or *Scientific Data* for the dataset alone.

---

## 5. Milestones

| Date | Milestone | Evidence |
|---|---|---|
| Aug 2026 | Setup and data acquisition | ✅ Complete |
| Aug 2026 | R-BIND count resolved | ✅ 153, verified |
| Sep 2026 | Curation pipeline operational | Script plus loss log |
| Aug 2026 | 🚩 **Replication gate passed** | ✅ 15/16 descriptors; R-BIND side within 0.9% |
| Nov 2026 | Matched controls constructed | Four-group distribution figure |
| Dec 2026 | 🎯 **Core result** | Effect-size degradation table |
| Feb 2027 | Robustness checks complete | Promiscuity and stratified analyses |
| Apr 2027 | Full draft | Four pages, three figures |
| Jun 2027 | Preprint posted | Public link |

---

## 6. Risks

| Risk | Likelihood | Mitigation |
|---|---|---|
| Drift into model-building | High | Re-read §3. The project is an audit. |
| Recomputed values disagree with published ones | Medium | Expected. Software versions and curation choices shift numbers. Document the difference; it becomes a contribution. |
| Confirmation bias from the scouting run | High | The replication gate is evaluated against published figures. Expectations recorded before each analysis. |
| Pre-emption | Low | Open since December 2025 and untaken. The stratified analysis remains distinct regardless. |
| Loss of momentum over ten months | Real | Milestones spaced ~6 weeks, each producing a visible artifact. |

---

## 7. Working rules

1. **`data/raw/` is never edited by hand.** Every transformation occurs in code.
2. **Notebooks are restarted and run top to bottom before results are trusted.**
3. **Every compound discarded is counted, with a stated reason.** Curation losses are results.
4. **Effect sizes accompany every significance test.** A p-value alone is not a finding.
5. **Splits are never random where a scaffold, cluster or temporal split is available**, and all are reported.
6. **Negative results are reported.** "The difference disappeared under proper controls" is the most likely outcome and the point of the exercise.
7. **Limitations are stated before a reviewer states them.**
8. **Any number that cannot be explained to a chemist in two minutes is not yet understood.**
