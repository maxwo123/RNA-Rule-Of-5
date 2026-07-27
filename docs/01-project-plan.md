# Project Plan

**Title (working):** *Does RNA-privileged chemical space survive a property-matched control? An artifact-controlled re-evaluation of RNA-binder-likeness rules on public data.*

**Timeline:** August 2026 → June 2027 (summer sprint + two academic terms, part-time)
**Target output:** a preprint on chemRxiv or bioRxiv, a public curated dataset with a DOI, and a reproducible codebase.

---

## 1. The question, stated precisely

> **When "non-binders" are matched to RNA binders on basic physicochemical properties, and when assay-format artifacts and general promiscuity are controlled for, how much of the reported separation between RNA-binding and non-RNA-binding chemical space remains?**

The literature reports that RNA binders are more aromatic, flatter, more lipophilic and more cationic than protein-targeted drugs, and packages this as design guidance for screening libraries. Two 2025–2026 papers show that *machine learning models* trained on these comparisons are substantially exploiting set-composition artifacts rather than RNA recognition. **Nobody has run the same control on the descriptor-level claims themselves.**

---

## 2. Hypotheses

These are written so they can be *wrong*. If you can't imagine the result that would falsify a hypothesis, it isn't one.

| # | Hypothesis | Falsified if… |
|---|---|---|
| **H1** | The physicochemical separation between RNA binders and non-binders shrinks substantially when the negative set is property-matched rather than arbitrarily chosen (FDA drugs / BindingDB). | Effect sizes for the key descriptors (aromatic rings, fraction sp³, logP, charge) are statistically indistinguishable between the matched and unmatched comparisons. |
| **H2** | A meaningful fraction of apparent "RNA-privileged" character is explained by **promiscuity / frequent-hitter behavior** in the small-molecule microarray assay, not RNA-specific recognition. | RNA-binder property signatures are unchanged after removing compounds that hit many unrelated targets, and after stratifying by number of RNA targets hit. |
| **H3** | The **STaR rules'** enrichment on fully public data, evaluated with chemical-cluster splits and proper confidence intervals, is small (point estimate ~1.3×) and its confidence interval includes values of little practical use. | The rules show enrichment substantially and reliably above ~1.5× with a CI excluding 1.0, robust across splits. |
| **H4** | Whatever signal survives is **not uniform across RNA structural classes** (hairpin, bulge, internal loop, G-quadruplex, riboswitch) or across **assay types**. | Property signatures are statistically consistent across structural classes and assay formats. |

**Note the framing.** You are not trying to prove the rules are wrong. H1–H4 could all come out the other way, and that would be a *better* paper: the first independent, artifact-controlled validation of RNA-privileged chemical space on auditable public data. Both outcomes publish. That is the mark of a well-chosen question.

---

## 3. Why this is the right project for you specifically

| Requirement | Status |
|---|---|
| Uses only public data | ✅ ROBIN (CC BY 4.0), R-BIND SI, HARIBOSS (CC0), ChEMBL, PubChem |
| Runs on a laptop | ✅ No GPU, no docking, no MD, no structure prediction |
| Doesn't require prior comp-chem background | ✅ RDKit descriptors + pandas + scikit-learn + careful statistics |
| Doesn't compete with funded labs on their turf | ✅ It's an audit, not a model. Nobody with proprietary data can scoop an audit *of public data*. |
| Both outcomes are publishable | ✅ See §2 |
| Bounded scope | ✅ Fixed datasets, fixed descriptor panel, fixed comparisons |
| Teaches transferable skills | ✅ Curation, splitting, matched controls, enrichment statistics — the core competencies of computational drug discovery |

**The failure mode to guard against** is scope creep into model-building. If you find yourself training a graph neural network, you have left the project. Write that on a sticky note.

---

## 4. Work packages

Each WP maps onto a curriculum module (see [`02-curriculum.md`](02-curriculum.md)). You learn the skill by doing the work package — there is no separate "practice" phase.

### WP0 — Reproducible foundation
**Module 1 · ~2 weeks**

- `uv` project, locked dependencies, `src/` + `notebooks/` + `data/raw|processed` structure
- Git/GitHub workflow, `.gitignore` that keeps large raw data out of version control
- A `data/raw/PROVENANCE.md` recording, for every file: URL, download date, SHA-256, license, and citation

**Done when:** a stranger can clone the repo, run `uv sync`, and execute a notebook end-to-end.

---

### WP1 — Data acquisition
**Module 2 · ~1 week**

Download and checksum:
- ROBIN (GitHub CSVs + Figshare)
- R-BIND 2.0 supporting information spreadsheets
- HARIBOSS compound export
- A ChEMBL protein-binder reference set (via `chembl_webresource_client`)
- FDA-approved drug set (for replicating the original comparison)

**Deliverable:** `data/raw/` populated, `PROVENANCE.md` complete.

**First real finding to record:** resolve the R-BIND 2.0 count discrepancy (153 vs 164 vs 175). Write down the actual number and how you determined it. This goes in the paper's methods.

---

### WP2 — Curation and standardization pipeline
**Module 3 · ~3 weeks · This is the most important WP in the project**

Build `src/curate.py` — a single script, raw → clean parquet, zero manual steps:

1. Parse SMILES; log and quarantine failures
2. `rdMolStandardize`: `Normalizer` → `LargestFragmentChooser` (salt strip) → `Uncharger` → canonical tautomer
3. Deduplicate on **InChIKey after standardization**, never on raw SMILES
4. Apply explicit inclusion filters (MW range, element whitelist) with a logged count at each step
5. Emit a curation log: N in, N out, N lost at each stage, and why

**Done when:** the log shows a nonzero loss at multiple stages and you can explain every one. *If your log says "3,412 in, 3,412 out," you did it wrong.*

---

### WP3 — Replication checkpoint 🚩
**Module 4 · ~2 weeks · Go/no-go gate**

**Before doing anything novel, reproduce the published result.** Compute the R-BIND-vs-FDA property comparison from Morgan 2017 / R-BIND 2.0 and check whether you recover:

- fraction sp³ significantly lower in R-BIND (p<0.001)
- aromatic rings significantly higher (p<0.001)
- logP higher
- stereocenters lower
- MW/TPSA/rotatable bonds *not* significant in the n=104 set

**Why this gate exists:** if you cannot reproduce a known answer, every novel result you produce afterwards is uninterpretable. This is also the single most valuable thing a self-taught beginner can have — a ground truth to check yourself against.

**Done when:** you have a table comparing your numbers to the published numbers, and any discrepancy is explained (different descriptor implementation, different standardization, different compound count).

---

### WP4 — Property-matched decoy construction
**Module 5 · ~3 weeks · The methodological core**

Implement DUD-E-style matched decoy selection: for each RNA binder, draw N non-binders matched on molecular weight, cLogP, HBD, HBA, rotatable bonds, and net formal charge, while being *dissimilar* by ECFP4 Tanimoto (so they're property-matched but structurally distinct).

Build **three** negative sets so the comparison is a controlled experiment, not a single number:
- **N1 — naive:** FDA drugs (what the 2017 paper used)
- **N2 — assay-internal:** ROBIN compounds that were screened but did *not* hit any RNA (the fairest available negative)
- **N3 — property-matched:** decoys matched to the binders as above

**Deliverable:** `src/match_decoys.py` + a figure showing the property distributions of all four sets (binders, N1, N2, N3) overlaid, demonstrating the matching worked.

---

### WP5 — The core comparison 🎯
**Module 6 · ~3 weeks**

Re-run the full descriptor comparison across all three negative sets. For each of ~20 descriptors report:

- Effect size (Cliff's delta or standardized mean difference) **with bootstrap confidence intervals** — *not* just p-values, which are meaningless at these sample sizes without effect sizes
- Multiple-testing correction (Benjamini–Hochberg) across the descriptor panel
- The degradation curve: how each effect size changes from N1 → N2 → N3

**This table is the paper.** Everything before it is setup; everything after is robustness.

---

### WP6 — Promiscuity and assay-artifact control
**Module 7 · ~3 weeks**

- Compute, for each ROBIN hit, the number of distinct RNA targets it hit (ROBIN reports 36 targets; 36% of hits were promiscuous)
- Cross-reference against PubChem BioAssay activity counts for general frequent-hitter behavior
- Apply PAINS filters and aggregation alerts via RDKit
- Re-run WP5 on the **selective** binders only (hit ≤2 targets) versus the promiscuous ones

**The question:** is "RNA-binder-likeness" partly just "microarray-frequent-hitter-likeness"? This tests H2 and is the most novel single component of the project.

---

### WP7 — Rule evaluation under honest splits
**Module 8 · ~3 weeks**

- Implement the STaR 2-of-4 filter exactly as published
- Evaluate on public data: pass rates, enrichment factor at 1%/5%, BEDROC, PR-AUC — each with bootstrap CIs
- Compare against baselines: random, Lipinski Ro5, QED, and an ECFP4 + random forest model
- Evaluate under **random / Murcko scaffold / Butina cluster** splits and report the full degradation curve

**Expected:** enrichment near the ~1.3× the STaR authors themselves report on ROBIN, with a CI that tells you how seriously to take it.

---

### WP8 — Stratified robustness
**Module 9 · ~2 weeks**

Re-run the key comparison stratified by:
- **RNA structural class** (from R-BIND annotations / HARIBOSS): hairpin, bulge, internal loop, G-quadruplex, dsRNA
- **Assay type** (R-BIND records this): FID, SPR, ITC, NMR, MS, cellular

⚠️ **Check the per-stratum N before committing to this WP.** R-BIND 2.0 couldn't analyze triple helices or riboswitches at all because they had <5 ligands each. If your strata are too small, report that as a finding ("the public data cannot support motif-specific rules") rather than forcing an underpowered analysis.

---

### WP9 — Write-up and release
**Modules 10–11 · ~6 weeks**

- Deposit the curated dataset on Zenodo with a DOI, CC BY 4.0
- Tag a release of the code
- Write the preprint: question → data → curation (with losses) → replication check → matched-control result → robustness → limitations
- Post to chemRxiv (chemistry-leaning) or bioRxiv
- Email it, with the repo link, to a UCI pharm-sci or chemistry PI

**Candidate journals if you go further:** *J Cheminform* (Research or Data Note — most accessible high-quality venue for exactly this kind of audit), *JCIM* (explicitly hospitable to critical and negative methodology), *RNA*, *Scientific Data* (for the dataset alone).

---

## 5. Milestones

| Date | Milestone | Evidence it happened |
|---|---|---|
| **Mid-Aug 2026** | Environment + repo working | Someone else can clone and run it |
| **End Aug 2026** | All raw data downloaded and documented | `PROVENANCE.md` complete with checksums |
| **Mid-Sep 2026** | Curation pipeline runs end-to-end | `curate.py` + curation log |
| **End Sep 2026** | 🚩 **Replication gate passed** | Table of my numbers vs published numbers |
| **Nov 2026** | Matched decoy sets built | Four-way property distribution figure |
| **Dec 2026** | 🎯 **Core result in hand** | The effect-size degradation table |
| **Feb 2027** | Promiscuity control complete | Selective vs promiscuous comparison |
| **Mar 2027** | Rule evaluation + splits complete | Enrichment table with CIs |
| **Apr 2027** | Full draft | 4-page preprint-format document |
| **Jun 2027** | Preprint posted, dataset DOI issued | chemRxiv/bioRxiv link |

---

## 6. Risks and what to do about them

| Risk | Likelihood | Mitigation |
|---|---|---|
| **Scope creep into model-building** | High | The sticky note. Re-read §3. If you're training a GNN, stop. |
| Can't reproduce published descriptor values | Medium | Expected and fine — different RDKit versions and standardization choices shift numbers. Document the discrepancy; it becomes a methods contribution. |
| Per-stratum N too small in WP8 | High | Pre-plan to report "the data cannot support this" as the finding. Don't force it. |
| Someone publishes this first | Low | It's been open since Dec 2025 and nobody has taken it. If it happens, your replication + promiscuity angle is still distinct. |
| RNAdecoyDB becomes public mid-project | Medium | This is *good* — use it as an external validation of your own matching, and cite it. Recheck quarterly. |
| Paywalled key paper (Wen 2026) | Certain | UCI library access. Do this in week 1, not month 6. |
| Losing motivation over a long timeline | Real | The milestones above are deliberately spaced ~6 weeks apart. Each produces a visible artifact. Ship something every month. |

---

## 7. Ground rules

Adopted deliberately, because they are the habits that separate work that holds up from work that doesn't.

1. **`data/raw/` is read-only, forever.** Every transformation happens in code.
2. **Restart-and-run-all before every commit.** Out-of-order notebook execution means your results are unreproducible and possibly wrong.
3. **Log every compound you lose and why.** Curation losses are results, not embarrassments.
4. **Effect sizes with confidence intervals, always.** A p-value without an effect size is not a finding.
5. **Never split randomly** when a scaffold, cluster, or temporal split is available — and report all of them.
6. **Report negative results.** "The descriptor didn't separate the classes after matching" is the most likely outcome of this project and it is the point.
7. **State limitations before a reviewer does.** Section 7 of your preprint should be the most honest part of it.
8. **If you can't explain a number to a chemist in two minutes, you don't understand it yet.**
