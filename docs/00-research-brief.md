# Background: What This Project Is About

*This document explains the field, the open question, and why it remains open. It should be read before the project plan.*

*Unfamiliar terms are defined in [`04-glossary.md`](04-glossary.md).*

---

## 1. Why RNA is worth targeting

Almost every drug in clinical use works by binding a **protein** — the standard picture from introductory biology, in which a drug fits into a pocket on an enzyme or receptor and changes what it does.

The limitation is arithmetic. Only about 1.5% of the human genome codes for protein. Around 70–80% of it is transcribed into RNA. Drugs that bind **RNA** would therefore open access to a far larger set of targets, including many diseases currently untreatable because the protein involved offers no pocket a small molecule can occupy.

This was long considered impossible. Then in 2020 the FDA approved **risdiplam**, an oral small molecule that treats spinal muscular atrophy by binding an RNA and changing how it is spliced. It works, and it is an ordinary small molecule taken as a pill.

The field is therefore real, but young, and two facts should temper enthusiasm:

- A closely related drug, **branaplam**, was discontinued in clinical trials after causing nerve damage. The explanation appears to be selectivity: risdiplam recognises essentially one RNA sequence pattern, while branaplam recognises two and consequently bound far more RNAs than intended.
- Risdiplam does not work the way most computational research assumes. It does not occupy a deep pocket in the RNA. It acts more like a glue, stabilising a point where RNA and a protein meet.

**The summary: RNA is druggable, selectivity is the hard part, and the field's one clear success does not cleanly validate the approach most computational work is built around.**

---

## 2. The Rule of Five, and why it may not apply

### What the rule is

In 1997 Christopher Lipinski examined drugs that work when swallowed and observed a pattern. Absorption tended to be poor when a molecule had:

- more than 5 hydrogen bond donors
- more than 10 hydrogen bond acceptors
- molecular weight above 500
- logP above 5

This became **Lipinski's Rule of Five**, among the most cited ideas in drug discovery. It is not a law of nature but a rough filter that spares chemists from pursuing molecules that will never become pills.

### ⚠️ The most important distinction in this document

**Lipinski's rule predicts absorption, not binding.**

It answers one question: *if this is swallowed, will it reach the bloodstream?* That concerns crossing membranes and surviving the gut. Lipinski stated explicitly that the rule says **nothing** about whether a molecule binds anything. A compound can satisfy all four criteria and be entirely inert.

The rules now proposed for RNA — the STaR rules in the next section — answer a **different question**: *will this molecule bind RNA?*

| The question | The rule | What it concerns |
|---|---|---|
| Will it reach the bloodstream? | Lipinski's Rule of Five | Absorption |
| Will it bind the target? | STaR / "RNA rules" | Target engagement |

These are not competing rules, and neither replaces the other. **An oral RNA drug must satisfy both.** Risdiplam binds RNA *and* is absorbed well enough to be a pill.

What the RNA field borrowed from Lipinski was the **format** — a handful of numeric cutoffs — not the purpose. The name "a Rule of Five for RNA" is partly a branding decision. Keeping the two apart makes much of this literature clearer.

*(This repository is named `RNA-Rule-Of-5` because that is how the field refers to the idea. Strictly, what is under test is a Lipinski-**style** rule for RNA binding, not Lipinski's rule itself.)*

### Why a separate rule might be needed

Lipinski built his rule entirely from drugs that bind proteins. RNA differs from protein in almost every relevant respect:

| | Protein target | RNA target |
|---|---|---|
| **Charge** | Mixed, locally variable | Uniformly negative backbone |
| **Building blocks** | 20 amino acids, diverse side chains | 4 chemically similar bases |
| **Pocket shape** | Often deep and enclosed | Often shallow and open, groove-like |
| **Dominant interaction** | H-bonds, shape fit, hydrophobic burial | Stacking, plus electrostatics |
| **Flexibility** | Relatively rigid | Highly dynamic, interconverting states |

It is therefore entirely reasonable to expect molecules binding RNA to look chemically different from those binding proteins.

**The real question is whether that difference is useful.** There is a substantial gap between:

- *Descriptive:* "the RNA binders currently known look like this"
- *Predictive:* "molecules built to look like this will bind RNA"

The field has treated a descriptive observation as predictive. That is the gap this project addresses.

### What exactly is under test

This distinction is subtle and separates a careful conclusion from an overstated one. The reasoning in the literature runs:

1. RNA is chemically unlike protein, so RNA binders may be different too — *a plausible motivation, and **not** what this project tests.*
2. This was measured: RNA binders differ from FDA-approved drugs in these properties — ***the evidence, and what this project tests.***
3. Therefore RNA binders occupy distinct chemical space, so screening libraries should be designed accordingly — *the conclusion built on top.*

**The project attacks the measurement in step 2**, on the grounds that the comparison group was chosen badly. Step 1 is sound and is left alone.

This governs how the conclusion must be written. Even if every difference collapses under fair controls, the supportable claim is **not** "RNA binders are chemically unremarkable." It is **"good evidence that they are distinct does not currently exist."**

Those are different statements, and a reviewer will notice if they are blurred.

### The one-sentence version

> *The claim is that RNA-binding molecules occupy their own region of chemical space, based on comparing them against approved drugs. That comparison carries serious confounds. This project rebuilds it with fair controls to determine how much of the difference is real.*

---

## 3. What has been published so far

Two groups have addressed this. Neither answer is settled.

### Answer A: R-BIND (Hargrove lab)

This group assembled **R-BIND**, a hand-curated set of small molecules with demonstrated activity through an RNA target, and compared its physicochemical properties against FDA-approved drugs.

The reported result: relative to approved drugs, RNA binders are **flatter, more aromatic, more polar, heavier and more positively charged**, with fewer stereocenters.

> ⚠️ **Take these directions from the published table, not from summaries.** Read directly from Table S6 of the R-BIND 2.0 supporting information (v2.0 versus the MW-filtered FDA 2020 library, n = 1,834):
>
> | | FDA | R-BIND | P |
> |---|---|---|---|
> | logP | 2.06 | **1.66** | 0.018 |
> | tPSA | 79.7 | **102** | < 0.001 |
> | MW | 349 | **405** | < 0.001 |
> | Fsp³ | 0.453 | **0.277** | < 0.001 |
> | aromatic rings | 1.53 | **3.23** | < 0.001 |
> | stereocentres | 2.123 | **0.409** | < 0.001 |
> | rotatable bonds | 5.24 | 5.79 | 0.329 |
> | relative PSA | 0.169 | 0.186 | 0.100 |
>
> RNA binders are **less** lipophilic and **more** polar than approved drugs, and molecular weight and TPSA **are** significantly different. Only rotatable bonds and relative polar surface area are not. Table S7 gives the same directions for v1.2, so this is not a version artifact.

**Limitations that matter:**

- The database contains **153 small molecules** — very small for any claim about chemical space.
- The literature cutoff is **December 2019**, so the data is over six years old.
- Inclusion and exclusion were decided by human judgment, compound by compound.
- Only molecules with demonstrated biological activity are included, so compounds that bind RNA in vitro but were never tested in cells are systematically absent.
- The database website is **dead** (`rbind.chem.duke.edu` no longer resolves). The data survives only in supporting information files attached to the published papers.

> ✅ **Resolved by this project.** The published text reports 153 molecules, the supporting spreadsheet contains 1,494 rows, and 159 unique IDs appear. These count different things: rows are individual measurements; six compounds are entered twice with A/B suffixes for separate assay contexts, confirmed identical by structure. **The correct figure is 153.** See `notebooks/02_rbind_count.py`.

### Answer B: The STaR rules (Serna Bio)

This is the only published rule shaped like Lipinski's — explicit numbers, pass or fail.

A molecule passes if it meets **at least 2 of 4**:

| Property | Threshold |
|---|---|
| logP | at least 1.5 |
| Molar refractivity | at least 130 |
| Aromatic rings | at least 4 |
| Relative polar surface area | at most 0.30 |

All four point the same direction as R-BIND: greasier, bulkier, flatter, more aromatic.

**Reported performance:**

| Tested against | Binders passing | Non-binders passing |
|---|---|---|
| Proprietary internal data | over 50% | 29% |
| **ROBIN (public)** | **34%** | **26%** |
| A generic FDA drug library | ~33% | — |

The middle row deserves attention. On the only public dataset with a fair comparison group, the rule separates binders from non-binders 34% to 26%. Roughly a third of ordinary approved drugs also pass.

**Status:** this remains an **unreviewed preprint after roughly two and a half years**, with very few citations. Neither of the field's two most thorough 2025 reviews mentions it.

### The machine learning result: ROBIN

A third group ran a far larger experiment, testing **24,572 molecules against 36 targets** — over 1.6 million measurements — and identifying **2,003 molecules that bind at least one RNA**.

A model trained to separate RNA binders from approved drugs scored **AUROC 0.87**, which appears excellent.

The authors themselves flagged three concerns: their method requires a chemical handle for attachment to a glass slide, so molecules lacking one were never tested; **36% of hits bound multiple unrelated RNAs**; and their model failed on validated compounds from the published literature.

**This is the primary dataset for this project.** It is public, free, and distributed as a single CSV.

---

## 4. The problem: an unfair comparison

This section is the substance of the project.

### The reasoning being used

1. RNA binders differ from approved drugs in properties X, Y, Z
2. *therefore* binding RNA requires molecules with X, Y, Z
3. *therefore* screening libraries should be built around X, Y, Z

**Step 1 is a sound measurement.** RNA binders genuinely are flatter, greasier and more aromatic than approved drugs. This is not disputed, and this project does not overturn it.

**The failure is between steps 1 and 2** — the inference from "these two groups differ" to "they differ *because of RNA*."

### Why that inference fails

The situation is a control problem of the ordinary experimental kind. In a laboratory experiment where treated samples were prepared fresh and controls came from a batch made a month earlier by someone else, any measured difference would be uninterpretable. Too many things differ simultaneously.

RNA binders and FDA-approved drugs differ for at least four reasons unrelated to RNA:

**Approved drugs are a heavily filtered set.** They were selected over decades for oral absorption, safety and metabolic stability — and, since 1997, actively screened against Lipinski's rule itself. Approved drugs have been *pruned to look a particular way*. Any unpruned collection will differ from them.

**RNA binders here come from a commercial screening library.** Such collections are assembled by combinatorial chemistry to cover chemical space cheaply, not to resemble drugs. Screening-library compounds differ from approved drugs regardless of what they bind.

**The assay constrains what can be tested.** ROBIN attaches compounds to a glass slide through specific chemical handles. A molecule without one was never in the experiment. "RNA binder" therefore partly means "compound compatible with this assay format."

**Promiscuous molecules bind indiscriminately.** Flat, greasy, aromatic compounds adhere to many things non-specifically. If the binder set is enriched in such compounds, it will appear flat and aromatic whether or not RNA is involved.

Each of these is a **confounder** — something differing between the groups alongside the variable of interest.

### What the recent literature showed

In late 2025 and 2026, two independent groups published evidence that models trained on these comparisons exploit exactly this problem.

One demonstrated that the **same model** scores AUROC 0.899 or 0.784 depending solely on which non-binder set it is evaluated against — a swing of 0.115 produced by a choice that should be irrelevant.

The same work included a decisive control: the RNA targets were randomly permuted, so the model's information about which RNA it was looking at became meaningless. **Performance changed by 0.2%.** The model had never used the RNA. It was reading the molecules alone.

This is **shortcut learning** — reaching the right answer through an irrelevant cue rather than genuine understanding.

Supporting information from the second group quantifies the consequence. A model trained on naive negatives scored AUROC 0.598 on an external benchmark; trained on property-matched decoys, 0.899. On a second benchmark the naive model scored 0.433 — worse than random. **A mismatched negative set does not merely inflate a score; it prevents the model from learning anything transferable.**

### Why the question remains open

The logical core:

> **A property rule and a property shortcut are the same object viewed from different angles.**

If a rule separates RNA binders from approved drugs using only physicochemical descriptors, that is *either* real chemistry *or* a description of how the two groups were assembled differently.

The published work establishes that **models** suffer from this. **Nobody has asked whether the property rules themselves survive the same control.**

Both outcomes are worth publishing. If the rules largely collapse under fair controls, that is a warning the field needs. If they survive, it is the first independent confirmation on public, auditable data.

### The counter-argument, which must be engaged

It would be wrong to conclude the differences are fabricated. One of the 2025 papers independently reproduces genuine distributional differences with sound physical explanations. RNA's backbone is negatively charged throughout, so an RNA binder essentially cannot carry a net negative charge — basic electrostatics, not artifact. Stacking against nucleobases plausibly accounts for some of the additional aromatic rings.

**The defensible position: the differences are real but smaller than advertised, and have been mistaken for predictive power that has never been demonstrated.** The task is to measure how much survives, not to demolish.

---

## 5. Other unsolved problems in this field

Context only. None of these are within scope.

| Problem | Confidence it is unsolved |
|---|---|
| **Structural data is scarce.** Fewer than 50 high-quality structures of RNA with a small molecule bound exist, against hundreds of thousands for proteins. | Certain; unchanged since 2022. |
| **No RNA drug was found using these rules.** Risdiplam and every other clinical candidate emerged from screening, not property filters. | Certain. |
| **Assay format changes the answer.** The same 804 molecules tested against the same RNA two ways gave 15 hits and 27 hits, with only 9 in common. | Certain, documented within the field. |
| **Molecules bind RNA non-specifically.** Ordinary drug-like compounds bind common RNA motifs through charge and hydrogen bonding alone. No property rule addresses selectivity. | Certain. |
| **Whether rules differ between RNA motifs is unknown** — too few known molecules per motif to test. | Open, barely studied. |
| **Docking performs poorly on RNA.** The best programs recover the correct pose about half the time; one prominent model scored at chance on this dataset. | Certain, with published numbers. |
| **No standard benchmark exists.** Protein drug discovery has agreed test sets; RNA has no equivalent. | Certain. |

---

## 6. Available data

### Primary sources

| Dataset | Description | Size | Access |
|---|---|---|---|
| **ROBIN** | The primary dataset. 24,572 molecules × 36 targets, 2,003 RNA binders. On GitHub. | 3.5 MB CSV | CC BY 4.0 |
| **R-BIND 2.0** | 153 curated compounds. Exists only as spreadsheets attached to the paper. | Small | Open |
| **HARIBOSS** | Structures of RNA with bound ligands. | 531 compounds | CC0 |
| **ChEMBL** | Molecules and activities against protein targets. The comparison set. | Large | CC BY-SA 3.0 |
| **PubChem** | Cross-assay activity, for assessing general promiscuity. | Very large | Public domain |

### Documented traps

**The ChEMBL RNA trap.** ChEMBL appears to hold ~66,000 activity measurements against RNA. About **64,700 are against a single target** (the microRNA miR-21). Everything else combined is roughly 1,461.

**The structure database trap.** Queries for RNA structures with "a molecule" bound return counts including magnesium ions, sodium ions and cryoprotectants, overstating real drug-like ligands by roughly 3.5×.

**The units trap.** ROBIN's hit-rate table lists values such as `0.53` with no units label. That is **0.53 percent**, not 53%. Misreading it implies half the library binds that target, which is impossible for a screen.

**The R-BIND charge trap.** The two R-BIND supporting files store the same compounds in different chemical forms — Info_A charged, Info_B neutral. Joining them on structure without neutralising matches only 32% of compounds; after neutralising, 94%. Confirmed in `notebooks/02_rbind_count.py`.

### Unavailable

Not to be relied on in any plan: **Inforna** (not public, commercially held), **RNAdecoyDB** (announced 2026, no download exists), **NALDB** and **RNALID** (sites dead), **PDBbind+** (login required).

---

## 7. Approaches to avoid

Every entry is either already published or known not to work.

| Approach | Why not |
|---|---|
| "Compare R-BIND properties to FDA drugs" | Done in 2017, repeated in 2022 and 2023. No remaining novelty. |
| "Train a model to separate RNA binders from protein binders" | Done in 2023 — and shown in 2026 to be largely a shortcut. Repeating it recreates a known artifact. |
| "Derive a new rule from R-BIND" | A company attempted this with a private dataset over 1,000× larger and has not cleared peer review in two and a half years. 153 molecules will not improve on it. |
| "Dock molecules against RNA and report hits" | Pose recovery is around 50%; the leading model scores at chance on this data. Unpublishable without wet-lab follow-up. |
| Anything requiring new software, simulation, or laboratory work | Multi-year work for a funded group. |

**The principal risk is not difficulty. It is drift into building a predictive model**, which would mean competing directly with funded companies holding private data. The defensible ground is auditing and evaluation, where the data is public and the gap is real.

---

## 8. Reading list, in order

1. **Karroucha et al. 2025**, [arXiv:2512.15645](https://arxiv.org/abs/2512.15645) — free, open access. The best introduction to the field and to the shortcut problem. **Start here.**
2. **Morgan et al. 2017** ([PMC5752130](https://pmc.ncbi.nlm.nih.gov/articles/PMC5752130/)) — the original property comparison under re-examination.
3. **Donlic et al. 2022** ([PMC9343015](https://pmc.ncbi.nlm.nih.gov/articles/PMC9343015/)) — R-BIND 2.0, plus the supporting information files.
4. **Yazdani et al. 2023** ([PMC9992102](https://pmc.ncbi.nlm.nih.gov/articles/PMC9992102/)) — the ROBIN paper, source of the primary dataset.
5. **Allen et al. 2024** ([bioRxiv](https://www.biorxiv.org/content/10.1101/2024.01.31.578268v1)) — the STaR rules under test.
6. **Mysinger et al. 2012**, *J Med Chem* 55, 6582 — not about RNA. The origin of the matched-decoy technique this project implements. Read as a methods paper.
7. **Wen et al. 2026**, *J Chem Inf Model* 66, 6403 — the shortcut learning paper. Main text paywalled; the supporting information is available and contains the key table.
8. **Kelly et al. 2021**, *RNA* 27, 12 — non-specific binding to RNA. A useful corrective.

One blog post carries comparable weight: Pat Walters, ["Some Thoughts on Splitting Chemical Datasets"](http://practicalcheminformatics.blogspot.com/2024/11/some-thoughts-on-splitting-chemical.html), on the most common way computational chemists mislead themselves.

---

## 9. Unverified claims in this document

Stated for honesty about its limits:

- The figure that 97% of RNA binders satisfy Lipinski's rule originates from a **company blog post**, not the published preprint.
- Several publisher sites block automated access, so some details here derive from abstracts and indexed metadata rather than full text.
- The STaR relative polar surface area definition is not stated precisely enough in the source to reproduce; the approximation used here (TPSA ÷ Labute surface area) yields a 28.4% pass rate against the 34% published.
