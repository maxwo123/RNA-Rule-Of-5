# Research Brief: Where the Gap Is

*Compiled 27 July 2026. This document explains the field, the open question, and why it's open. Read it before the project plan.*

---

## 1. Why anyone cares about RNA as a drug target

For most of pharmaceutical history, "drug target" meant "protein." Roughly 1.5% of the human genome codes for protein, but ~70–80% of it is transcribed into RNA. If you can drug RNA, the addressable target space expands enormously — including targets long considered "undruggable" because their protein products have no pocket a small molecule can grab.

The field has one unambiguous clinical proof point:

**Risdiplam** (Evrysdi, Roche/PTC/SMA Foundation, FDA-approved August 2020) treats spinal muscular atrophy by binding the *SMN2* pre-mRNA and shifting splicing so that exon 7 is retained, producing functional SMN protein. It is an orally bioavailable small molecule acting on RNA.

Two cautionary counterweights sit right next to it:

- **Branaplam**, a chemically related splicing modifier, was discontinued in Phase 2b for peripheral neuropathy. The mechanistic explanation is selectivity: risdiplam recognizes essentially one sequence motif, branaplam recognizes two and therefore engages far more 5′ splice sites across the transcriptome. *(Nucleic Acids Res 2023, 51:5948)*
- Risdiplam is, uncomfortably for the field's computational program, best described as a **molecular glue** — it stabilizes an RNA–protein interface (U1 snRNP/FUBP1 at the SMN2 exon 7 5′ splice site) rather than sitting in a deep RNA pocket. Most computational RNA drug discovery models the "ligand in an RNA pocket" paradigm that risdiplam doesn't quite exemplify.

**The takeaway that frames this whole project:** RNA is druggable, but selectivity is the binding constraint, and the field's flagship success does not straightforwardly validate the computational paradigm being built around it.

---

## 2. The specific question: is there an "RNA Rule of 5"?

### 2.1 What Lipinski's rule is, and why it might not transfer

Lipinski's Rule of Five (1997) is an empirical filter for oral bioavailability: poor absorption is likely if a molecule has >5 hydrogen bond donors, >10 acceptors, molecular weight >500 Da, or logP >5. Related filters followed — Veber (rotatable bonds, TPSA), QED (a continuous "drug-likeness" score), PAINS (frequent-hitter substructure alerts).

Every one of these was fit to, or validated against, **protein-targeted oral drugs**.

The *a priori* case that RNA is different:

| Property | Protein binding site | RNA binding site |
|---|---|---|
| Charge | Mixed, locally variable | Uniformly polyanionic backbone |
| Chemical alphabet | 20 amino acids, diverse side chains | 4 chemically similar nucleotides |
| Pocket shape | Often deep, enclosed, hydrophobic | Often shallow, solvent-exposed, groove-like |
| Dominant interaction | H-bonding, hydrophobic burial, shape complementarity | Stacking, electrostatics, H-bonding |
| Dynamics | Relatively rigid on ligand-binding timescales | Highly flexible; multiple conformational states |

So it is entirely reasonable to expect RNA binders to occupy different property space. The empirical question is whether they *measurably* do — and, crucially, whether that difference is **predictive** (useful for designing screening libraries) or merely **descriptive** (a post-hoc observation about a small, biased set of known compounds).

### 2.2 Candidate answer A — R-BIND / "RNA-privileged chemical space" (Hargrove lab)

The Hargrove lab (Duke → University of Toronto) built **R-BIND**, a hand-curated database of small molecules with demonstrated *bioactivity* through an RNA target, and compared its physicochemical properties to FDA-approved drugs.

| Paper | Reference |
|---|---|
| Founding analysis (n=104) | Morgan BS, Forte JE, Culver RN, Zhang Y, Hargrove AE. *Angew Chem Int Ed* **2017**, 56(43), 13498–13502. [doi:10.1002/anie.201707641](https://doi.org/10.1002/anie.201707641) · PMC5752130 |
| R-BIND v1 database | Morgan BS *et al.* *ACS Chem Biol* **2019**, 14(12), 2691–2700. [doi:10.1021/acschembio.9b00631](https://doi.org/10.1021/acschembio.9b00631) |
| R-BIND 2.0 (n=188) | Donlic A *et al.* *ACS Chem Biol* **2022**, 17(6), 1556–1566. [doi:10.1021/acschembio.2c00224](https://doi.org/10.1021/acschembio.2c00224) · PMC9343015 |
| Prospective library test (DRTL) | Wicks SL, Morgan BS, Wilson AW, Hargrove AE. *bioRxiv* **2023**. [doi:10.1101/2023.07.31.551350](https://doi.org/10.1101/2023.07.31.551350) · PMC10418101 — **still an unpublished preprint** |
| ML/computational review | Bagnolini G, Luu TB, Hargrove AE. *RNA* **2023**, 29(4), 473–488. [doi:10.1261/rna.079497.122](https://doi.org/10.1261/rna.079497.122) · PMC10019373 |

**Reported findings (Morgan 2017, n=104, Mann–Whitney U, p<0.05):**

- **Not significantly different from FDA drugs:** MW, HBA, rotatable bonds, TPSA
- **Higher in R-BIND:** logP/logD, HBD, total positive charge (~one positive charge per 250–350 Da), aromatic rings (p<0.001), heteroatom-containing rings (p<0.001), nitrogen count
- **Lower in R-BIND:** fraction sp³ carbon (p<0.001), stereocenters (p<0.001), oxygen count (p<0.001)
- **Shape:** 72% of R-BIND small molecules fall in the "rod-like" region of principal-moment-of-inertia space vs 56% of FDA drugs (K–S test, p<0.001)

> ⚠️ **A correction worth internalizing, because secondary sources garble it constantly:** in the 2017 analysis, MW, TPSA and rotatable bonds were *not* significantly different, and logP was **higher**, not lower. The picture is *flatter, more aromatic, more lipophilic, more cationic* — **not** "more polar." If you ever find yourself writing "RNA binders are more polar," stop and re-read this line.

In **R-BIND 2.0** (153 small molecules ≤700 Da + 35 large molecules; literature cutoff 31 Dec 2019), 18 of 20 parameters became significantly different from FDA drugs — the separation *strengthened* with more data. MW median moved to ~400 Da vs ~360 Da for FDA (p<0.001).

**Important limits of R-BIND, stated plainly:**
- n = 153 small molecules. That is very small for any claim about chemical space.
- Literature cutoff is **December 2019** — the data is ~6.5 years stale.
- Inclusion criteria are **subjective**: common nucleic acid intercalators were excluded unless the primary literature provided evidence the phenotype came from RNA binding. Reasonable, but a human judgment call applied compound-by-compound.
- It requires cellular/animal **bioactivity**, so it is a bioactivity set, not a binding-affinity set. In-vitro-only binders are systematically absent.
- Structure-class analysis could only cover 5 classes (bulges, G-quadruplexes, dsRNA, internal loops, stem loops). **Triple helices and riboswitches had fewer than 5 ligands each** — too few to analyze at all.
- `rbind.chem.duke.edu` **no longer resolves** (DNS NXDOMAIN) following the lab's move to Toronto. The data survives in the ACS supporting information.

> ⚠️ **Unresolved discrepancy to check yourself:** the published R-BIND 2.0 text says 153 SM + 35 LM; the SI spreadsheet has 164 SM rows (multiple records per ligand in one file); at least one secondary source cites "175 SM + 48 LM" for a v2.1. **Verify against the SI before quoting any number.** This is your first real curation task and it is not busywork.

### 2.3 Candidate answer B — the STaR rules (Serna Bio)

This is the only thing anyone has published that is explicitly framed as a Rule-of-Five analogue with hard numeric cutoffs.

Allen TEH, McDonagh JL, Broncel M, Bryant CJ, Incarnato D, Vasudevan A, Khan RT. **"Physicochemical Principles Driving Small Molecule Binding to RNA."** *bioRxiv*, posted 2 Feb 2024. [doi:10.1101/2024.01.31.578268](https://doi.org/10.1101/2024.01.31.578268)

**The STaR rules — satisfy ≥ 2 of 4:**

| Property | Threshold |
|---|---|
| cLogP | ≥ 1.5 |
| Molar refractivity | ≥ 130 |
| Aromatic rings | ≥ 4 |
| Relative polar surface area (TPSA / total surface area) | ≤ 0.30 |

Derived by grid search over a proprietary dataset (>181,000 compounds, 81 RNA targets, >2.4M datapoints), with significance testing at p<0.01 and Benjamini–Hochberg correction.

**Reported performance:**

| Dataset | % binders passing | % non-binders passing | Implied enrichment |
|---|---|---|---|
| Serna Bio internal (proprietary) | >50% | 29% | ~1.7× |
| **ROBIN (public)** | **34%** | **26%** | **~1.3×** |
| R-BIND 2.0 | 46% | — | — |
| DRTL library | 65% | — | — |
| FDA drug library | ~33% | — | — |

**Read that table carefully.** On the only external dataset with a matched negative class, the rules separate binders from non-binders 34% to 26%. And roughly one-third of a *generic FDA drug library* passes the filter too. Risdiplam passes — retrospectively, on one compound.

**Status flags:**
- Still a **v1 preprint after ~2.5 years**. No journal version. ~4–7 citations.
- **Neither** of the two most thorough 2025 reviews of the field mentions the STaR rules at all.
- The enrichment factors in the table above are my arithmetic on their reported pass rates; the preprint reports no formal EF.

### 2.4 What about the Disney lab, Inforna, RIBOTACs?

The Disney lab's **Inforna** is a *motif → ligand lookup table* built from 2D combinatorial screening, not a property rule. RIBOTACs/RNATACs are a **modality** (bifunctional degraders), not a property framework — and being bifunctional puts them outside Ro5 space by construction. Relevant background, not a competing answer to this question. See Taghavi A *et al.*, *RSC Chem Biol* **2025**, 6, 510–527, [doi:10.1039/D4CB00272E](https://doi.org/10.1039/D4CB00272E).

**Inforna itself is not public.** All Disney lab access URLs are dead or return 403; the IP sits with a commercial entity (Expansion Therapeutics). The accessible proxy is **RNALigands**, which incorporates 388 Inforna-derived pairs.

### 2.5 The ML answer — ROBIN (Schneekloth lab)

Yazdani K, Jordan D, Yang M, Fullenkamp CR, Calabrese DR, Boer R, Hilimire T, Allen TEH, Khan RT, Schneekloth JS Jr. **"Machine Learning Informs RNA-Binding Chemical Space."** *Angew Chem Int Ed* **2023**, 62, e202211358. [doi:10.1002/anie.202211358](https://doi.org/10.1002/anie.202211358) · PMC9992102

This produced the largest public experimental RNA-binding dataset in existence:

- Small-molecule microarray: **24,572 compounds × 36 nucleic acid targets (27 RNA, 9 DNA) = 1,627,072 assayed interactions**
- **2,003 RNA binders** identified; mean hit rate <1% per target
- LASSO logistic regression, RNA binders vs FDA drugs: **AUROC 0.87**
- MLP, RNA binders vs BindingDB protein binders: **mean AUPRC 0.78** (10-fold CV) — but only after **30× oversampling** to handle a 39:1 class imbalance
- Descriptors favoring RNA binding: nitrogen-content terms, aromatic ring counts, topological charge indices, HBA
- Descriptors favoring protein binding: oxygen content, acidity

**The authors' own caveats, which matter enormously to this project:**
- SMM attachment chemistry (amine/alcohol linkage) can block interactions that would occur in solution
- **36% of hits were promiscuous** across multiple RNA targets
- Their initial LASSO models "did not generalize to several experimentally validated compounds from the literature"

---

## 3. The crux: shortcut learning, and why the question is still open

This is the single most important section in this document.

In 2025–2026, two independent groups published the argument that the property gap those rules describe is **substantially an artifact of the negative control set**.

### 3.1 Wen, Han & Wang (2026)

Wen Y, Han Y, Wang D. **"Overcoming Shortcut Learning in RNA-Small Molecule Modeling via Bias-Matched Decoys and Structure-Aware Network Design."** *J Chem Inf Model* **2026**, 66(11), 6403–6417. [doi:10.1021/acs.jcim.6c00360](https://doi.org/10.1021/acs.jcim.6c00360)

From the abstract: the standard ROBIN training configuration "exhibit[s] a significant physicochemical mismatch… These macroscopic differences provide a *'shortcut'* for models to achieve high predictive accuracy through simple property filtering, thereby overshadowing the genuine structural recognition patterns required for RNA binding."

They release **RNAdecoyDB** (property-matched hard decoys) and the **TRN** classifier.

> ⚠️ Paywalled (ACS). Get it through the UCI library. The quantitative performance drop on matched vs unmatched decoys is the number you most want and I could not retrieve it.

### 3.2 Karroucha, Oliver, Stoven & Mallet (2025)

Karroucha W, Oliver C, Stoven V, Mallet V. **"Machine learning for RNA-targeting drug design."** [arXiv:2512.15645](https://arxiv.org/abs/2512.15645), 17 Dec 2025 — **open access, 38 pages, read this one first.**

Verbatim from the paper:

> "when choosing decoys chemically different from RNA binders, the model will likely learn to predict whether a small molecule belongs to the RNA-binding region of the chemical space, overlooking the RNA target. Such models will display low RNA specificity and artificially inflated performance metrics."

They quantify it: **RNAmigos2, the same model, scores AUROC 0.899 with ChEMBL decoys vs 0.784 with PDB decoys.** A 0.115 swing bought purely by the choice of negative set.

Their target-swapping ablation is even more damning: **Boltz-2's performance changed by −0.2% when the RNA targets were randomly permuted** — meaning the model never used the RNA at all. It was ligand-only QSAR wearing a structure-based costume.

### 3.3 Why this makes the question open rather than answered

Here is the logical core of your project:

> **A property rule and a property shortcut are the same object viewed from two different angles.**

If a classifier can separate "RNA binders" from "FDA drugs" using only physicochemical descriptors, that is *either*:

1. **Real signal** — RNA recognition genuinely requires a distinct kind of molecule, and the rule is useful for library design; **or**
2. **Set-composition artifact** — the two groups differ for reasons unrelated to RNA (different vendors, different eras of medicinal chemistry, different assay platforms, different promiscuity profiles), and the "rule" is just a description of that difference.

The published work establishes that **models** suffer from (2). **Nobody has gone back and asked whether the descriptor-level rules — R-BIND's 18-of-20 significant parameters, the STaR 2-of-4 filter — survive the same control.**

That is your project. And note the shape of it: **both possible outcomes are publishable.** If the rules collapse under property-matched controls, that is an important negative result the field explicitly needs. If they survive, that is the first independent validation of RNA-privileged chemical space on fully public, auditable data — stronger than anything currently in print.

### 3.4 The honest counter-argument, which you must engage with

It would be wrong to conclude the property differences are fake. Karroucha *et al.*'s own independent comparison **reproduces** real distributional differences between RNA and protein binders — RNA binders cannot be negatively charged, have more H-bond donors/acceptors, more aromatic rings — with a plausible physical basis in the polyanionic backbone and stacking-dominated recognition.

**The defensible position is: the differences are real, modest, and have been repeatedly mistaken for predictive power that nobody has demonstrated prospectively.** Your job is to measure how much survives a fair test, not to debunk.

---

## 4. Other things that are still open (context, not your project)

Recording these so you know the neighborhood, and so you don't accidentally wander into one.

| Open problem | How solid is the evidence it's open |
|---|---|
| **Dataset scarcity.** Fewer than 50 high-resolution (<2.7 Å) unique RNA:small-molecule complexes exist; PDB holds ~233,000 protein vs ~8,800 RNA structures. | **Settled open.** Nothing has materially improved since 2022. |
| **No prospective validation.** No RNA-targeted small molecule in or near the clinic was found using property rules. Risdiplam, branaplam, and Skyhawk's SKY-0515 all came from phenotypic splicing screens. | **Settled open.** |
| **Assay-type confounding.** Wicks *et al.* ran two orthogonal assays on the same 804-compound library against HIV-1 TAR: 15 hits from one, 27 from the other, **only 9 overlapping** (~27% concordance). | **Settled open, documented from inside the field.** |
| **Nonspecific binding / selectivity.** Drug-like molecules bind canonical stem-loops nonspecifically via H-bonding and electrostatics (Kelly ML *et al.*, *RNA* **2021**, 27(1), 12–26). 36% of ROBIN hits were promiscuous. No property rule addresses selectivity at all. | **Settled open.** |
| **Do rules generalize across RNA motifs?** R-BIND 2.0 couldn't analyze triple helices or riboswitches for lack of ligands. | **Open, weakly studied.** |
| **RNA docking and scoring.** Top-ranked pose success at ~2.5 Å: rDock ~54%, AutoDock Vina ~29%, Glide ~18%. Best RNA scoring function gets EF ≈ 4.06 on ROBIN riboswitches. **Boltz-2 on ROBIN: AUROC 0.530, EF ≈ 1.0 — literally random.** | **Settled open, with numbers.** Do not build a project on RNA docking scores. |
| **No standard benchmark or decoy set.** There is no RNA equivalent of DUD-E or LIT-PCBA. | **Settled open.** |
| **RNA conformational flexibility.** HARIBOSS states outright it "contains only static RNA-SM structures." Force fields are protein-derived. | **Open, structurally unsolved.** |

> ⚠️ **Common confusion to avoid:** the Zou lab's `zoulab.dalton.missouri.edu/RNAdecoys/` is a **protein–RNA docking** decoy set. It is *not* an RNA–small-molecule decoy set. Different problem entirely.

---

## 5. Data inventory — what you can actually download

Verified 27 July 2026.

### Tier 1 — download these, they are the project

| Resource | URL | Size | License | Notes |
|---|---|---|---|---|
| **ROBIN** | [github.com/ky66/ROBIN](https://github.com/ky66/ROBIN) + [Figshare](https://doi.org/10.6084/m9.figshare.20401974) | 1,627,072 interactions; 2,003 RNA binders; raw CSVs ~42 MB in repo, `data.zip` 1.19 GiB | MIT (code) / CC BY 4.0 (data) | **Your primary dataset.** Read §3 before touching it. |
| **R-BIND 2.0** | ACS SI files `cb2c00224_si_002.xlsx` / `_si_003.xlsx`, or the [bioRxiv preprint SI](https://doi.org/10.1101/2022.03.14.484334) | 153 SM + 35 LM | preprint CC-BY-NC-ND | Website dead; SI is the only source. Data 6.5 yr stale. |
| **HARIBOSS** | [hariboss.pasteur.cloud](https://hariboss.pasteur.cloud/) | 531 compounds / 2,023 complexes / 4,714 pockets | **CC0 1.0** | Best structural set. Per-query CSV export only. |
| **ChEMBL 36+** | [ebi.ac.uk/chembl](https://www.ebi.ac.uk/chembl/) API + FTP | 2.8M compounds; 129 nucleic-acid targets | CC BY-SA 3.0 | Your protein-binder comparison set. ⚠️ See warning below. |
| **PubChem BioAssay** | PUG-REST / E-utilities | 1.88M assays | public domain | For cross-target promiscuity scoring. 5 req/sec limit. |

> ⚠️ **ChEMBL RNA trap:** of ~66,193 activity records against RNA-named targets, **64,732 are miR-21 alone**. Every other RNA target combined is ~1,461 records. Do not report "ChEMBL has 66k RNA activities" as if it were diverse.

> ⚠️ **RCSB ligand-count trap:** `nonpolymer_entity_count` counts Mg²⁺, Na⁺, and glycerol. It overcounts real RNA–ligand complexes by roughly 3.5× versus HARIBOSS. Never report the raw number.

### Tier 2 — useful supporting data

| Resource | URL | Notes |
|---|---|---|
| **RNAsolo 2.0** | [rnasolo.cs.put.poznan.pl](https://rnasolo.cs.put.poznan.pl/) | 22,215 structures, non-redundant representative sets, >2,500 prebuilt benchmarks. ⚠️ Strips non-RNA chains by design — re-attach ligands from the parent PDB entry. |
| **NAKB** (ex-NDB) | [nakb.org/download.html](https://www.nakb.org/download.html) | 22,152 nucleic acid structures, weekly-curated ligand annotations |
| **RNALigands** | [github.com/SaisaiSun/RNALigands](https://github.com/SaisaiSun/RNALigands) | 841 RNA–ligand pairs (386 PDB, 67 R-BIND, 388 Inforna). The only accessible Inforna proxy. CC BY-NC. |
| **BindingDB** | [bindingdb.org](https://www.bindingdb.org/) | 3.2M measurements. **Protein-only** — its role here is as the negative set, i.e. the source of the shortcut bias you are studying. |
| **RPocket** | [zhaoserver.com.cn/RPocket](http://www.zhaoserver.com.cn/RPocket/) | 240 pockets from 94 non-redundant complexes, with geometric descriptors |

### Tier 3 — gated or dead. Do not build a plan that depends on these.

| Resource | Status |
|---|---|
| **Inforna** | ❌ Not public. All Disney lab URLs dead or 403. |
| **RNAdecoyDB / Zinc-TRN** (Wen 2026) | ❌ No public repository found as of July 2026. Recheck periodically — if it appears, it changes your Work Package 4. |
| **R-SIM v2** | ⚠️ Bulk download requires emailed request from an institutional address, manually reviewed. Worth trying with your UCI address. |
| **PDBbind+** | ❌ Login required. Only ~101 RNA–ligand pairs anyway. |
| **NALDB** | ❌ Site dead (404). |
| **RNALID** | ❌ 502. Possibly recoverable from the PMC10332223 supporting information. |
| **DRTL compound library** | ⚠️ SI spreadsheet available; physical plates by collaboration only. |

### Known data-quality problems, in priority order

1. **ROBIN's negative set is property-mismatched.** Any classifier you train on it out-of-the-box will look good for the wrong reason. This is the subject of your project, not an obstacle to it.
2. **R-BIND's inclusion criteria are subjective** and bioactivity-gated, so in-vitro-only binders are systematically missing.
3. **RCSB ligand counts include ions and cryoprotectants.**
4. **ChEMBL's RNA activity data is ~98% one miR-21 campaign.**
5. **All structural data is static.** No conformational ensembles exist anywhere.

---

## 6. What NOT to do

Every item here is either already published or known to fail. Reading this list is worth more than reading most of the primary literature.

| Tempting project | Why not |
|---|---|
| "Compare R-BIND properties to FDA drugs" | Done in 2017, redone in 2022 with 18/20 parameters significant, redone again in the DRTL preprint. **Zero remaining novelty.** |
| "Train a classifier to distinguish RNA binders from protein binders" | Done (Yazdani 2023: AUROC 0.87, AUPRC 0.78) — and then shown in 2026 to be largely a property shortcut. Repeating it reproduces a known artifact. |
| "Propose my own rule-of-N from R-BIND" | STaR already did this with a 181,000-compound proprietary set and still couldn't clear peer review in 2.5 years. You will not beat that with 153 compounds. |
| "Dock a library against an RNA target and report hits" | Redocking success is 35–50%. Best scoring function gets EF ≈ 4 on realistic benchmarks. Boltz-2 is at chance. Unpublishable without wet-lab follow-up. |
| Anything requiring a new scoring function, MD ensembles, a new RNA force field, or wet-lab validation | Multi-year, funded-lab work. Not a 6–12 month undergraduate project. |

**The single biggest failure mode is not "too hard." It is scope creep into building a model** — which puts you in direct competition with funded groups using proprietary data you don't have. Stay on the evaluation and auditing side, where the field has explicitly flagged the gap and where public data is sufficient.

---

## 7. Verification flags — things I could not confirm

Honesty about the limits of this brief. Check each before citing:

- The **quantitative performance drop** in Wen *et al.* 2026 on matched vs unmatched decoys (ACS paywall). **Get this via UCI library access — it is directly load-bearing for your framing.**
- STaR's "**97% of RNA binders pass Lipinski's Ro5**" figure comes from a Serna Bio **blog post**, not verified against the preprint PDF.
- STaR's assay is described as "ASMS," most plausibly affinity-selection mass spectrometry, but the expansion is unverified.
- **R-BIND 2.0 compound counts conflict** across sources (153+35 published vs 164 SI rows vs a claimed 175+48 "v2.1").
- A claim that the R-BIND property signature **survives exclusion of aminoglycosides** appears in snippet form; I could not verify the underlying analysis was ever published. **If it wasn't, a rigorous matched-control version of that specific ablation is itself an open question.**
- pubs.acs.org, biorxiv.org, pubs.rsc.org and rnajournal.cshlp.org all return HTTP 403 to automated fetching. Several claims above rest on PubMed Central, Crossref, or Europe PMC metadata rather than full text.

---

## 8. The 10 papers to actually read, in order

1. **Karroucha *et al.* 2025**, [arXiv:2512.15645](https://arxiv.org/abs/2512.15645) — open access, 38 pp. The best single entry point to the whole field *and* to the shortcut-learning problem. Read this first, twice.
2. **Morgan *et al.* 2017**, [PMC5752130](https://pmc.ncbi.nlm.nih.gov/articles/PMC5752130/) — the founding property analysis you are auditing.
3. **Donlic *et al.* 2022** (R-BIND 2.0), [PMC9343015](https://pmc.ncbi.nlm.nih.gov/articles/PMC9343015/) — and download the SI.
4. **Yazdani *et al.* 2023** (ROBIN), [PMC9992102](https://pmc.ncbi.nlm.nih.gov/articles/PMC9992102/) — your primary dataset's source paper.
5. **Allen *et al.* 2024** (STaR rules), [bioRxiv](https://www.biorxiv.org/content/10.1101/2024.01.31.578268v1) — the rules you will re-evaluate.
6. **Wen *et al.* 2026** (shortcut learning), [JCIM](https://pubs.acs.org/doi/10.1021/acs.jcim.6c00360) — paywalled, get it via UCI.
7. **Kelly *et al.* 2021**, *RNA* 27(1), 12–26 — nonspecific binding to stem-loops. The selectivity reality check.
8. **Bagnolini *et al.* 2023**, [PMC10019373](https://pmc.ncbi.nlm.nih.gov/articles/PMC10019373/) — computational methods review from inside the Hargrove lab.
9. **Mysinger *et al.* 2012**, *J Med Chem* 55(14), 6582–6594 — the DUD-E paper. **Not RNA**, but this is where property-matched decoy generation was invented, and you are going to implement it. Read it as a methods paper.
10. **Walters, "Some Thoughts on Splitting Chemical Datasets"** — [practicalcheminformatics.blogspot.com](http://practicalcheminformatics.blogspot.com/2024/11/some-thoughts-on-splitting-chemical.html). Not a paper, but it will keep you from the most common self-deception in the field.
