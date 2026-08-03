# Glossary

Every term used in this project, in plain language. A reference for any word that appears unexplained elsewhere.

---

## Chemistry and biology terms

**Small molecule** — A normal-sized drug molecule, like aspirin or caffeine. "Small" means small compared to proteins and DNA, which are huge. Almost every pill in a pharmacy is a small molecule.

**Ligand** — Any molecule that binds to something bigger. In this project, the ligands are small molecules and the thing they bind to is RNA.

**Target** — The thing in the body a drug is supposed to act on. Usually a protein. In this project, it's RNA.

**Binder / non-binder** — A molecule that binds a particular target, or does not. The basic yes/no measurement in this data.

**Selectivity** — Whether a drug hits only its intended target, or lots of other things too. A drug that binds one RNA is selective. A drug that binds twenty is not, and that usually means side effects.

**Promiscuous compound** — A molecule that binds to lots of unrelated things. Usually a sign of general stickiness rather than specific recognition. These cause a lot of false leads in drug discovery.

**Motif (in RNA)** — A recurring shape RNA folds into. Examples: a hairpin (a loop on a stem, like a bobby pin), a bulge (an unpaired lump in the middle of a helix), a G-quadruplex (four guanines stacked in a square). They function much like functional groups in organic chemistry — recurring structural units with characteristic behaviour.

**Riboswitch** — A piece of RNA that changes shape when a small molecule binds it, switching a gene on or off. A natural example of RNA being druggable.

**Splicing** — The process where a cell cuts pieces out of an RNA transcript and joins the rest together. Which pieces get cut can be changed by drugs — this is how risdiplam works.

**Risdiplam** — An FDA-approved drug (2020) for spinal muscular atrophy. It's the main proof that RNA-targeting small molecules can become real medicines. It works by changing how an RNA gets spliced.

---

## The property rules

**Physicochemical property** — A measurable feature of a molecule: molecular weight, lipophilicity, ring count, hydrogen bond donor count. Most are familiar from organic chemistry.

**Molecular descriptor** — The technical term for a calculated molecular property. A descriptor is simply a number describing a molecule. Hundreds can be calculated from a structure in milliseconds.

**logP** — A measure of greasiness: how much a molecule prefers oil over water. High logP means greasy and water-repelling; low logP means water-loving. Also known as the partition coefficient.

**TPSA (topological polar surface area)** — How much of the molecule's surface is polar. Roughly predicts whether it can cross cell membranes. Higher polar area = harder time crossing.

**Fraction sp³** — What proportion of the carbons are sp³ (tetrahedral) rather than sp² (flat/aromatic). **Low fraction sp³ means the molecule is flat.** It is simply a count of sp³ versus sp² carbons.

**Hydrogen bond donors / acceptors (HBD / HBA)** — The number of groups able to donate or accept a hydrogen bond.

**Lipinski's Rule of Five** — A 1997 rule of thumb for whether a molecule will be **absorbed** when swallowed. A molecule probably absorbs poorly if it has more than 5 H-bond donors, more than 10 acceptors, molecular weight over 500, or logP over 5.

⚠️ **It predicts absorption, not binding.** Lipinski stated explicitly that the rule says nothing about whether a molecule binds anything. A compound can pass all four criteria and be completely inert. This is the single most common misunderstanding about it.

**Drug-likeness** — A fuzzy idea meaning "looks like the kind of molecule that becomes a drug." Rules like Lipinski's are attempts to make it concrete.

**STaR rules** — A proposed rule set for RNA-binding molecules, published in 2024. A molecule passes if it meets at least 2 of 4 conditions. This project tests whether they work.

⚠️ **These answer a different question than Lipinski's rule.** Lipinski asks whether a molecule reaches the bloodstream; the STaR rules ask whether it binds RNA. They are not competitors — an oral RNA drug must satisfy both. What the RNA field borrowed from Lipinski was the *format* (a few simple numeric cutoffs), not the purpose.

**R-BIND** — A hand-curated list of small molecules known to act on RNA targets. About 153 molecules. Small, but the field's reference collection.

**ROBIN** — A large public dataset from one big experiment: 24,572 molecules tested against 36 targets. About 2,003 of them bind at least one RNA. **The primary dataset for this project.**

---

## Experiment design terms

**Control / control group** — The comparison group in an experiment. Testing whether a treatment does something requires an untreated group prepared identically.

**Confounder** — Something differing between two groups *besides* the variable under study, making it impossible to attribute the result. **The central concept of this project.** If treated samples were prepared fresh and controls came from a month-old batch, batch age is a confounder and the result is uninterpretable.

**Matched control** — A control group constructed to resemble the test group in every respect except the variable under study. The remedy for confounding, and the methodological core of this project.

**Decoy** — In this field, a molecule used as a "not a binder" control. **Property-matched decoys** are control molecules chosen to have similar size, greasiness, and shape to the real binders — so that any remaining difference cannot be attributed to those basic properties.

**Negative set** — The group of non-binders against which binders are compared. Choosing this badly is the error under investigation.

**Replication** — Reproducing a published result independently. Doing so before attempting anything new is how a method is validated.

**Null result / negative result** — A finding that an effect is absent, or smaller than claimed. A real scientific finding, not a failure. Here it is the most likely outcome, and publishable.

---

## Computing and data terms

**SMILES** — A way of writing a molecular structure as a line of text. `CCO` is ethanol. Computers read structures in this form.

**RDKit** — The main free software toolkit for working with molecules in Python. It reads SMILES, calculates properties, and compares molecules. The single most important tool in the project.

**Python** — The programming language used throughout.

**pandas** — A Python tool for working with tables of data. Comparable to a spreadsheet, but expressed as code, making it repeatable and able to handle millions of rows.

**Curation / data cleaning** — Fixing a messy dataset: removing duplicates, standardising formats, discarding bad measurements. Unglamorous, and where most computational projects succeed or fail.

**Standardization** — Making all molecular structures follow the same conventions before comparing them, so that the same molecule written two ways is not counted twice.

**Salt stripping** — Many drugs are sold as salts (e.g. "fluoxetine hydrochloride"). The chloride is not part of the active molecule; stripping it retains only the drug itself.

**Tautomer** — Two structures representing the same molecule in equilibrium, drawn differently — keto/enol being the classic case. Software treats them as distinct unless instructed otherwise.

**InChIKey** — A unique text fingerprint for a molecule. Two molecules with the same InChIKey are the same molecule. The reliable basis for detecting duplicates.

**Fingerprint (molecular)** — A way of turning a molecule into a list of 0s and 1s recording which substructures it contains. Allows rapid comparison between molecules. **ECFP4** is the most common kind.

**Tanimoto similarity** — A number from 0 to 1 saying how similar two molecular fingerprints are. 1 = identical, 0 = nothing in common.

**Scaffold** — The core skeleton of a molecule once substituents are stripped away. Molecules within a drug series share a scaffold.

---

## Statistics terms

**p-value** — Roughly, how likely a difference this large would be by chance if no real difference existed. Small p (under 0.05) is conventionally taken as "probably not chance." **A small p-value does not imply the difference is large or important** — with enough data, trivial differences become significant.

**Effect size** — *How large* a difference is, as distinct from how confidently it can be said to exist. The number that actually matters, and routinely omitted from published work. It is always reported here.

**Confidence interval** — A range expressing how uncertain a number is. "Enrichment 1.3, confidence interval 0.9 to 1.8" conveys far more than "enrichment 1.3" alone. An interval spanning 1.0 — no better than random — indicates a weak result.

**Bootstrap** — A method for calculating confidence intervals by repeatedly resampling the data. No theory is required; it is a single function call.

**Multiple testing correction** — Testing 20 properties at once yields roughly one significant result by chance alone. This adjusts for that. **Benjamini–Hochberg** is the standard method.

**Enrichment factor (EF)** — Using a rule to select molecules, how many more hits result than random selection would give. An EF of 2 is twice as good as random; an EF of 1 means the rule is useless.

---

## Machine learning terms

Most of these become relevant only at the modelling stage; the project deliberately keeps machine learning use light.

**Model** — A program that learns patterns from examples and predicts outcomes for new cases.

**Training and test sets** — The model is fitted on the training set and evaluated on a test set it has never seen. Evaluating on data it was fitted to measures memory, not skill.

**Random forest** — A simple, reliable, fast prediction method. On small chemistry datasets it usually outperforms more elaborate methods, and is the only model this project requires.

**Deep learning / neural network** — Powerful methods that need huge amounts of data. The datasets here contain hundreds to a few thousand molecules, far short of what such methods require. **Deliberately not used.**

**Data leakage** — Information from the test set reaching the training process, inflating apparent performance. The most common way computational chemistry papers mislead themselves.

**Random versus scaffold split** — Splitting molecules *randomly* places near-identical structures on both sides, so a model scores well by memorisation. A **scaffold split** assigns whole molecular families to one side, which is harder and more honest.

**Shortcut learning** — When a model gets the right answer using an irrelevant clue instead of real understanding. The classic example is an X-ray model that appears to detect pneumonia but is actually identifying which hospital's scanner produced the image. **Precisely the problem at the heart of this project.**

**AUROC** — A score from 0.5 to 1.0 measuring how well a model separates two groups. 0.5 is random; 1.0 is perfect. A score around 0.87 appears impressive — unless the model is exploiting a shortcut.

---

## Publishing terms

**Preprint** — A paper posted publicly before, or instead of, formal peer review. Free and immediate. **bioRxiv** and **chemRxiv** are the main venues, and a realistic target for this work.

**Peer review** — Evaluation by other scientists before a journal publishes. Slower, and more prestigious.

**Supporting information (SI)** — Files attached to a published paper, often containing the underlying data. Several datasets used here exist *only* as SI spreadsheets.

**DOI** — A permanent identifier for a paper or dataset, ensuring it can be cited and located indefinitely.

**Reproducible** — A third party can run the code on the data and obtain identical numbers. The standard this project holds itself to, and rarer than it should be.
