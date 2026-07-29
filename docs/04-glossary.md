# Glossary

Every term used in this project, in plain language. Come back here whenever a word in another document doesn't make sense.

---

## Chemistry and biology terms

**Small molecule** — A normal-sized drug molecule, like aspirin or caffeine. "Small" means small compared to proteins and DNA, which are huge. Almost every pill you've ever taken is a small molecule.

**Ligand** — Any molecule that binds to something bigger. In this project, the ligands are small molecules and the thing they bind to is RNA.

**Target** — The thing in the body a drug is supposed to act on. Usually a protein. In this project, it's RNA.

**Binder / non-binder** — A molecule that sticks to a particular target, or doesn't. This is the basic yes/no measurement in the data you'll use.

**Selectivity** — Whether a drug hits only its intended target, or lots of other things too. A drug that binds one RNA is selective. A drug that binds twenty is not, and that usually means side effects.

**Promiscuous compound** — A molecule that binds to lots of unrelated things. Usually a sign it's just "sticky" rather than specifically recognizing anything. These cause a lot of false leads in drug discovery.

**Motif (in RNA)** — A recurring shape RNA folds into. Examples: a hairpin (a loop on a stem, like a bobby pin), a bulge (an unpaired lump in the middle of a helix), a G-quadruplex (four guanines stacked in a square). Think of them the way you think of functional groups in organic chemistry — recurring structural units with characteristic behavior.

**Riboswitch** — A piece of RNA that changes shape when a small molecule binds it, switching a gene on or off. A natural example of RNA being druggable.

**Splicing** — The process where a cell cuts pieces out of an RNA transcript and joins the rest together. Which pieces get cut can be changed by drugs — this is how risdiplam works.

**Risdiplam** — An FDA-approved drug (2020) for spinal muscular atrophy. It's the main proof that RNA-targeting small molecules can become real medicines. It works by changing how an RNA gets spliced.

---

## The property rules

**Physicochemical property** — A measurable feature of a molecule. Molecular weight, greasiness, number of rings, number of hydrogen bond donors. You already know most of these from organic chemistry.

**Molecular descriptor** — The technical term for a calculated molecular property. When you read "descriptor," just think "a number describing a molecule." A computer calculates hundreds of them from a structure in milliseconds.

**logP** — A measure of greasiness: how much a molecule prefers oil over water. High logP = greasy and water-hating. Low logP = water-loving. You've seen this as the partition coefficient.

**TPSA (topological polar surface area)** — How much of the molecule's surface is polar. Roughly predicts whether it can cross cell membranes. Higher polar area = harder time crossing.

**Fraction sp³** — What proportion of the carbons are sp³ (tetrahedral) rather than sp² (flat/aromatic). **Low fraction sp³ means the molecule is flat.** You know sp³ vs sp² from orgo; this is just counting them.

**Hydrogen bond donors / acceptors (HBD / HBA)** — How many groups can donate or accept a hydrogen bond. Straight from organic chemistry.

**Lipinski's Rule of Five** — A famous 1997 rule of thumb for whether a molecule will be **absorbed** if you swallow it. A molecule probably absorbs poorly if it has more than 5 H-bond donors, more than 10 acceptors, molecular weight over 500, or logP over 5.

⚠️ **It predicts absorption, not binding.** Lipinski said explicitly that his rule tells you nothing about whether a molecule sticks to anything. A compound can pass all four criteria and be completely inert. This is the single most common misunderstanding about it.

**Drug-likeness** — A fuzzy idea meaning "looks like the kind of molecule that becomes a drug." Rules like Lipinski's are attempts to make it concrete.

**STaR rules** — A proposed rule set for RNA-binding molecules, published in 2024. A molecule "passes" if it meets at least 2 of 4 conditions. Your project tests whether these rules actually work.

⚠️ **These answer a different question than Lipinski's rule.** Lipinski asks "will it get into the body?" The STaR rules ask "will it bind RNA?" They are not competitors — an oral RNA drug needs to satisfy both. What the RNA field borrowed from Lipinski was the *format* (a few simple numeric cutoffs), not the purpose.

**R-BIND** — A hand-curated list of small molecules known to act on RNA targets. About 153 molecules. Small, but it's the field's reference collection.

**ROBIN** — A large public dataset from one big experiment: 24,572 molecules tested against 36 targets. About 2,003 of them bind at least one RNA. **This is your main dataset.**

---

## Experiment design terms

**Control / control group** — The comparison group in an experiment. You know this from lab. If you're testing whether a treatment does something, you need an untreated group prepared the same way to compare against.

**Confounder** — Something that differs between your two groups *besides* the thing you're studying, so you can't tell which one caused the result. **This is the central concept of the whole project.** If your treated samples were prepped fresh and your controls came from a month-old batch, batch age is a confounder and your result is uninterpretable.

**Matched control** — A control group deliberately built to be similar to the test group in every way except the one thing you're testing. This is the fix for confounding, and building one is the core of this project.

**Decoy** — In this field, a molecule used as a "not a binder" control. **Property-matched decoys** are control molecules chosen to have similar size, greasiness, and shape to the real binders — so any remaining difference can't be explained by those basic properties.

**Negative set** — The group of non-binders you compare your binders against. Choosing this badly is the mistake this whole project is about.

**Replication** — Reproducing someone else's published result yourself. Doing this before you attempt anything new is how you check that your methods work.

**Null result / negative result** — Finding that an effect isn't there, or is smaller than claimed. This is a real scientific finding, not a failure. In this project it's the most likely outcome and it's publishable.

---

## Computing and data terms

**SMILES** — A way of writing a molecular structure as a line of text. `CCO` is ethanol. Computers read structures this way. You'll be looking at these constantly.

**RDKit** — The main free software toolkit for working with molecules in Python. It reads SMILES, calculates properties, compares molecules. It's the single most important tool you'll learn.

**Python** — The programming language everything here uses.

**pandas** — A Python tool for working with tables of data. Think Excel, but written as code so it's repeatable and can handle millions of rows.

**Curation / data cleaning** — Fixing a messy dataset: removing duplicates, standardizing formats, throwing out bad measurements. Sounds boring, is actually where most computational projects succeed or fail.

**Standardization** — Making all molecular structures follow the same conventions before comparing them, so the same molecule written two different ways doesn't get counted twice.

**Salt stripping** — Many drugs are sold as salts (e.g. "fluoxetine hydrochloride"). The chloride isn't part of the active molecule. Stripping it means keeping only the real drug part.

**Tautomer** — Two structures that are the same molecule in equilibrium, drawn differently (keto/enol is the classic one from orgo). Computers see them as different molecules unless you tell them not to.

**InChIKey** — A unique text fingerprint for a molecule. Two molecules with the same InChIKey are the same molecule. This is how you find duplicates reliably.

**Fingerprint (molecular)** — A way of turning a molecule into a list of 0s and 1s recording which substructures it contains. Lets a computer compare two molecules quickly. **ECFP4** is the most common kind.

**Tanimoto similarity** — A number from 0 to 1 saying how similar two molecular fingerprints are. 1 = identical, 0 = nothing in common.

**Scaffold** — The core skeleton of a molecule once you strip off the decorations. Molecules in the same drug series share a scaffold.

---

## Statistics terms

**p-value** — Roughly: how likely you'd see this difference by pure chance if there were no real difference. Small p (under 0.05) is conventionally "probably not chance." **A small p-value does not mean the difference is large or important** — with enough data, trivially small differences become "significant."

**Effect size** — *How big* the difference is, as opposed to how confident you are that it exists. This is the number that actually matters, and it's routinely left out of published papers. You will always report it.

**Confidence interval** — A range showing how uncertain a number is. "Enrichment 1.3, with a confidence interval from 0.9 to 1.8" tells you far more than "enrichment 1.3." If the interval includes 1.0 (meaning "no better than random"), the result is weak.

**Bootstrap** — A trick for calculating confidence intervals by repeatedly resampling your data. You don't need the theory; the computer does it in one line.

**Multiple testing correction** — If you test 20 properties at once, you'll get about one "significant" result by chance alone. This adjusts for that. **Benjamini–Hochberg** is the standard method.

**Enrichment factor (EF)** — If you use a rule to pick molecules, how many more hits do you get compared to picking at random? EF of 2 means twice as good as random. EF of 1 means the rule is useless.

---

## Machine learning terms

You won't need most of these until Module 7, and the project deliberately keeps ML use light.

**Model** — A program that learns patterns from examples, then makes predictions about new cases.

**Training / test set** — You teach the model on the training set, then check it on the test set it has never seen. If you check on data it already learned from, you're just testing its memory.

**Random forest** — A simple, reliable, fast prediction method. For small chemistry datasets it usually beats fancier methods. This is the only model you'll actually need.

**Deep learning / neural network** — Powerful methods that need huge amounts of data. Your dataset has 2,003 molecules, which is nowhere near enough. **Deliberately not used in this project.**

**Data leakage** — When information from the test set sneaks into training, making your model look far better than it is. The most common way computational chemistry papers fool themselves.

**Random split vs. scaffold split** — If you split molecules into training and test *randomly*, near-identical molecules land on both sides and your model looks brilliant by memorizing. A **scaffold split** puts whole molecular families on one side or the other, which is much harder and much more honest.

**Shortcut learning** — When a model gets the right answer using an irrelevant clue instead of real understanding. Classic example: an X-ray model that "detects pneumonia" by noticing which hospital's scanner took the image. **This is exactly the problem at the heart of your project.**

**AUROC** — A score from 0.5 to 1.0 for how well a model separates two groups. 0.5 is random guessing, 1.0 is perfect. Around 0.87 sounds impressive — but not if the model is taking a shortcut.

---

## Publishing terms

**Preprint** — A paper you post publicly before (or without) formal peer review. Free and instant. **bioRxiv** and **chemRxiv** are the main sites. This is a realistic goal for you.

**Peer review** — Other scientists evaluating your paper before a journal publishes it. Slower, more prestigious.

**Supporting information (SI)** — The extra files attached to a published paper, often containing the actual data. Several datasets in this project exist *only* as SI spreadsheets.

**DOI** — A permanent ID for a paper or dataset, so it can be cited and always found.

**Reproducible** — Someone else can run your code on your data and get your exact numbers. This is the standard you're aiming for, and it's rarer than it should be.
