# The Curriculum

*A self-taught course in computational drug discovery, built so that every module teaches a transferable skill **and** completes a piece of the research project.*

**Assumed starting point:** organic chemistry series and Bio Sci 93–99 complete. No programming experience. No prior computational chemistry. Mac laptop.

**Total:** ~380 hours over ~10 months, part-time.

---

## How to use this document

**There is no separate "practice" phase.** Tutorial hell — the state of doing exercises forever because you don't feel ready for the real thing — is the single most common way self-taught computational projects die. Every module here ends with a deliverable that is a genuine component of the research project.

The correct ratio is roughly **30% tutorial, 70% flailing at your own problem.** You will feel unready to start the real work after Module 1. Start anyway.

**Each module has:**
- **Skills** — what you'll be able to do
- **Why it matters** — the connection to actual drug discovery decisions
- **Resource** — the *single best* free option, and why it over the alternatives
- **Hours** — realistic for a beginner, including the getting-stuck tax
- **Deliverable** — the project artifact
- **Proof of skill** — the test that you actually learned it

Check skills off in [`../SKILLS.md`](../SKILLS.md) as you complete them.

---

## Timeline

You have roughly **8 weeks** before UCI fall instruction starts in late September. That is not enough for the whole curriculum, and pretending otherwise sets you up to feel behind. The split:

| Phase | When | Modules | Hours/week |
|---|---|---|---|
| **Summer sprint** | Aug – late Sep 2026 | 1–4 | 15–20 |
| **Fall term** | Oct – Dec 2026 | 5–7 | 6–8 |
| **Winter term** | Jan – Mar 2027 | 8–9 | 6–8 |
| **Spring term** | Apr – Jun 2027 | 10–11 | 5–6 |

By the end of the summer sprint you will be able to pull data from ChEMBL, curate it correctly, compute molecular descriptors, and reproduce a published analysis. **That is already more than most students walk into a computational lab with.**

---

# PHASE 1 — SUMMER SPRINT

---

## Module 1 · Foundations: Python, git, and a reproducible project
**~55 hours · Weeks 1–3 · → WP0**

### Skills
- Python core: variables, types, lists/dicts, loops, conditionals, functions, imports, f-strings, list comprehensions
- pandas: `read_csv`, `.loc` indexing, filtering, `groupby`, `merge`, `apply`, `drop_duplicates`, `value_counts`, missing data
- matplotlib/seaborn: the `fig, ax = plt.subplots()` pattern, scatter/hist/box, saving at 300 dpi
- Jupyter: cells, kernel restart, why out-of-order execution is dangerous
- git/GitHub: `init`, `add`, `commit`, `push`, `.gitignore`, branches, reading a diff
- Environments: `uv` projects, `pyproject.toml`, lockfiles
- Project structure: `data/raw` (never edited) vs `data/processed`, `src/`, `notebooks/`

**Deliberately excluded:** classes, decorators, async, type theory, git rebase/cherry-pick. You do not need them and learning them now costs you weeks.

### Why it matters to pharmaceutical sciences
Every computational decision in drug discovery reduces to a table — compounds in rows, measured or predicted properties in columns. *"Which of these 40,000 ChEMBL records are real, distinct, comparably-assayed measurements against my target?"* is a pandas question, and getting it wrong produces a model that confidently predicts nonsense. **The pharmacology is downstream of the dataframe.**

### Resource
**[Software Carpentry: Plotting and Programming in Python](https://swcarpentry.github.io/python-novice-gapminder/)** (~15 h) — purpose-built for scientists with zero programming background who need pandas and plotting *specifically*. Chosen over [Python for Everybody](https://www.py4e.com/), which is excellent but spends chapters on regex, databases and web scraping you will never use here.

For git: **[Learn Git Branching](https://learngitbranching.js.org/)** (visual, interactive, ~3 h) + [Software Carpentry's Version Control with Git](https://swcarpentry.github.io/git-novice/) (~4 h).

### Environment setup — do this in your first 3 hours and then never think about it again

Use **`uv`**, not Anaconda. RDKit now ships proper pip wheels for Apple Silicon, which removes the historical reason to use conda. `uv` is 10–100× faster, has no license ambiguity, and produces a lockfile that makes your work reproducible.

```bash
# once, ever
curl -LsSf https://astral.sh/uv/install.sh | sh

# in the repo
cd ~/Desktop/RNA-Rule-Of-5
uv init --python 3.12
uv add rdkit pandas numpy matplotlib seaborn scikit-learn jupyterlab \
       chembl-webresource-client pyarrow scipy
uv run jupyter lab
```

Keep **`micromamba`** in reserve for the two or three bioconda-only tools you may want much later. Never `sudo pip`. Never `pip install` outside the project.

### Hours
Software Carpentry 15 · pandas drilling on real data 15 · matplotlib/seaborn 8 · git/GitHub 7 · environment + structure 3 · getting-stuck tax 7. **≈ 55 h**

### Deliverable → WP0
Working `uv` environment, repo structure created, first commits pushed.

### Proof of skill
> Download any ChEMBL bioactivity CSV. In a notebook, produce a three-panel figure: (a) distribution of pChEMBL values, (b) count of measurements by assay type, (c) MW vs logP scatter colored by duplicate status. **The test is not the figure — it's that a stranger can clone your repo, run `uv sync`, restart the kernel, run-all, and get the identical figure.**

---

## Module 2 · Chemical data sources and provenance
**~20 hours · Week 4 · → WP1**

### Skills
- Molecular file formats and what each loses: SMILES (no coordinates, no protonation state), SDF (the workhorse — `SDWriter`/`SDMolSupplier`), MOL2 (legacy, carries partial charges), PDB (column-formatted, cannot represent >99,999 atoms), mmCIF (the actual modern standard)
- Database APIs: ChEMBL via `chembl_webresource_client`, PubChem PUG-REST (plain HTTP, 5 req/sec limit), RCSB PDB REST, UniProt
- Downloading supporting information from papers and dealing with the fact that it's all Excel
- Checksums, provenance recording, license tracking

### Why it matters
Data provenance is where computational papers are won and lost. When a reviewer asks "which version of ChEMBL, downloaded when, filtered how?" — and they will — the answer needs to already exist in your repo. This is also the skill that makes you immediately useful in a lab: most groups have *no idea* where their reference datasets came from.

### Resource
[ChEMBL web services documentation](https://chembl.gitbook.io/chembl-interface-documentation/web-services) and the [`chembl_webresource_client` repo](https://github.com/chembl/chembl_webresource_client). For PubChem, the [PUG-REST tutorial](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest-tutorial) — it's plain URLs, no client library needed.

### Hours
File formats 5 · ChEMBL API 6 · PubChem/RCSB 4 · downloading and documenting the project datasets 5. **≈ 20 h**

### Deliverable → WP1
`data/raw/` populated with ROBIN, R-BIND SI, HARIBOSS, ChEMBL reference set. `data/raw/PROVENANCE.md` recording URL, date, SHA-256, license and citation for every file.

### Proof of skill
> Resolve the R-BIND 2.0 compound-count discrepancy (published text says 153+35; the SI has 164 rows; a secondary source claims 175+48). Write down the actual number, how you determined it, and what explains the difference. **This is a real open question in your project's methods section, not an exercise.**

---

## Module 3 · Cheminformatics I: RDKit and the curation pipeline
**~45 hours · Weeks 5–7 · → WP2**

### Skills
- **SMILES** — parsing, canonicalization, why `Chem.MolFromSmiles` returns `None` and what that means
- **Descriptors** — MW, cLogP, TPSA, HBD/HBA, rotatable bonds, aromatic rings, fraction sp³, molar refractivity, QED. Computing the full panel over a dataset in one pass
- **Standardization** — `rdMolStandardize`: `Normalizer`, `LargestFragmentChooser` (salt stripping), `Uncharger`, `TautomerEnumerator`
- **Deduplication** — on InChIKey *after* standardization, never on raw SMILES
- **Curation pitfalls** — the list below, memorized

### The curation pitfalls that end careers

| Pitfall | What goes wrong |
|---|---|
| **Duplicates** | Same compound under different SMILES, salt forms, registry IDs. Dedupe on InChIKey after standardization. |
| **Stereochemistry** | Enantiomers with 100× potency differences collapsed into one row. Decide explicitly: keep, strip, or split. |
| **Tautomers** | Same molecule, two valid depictions, two different fingerprints. Canonicalize before deduplication. |
| **Mixed assay units** | IC50 vs Ki vs EC50 vs Kd are **not** interchangeable. nM vs µM vs "% inhibition at 10 µM" in one column is the classic silent killer. Filter on `standard_type` and `standard_units` explicitly. |
| **Activity aggregation** | One compound, six measurements — median or mean? Take the median of same-assay-type values and **drop compounds whose measurements span >1 log unit**, because that spread means someone's data is wrong and you don't know whose. |
| **Censored data** | `>10000 nM` is not `10000 nM`. Decide: drop, or treat as a class label. |
| **Assay confidence** | ChEMBL has `confidence_score` and `data_validity_comment` for a reason. Filter on them. |

### Why it matters
This layer *is* the computational half of medicinal chemistry. When a team asks "is this hit series worth pursuing?", the answer comes from substructure filtering, property profiling, and similarity searching. For RNA specifically, the chemical space is narrow and strange — heavily aromatic, often cationic — and the only way to say anything rigorous about it is to compute properties over thousands of compounds correctly.

**And for this project specifically: standardization is not preprocessing, it is the experiment.** If your RNA binders are salt-stripped and your decoys aren't, you will "discover" a property difference that is entirely an artifact of your own pipeline. That is the exact failure mode you're writing a paper about. Do not commit it.

### Resource
**[TeachOpenCADD](https://projects.volkamerlab.org/teachopencadd/)** talktorials **T001–T008** (v2026.4.1, actively maintained, CC-BY-4.0). The only resource that is simultaneously maintained, written as a teaching *sequence* rather than a reference, and covers the full pipeline with biological rationale attached.

**Do both** — pair it with **[Pat Walters' practical_cheminformatics_tutorials](https://github.com/PatWalters/practical_cheminformatics_tutorials)** (38+ notebooks, MIT, every one with a Colab link). TeachOpenCADD teaches concepts; Walters teaches craft — the small decisions practitioners make that no textbook writes down. [His blog](https://patwalters.github.io/) is the best writing in the field; read it weekly, permanently.

> ⚠️ **Do not use the `rdkit/rdkit-tutorials` GitHub repo** — frozen since March 2023, deprecated APIs. Use the [RDKit Cookbook](https://www.rdkit.org/docs/Cookbook.html) as a reference instead.

### Hours
TeachOpenCADD T001–T008 22 · Walters fundamentals 10 · building `curate.py` on your own data 13. **≈ 45 h**

### Deliverable → WP2
`src/curate.py` — raw → clean parquet, zero manual steps, with a logged compound count at every filter stage.

### Proof of skill
> Run the pipeline and read the log. **If it says "3,412 in, 3,412 out," you did it wrong.** You should be able to point at each loss and say what it was: unparseable SMILES, salt forms merged, tautomer duplicates collapsed, out-of-range MW. Write that explanation into the README.

---

## Module 4 · Statistics and the replication gate 🚩
**~30 hours · Weeks 8–9 · → WP3**

### Skills
- Non-parametric testing: Mann–Whitney U, Kolmogorov–Smirnov — and why you use these rather than t-tests on descriptor distributions
- **Effect sizes**: Cliff's delta, standardized mean difference. A p-value without an effect size is not a finding
- Bootstrap confidence intervals
- Multiple testing correction: Benjamini–Hochberg across a descriptor panel
- Distribution visualization: overlaid histograms, ECDFs, violin/box plots done honestly

### Why it matters
With n=153 compounds and 20 descriptors, you will find "significant" differences by chance alone if you don't correct for multiplicity — and with large negative sets you will find *significant* differences that are trivially *small*. The entire critique this project makes rests on distinguishing "statistically detectable" from "practically meaningful." You cannot make that argument without effect sizes and confidence intervals.

This is also the module that makes you a better reader of the literature. Once you've done it, you will notice how many published property comparisons report only p-values.

### Resource
[Common Statistical Tests are Linear Models](https://lindeloev.github.io/tests-as-linear/) for the conceptual foundation, plus `scipy.stats` documentation. For effect sizes and bootstrapping, the [`scipy.stats.bootstrap`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.bootstrap.html) docs are sufficient — this is not a large body of theory, it's about 6 hours of concepts and then practice.

### Hours
Statistical concepts 10 · scipy practice 6 · the replication analysis 14. **≈ 30 h**

### Deliverable → WP3 · **GO/NO-GO GATE**
A table comparing your computed R-BIND-vs-FDA property statistics to the published values from Morgan 2017 and Donlic 2022.

You should recover: fraction sp³ lower (p<0.001), aromatic rings higher (p<0.001), logP higher, stereocenters lower — and MW/TPSA/rotatable bonds *not* significant in the n=104 comparison.

### Proof of skill
> **Do not proceed past this module until you can reproduce a published result or explain precisely why you can't.** Acceptable explanations: different RDKit descriptor implementation, different standardization, different compound set after your curation. Unacceptable: "the numbers are different, moving on." If you cannot recover a known answer, every novel result afterward is uninterpretable.

---

# PHASE 2 — FALL TERM

---

## Module 5 · Molecular similarity, fingerprints, and matched controls
**~40 hours · Oct–Nov 2026 · → WP4**

### Skills
- **Fingerprints** — Morgan/ECFP (understand the radius↔diameter naming trap: radius 2 = ECFP4), RDKit fingerprints, MACCS keys. A fingerprint is a lossy hash; bit collisions are real
- **Similarity** — Tanimoto coefficient, the ~0.35 "similar enough" folklore threshold and why it's folklore
- **SMARTS and substructure search** — how you encode medicinal-chemistry intuition as executable code
- **Scaffolds** — Bemis–Murcko frameworks, generic scaffolds, scaffold counting
- **Matched-control design** — property matching, propensity-style matching, and the DUD-E approach

### Why it matters
Matched controls are how experimental science handles confounding, and computational chemistry adopted the idea late and unevenly. The DUD-E paper (Mysinger 2012) built property-matched decoys so that a docking program couldn't win by noticing that actives are just bigger than decoys — and then a decade later people showed DUD-E itself still had exploitable bias. That whole arc is the intellectual history your project sits in.

For RNA, no matched decoy set exists publicly. **You are building one.**

### Resource
**[Mysinger MM, Carchia M, Irwin JJ, Shoichet BK. "Directory of Useful Decoys, Enhanced (DUD-E)." *J Med Chem* 2012, 55(14), 6582–6594.](https://doi.org/10.1021/jm300687e)** Read it as a methods paper — this is the technique you're implementing. Then TeachOpenCADD T004–T006 for fingerprints, similarity, and clustering.

### Hours
Fingerprints and similarity 12 · SMARTS/scaffolds 8 · DUD-E paper + matching implementation 20. **≈ 40 h**

### Deliverable → WP4
`src/match_decoys.py` producing three negative sets (naive FDA, assay-internal ROBIN non-hits, property-matched decoys), plus a four-way overlaid property distribution figure demonstrating the matching worked.

### Proof of skill
> Your matched decoys should be statistically indistinguishable from the binders on MW, cLogP, HBD, HBA, rotatable bonds and net charge — **and simultaneously** have low ECFP4 Tanimoto similarity to them. Show both, in one figure. If the matching is good, the property histograms overlay almost perfectly while the similarity distribution sits low.

---

## Module 6 · The core analysis 🎯
**~35 hours · Nov–Dec 2026 · → WP5**

### Skills
- Designing a controlled computational comparison
- Reporting a degradation curve across control conditions
- Publication-quality multi-panel figures
- Writing results honestly when they're null

### Why it matters
This is the module where you stop learning tools and start doing science. The skill being built is judgment: knowing which comparison answers the question, what the appropriate control is, and how to present a result that might disappoint you.

### Resource
No new tool to learn. The relevant reading is [Claus Wilke, *Fundamentals of Data Visualization*](https://clauswilke.com/dataviz/) (free online, the best book on scientific figures) for the presentation half.

### Hours
Analysis 20 · figures 10 · writing up interim results 5. **≈ 35 h**

### Deliverable → WP5
**The core result table:** every descriptor × every negative set, with effect sizes and bootstrap CIs, showing how the apparent separation changes from naive → assay-internal → property-matched controls.

### Proof of skill
> Explain this table to someone in two minutes without them needing to ask a clarifying question. If they ask "so does the rule work or not?" and you can answer with a number and a caveat, you have it.

---

## Module 7 · Machine learning done honestly
**~50 hours · Dec 2026 – Jan 2027 · → WP6 + WP7 baseline**

### Skills — tier 1, non-negotiable

1. **Scaffold splitting vs random splitting.** This matters more than every algorithm choice combined. Under a random split, near-identical analogs land in both train and test; your model memorizes the series and reports R² = 0.9. Under a scaffold split it collapses to 0.3. **The 0.3 is the truth.** Then the further uncomfortable truth: [scaffold splits themselves overestimate virtual screening performance](https://arxiv.org/abs/2406.00873), because structurally similar molecules can have different Murcko scaffolds. Butina/sphere-exclusion cluster splits are stricter; temporal splits are the gold standard when timestamps exist (ChEMBL has publication years — use them).
2. **Proper baselines.** Before anything else: predict the majority class. Then ECFP4 + random forest. If your sophisticated model doesn't beat ECFP4+RF on a scaffold split, you have discovered nothing.
3. **Data leakage.** Scaling or feature-selecting before splitting. Duplicates spanning the split boundary. Tuning hyperparameters on the test set. Use `sklearn.pipeline.Pipeline` — it exists to make leakage structurally impossible.
4. **Imbalanced data.** Screening hit rates are 0.1–1%. Accuracy is meaningless. Use PR-AUC, **enrichment factor at 1%**, and BEDROC. Understand why ROC-AUC flatters you on imbalanced screening data.
5. **Applicability domain.** A model asked about a scaffold it has never seen should say "I don't know." Implement it as nearest-neighbor Tanimoto to the training set.

### Skills — tier 2
SHAP and feature importance (with the caveat that SHAP on 2048 hashed ECFP bits produces *"bit 1017 matters,"* which is not chemistry — map bits back to substructures or use interpretable descriptors).

### On deep learning — the honest answer
**For datasets under ~1,000 compounds, deep learning is essentially never worth it.** ECFP4 + random forest will match or beat a graph neural network, train in seconds instead of hours, run on your laptop, and be interpretable. This is the repeated finding of every careful benchmark for the last five years, not conservatism.

Deep learning starts earning its keep around 5,000–10,000+ compounds. **Your R-BIND dataset is 153 compounds. Use a random forest and be right.** If you find yourself installing PyTorch for this project, re-read §3 of the project plan.

### Why it matters
A QSAR model's only purpose is to decide which compounds to make next — each costing a chemist weeks and real money. A model validated on a random split will confidently recommend analogs of things you already made, look brilliant retrospectively, and fail on the novel scaffold you actually needed. **The scaffold-split discipline is the difference between a model that saves a program and one that burns it.**

### Resource
**[INRIA's scikit-learn MOOC](https://inria.github.io/scikit-learn-mooc/)**, modules 1–5. Free, no signup for the book form, written by scikit-learn core developers, and obsessive about validation methodology and overfitting — which is precisely the skill that transfers to chemistry. Chosen over Andrew Ng (teaches you to implement gradient descent by hand, which you will never do) and fast.ai (deep-learning-first, backwards for your data sizes).

Then: **[Pat Walters, "Some Thoughts on Splitting Chemical Datasets"](http://practicalcheminformatics.blogspot.com/2024/11/some-thoughts-on-splitting-chemical.html)** — read this three times.

### Hours
INRIA MOOC modules 1–5 28 · chemistry-specific ML notebooks 10 · promiscuity analysis 12. **≈ 50 h**

### Deliverable → WP6
Promiscuity and frequent-hitter analysis: per-compound RNA target counts from ROBIN, PubChem cross-assay activity, PAINS flags, and the re-run comparison on selective vs promiscuous binders.

### Proof of skill
> Train ECFP4 + random forest on your data under three splits — random, Murcko scaffold, Butina cluster. Report ROC-AUC, PR-AUC and EF@1% for each with error bars. **Then deliberately introduce the leakage bug** (scale before splitting) and show how much it inflates your score. You will never forget it.

---

# PHASE 3 — WINTER TERM

---

## Module 8 · Rule evaluation and enrichment statistics
**~30 hours · Jan–Feb 2027 · → WP7**

### Skills
- Implementing a published rule specification exactly, from the paper alone
- Virtual screening metrics: enrichment factor at 1%/5%, BEDROC, PR-AUC, and what each hides
- Bootstrap CIs on enrichment factors
- Comparing a rule against meaningful baselines (random, Ro5, QED, trained model)

### Why it matters
"Enrichment factor 3.2" is the currency of virtual screening claims, and it is routinely reported without error bars on datasets far too small to support it. Learning to put a confidence interval on an enrichment factor will change how you read every screening paper for the rest of your career.

### Resource
Truchon & Bayly, "Evaluating Virtual Screening Methods: Good and Bad Metrics for the 'Early Recognition' Problem," *J Chem Inf Model* **2007**, 47(2), 488–508 — the BEDROC paper, still the clearest treatment of why ROC-AUC is the wrong metric for screening.

### Hours
Metrics theory 8 · implementing STaR + baselines 10 · evaluation across splits 12. **≈ 30 h**

### Deliverable → WP7
Enrichment table: STaR rules vs baselines, across random/scaffold/cluster splits, with bootstrap CIs.

### Proof of skill
> Report the STaR enrichment on public data with a confidence interval, and state plainly whether the interval excludes 1.0. The STaR authors report ~1.3× on ROBIN themselves. Your job is to say how certain that number is.

---

## Module 9 · Stratified analysis and knowing when to stop
**~25 hours · Feb–Mar 2027 · → WP8**

### Skills
- Stratified analysis and the power problem
- Recognizing when data cannot support an analysis, and reporting that as a finding
- RNA structural biology vocabulary: hairpins, bulges, internal loops, G-quadruplexes, riboswitches, pseudoknots; base pairing beyond Watson–Crick; stacking as the dominant energetic term

### Why it matters
R-BIND 2.0 couldn't analyze triple helices or riboswitches because they had fewer than 5 ligands each. That is not a flaw in their paper — it is a *fact about the field* that deserves stating loudly. "The public data cannot support motif-specific rules" is a legitimate and useful result, and having the discipline to report it rather than forcing an underpowered analysis is a genuine research skill.

This is also where you pick up enough RNA structural vocabulary to talk to structural biologists, which matters for your fall coursework and for approaching a PI.

### Resource
For RNA structure fundamentals, the relevant chapters of [*Molecular Biology of the Cell*](https://www.ncbi.nlm.nih.gov/books/NBK21054/) (free on NCBI Bookshelf) plus the introduction sections of Bagnolini *et al.* 2023 ([PMC10019373](https://pmc.ncbi.nlm.nih.gov/articles/PMC10019373/)).

**Optional, ~4 hours, high value-per-hour:** install ViennaRNA (`uv add ViennaRNA`) and fold a few sequences with RNAfold to build intuition for secondary structure. This is the one structural tool that runs instantly on a laptop and needs no setup. *Do not* go further into docking or MD — see the traps section.

### Hours
RNA structure reading 8 · stratified analysis 13 · ViennaRNA play 4. **≈ 25 h**

### Deliverable → WP8
Stratified results by RNA structural class and assay type — **or** a documented statement, with per-stratum N, that the public data cannot support the analysis.

### Proof of skill
> Report the sample size in every stratum *before* reporting any statistic from it. If any stratum has n<10, say so in the figure caption.

---

# PHASE 4 — SPRING TERM

---

## Module 10 · Scientific communication
**~30 hours · Apr–May 2027 · → WP9**

### Skills
- Reproducible notebooks: restart-and-run-all before every commit; heavy computation moved to `src/` modules; markdown cells explaining *why*, not *what*
- Figure craft: vector formats for line art, 300+ dpi otherwise, colorblind-safe palettes (viridis, cividis, Okabe-Ito), **never a rainbow colormap**, axes labeled with units, one figure = one claim
- Writing up computational results: question → data → curation with losses → method → validation → result with uncertainty → limitations
- Preprints, licensing, Zenodo DOIs, software citation

### Why it matters
Bluntly: as an undergraduate with no publications, **a public, well-documented, reproducible repo *is* your credential.** A PI evaluating you for a lab position can read your code in ten minutes and learn more than from a transcript. And the reproducibility crisis in computational drug discovery is severe enough that "this person documents their curation decisions" is genuinely distinguishing rather than baseline.

### Resource
**[The Turing Way](https://the-turing-way.netlify.app/)** — the only resource that treats reproducibility as a coherent skill set rather than scattered tips. Pair with [Wilke's *Fundamentals of Data Visualization*](https://clauswilke.com/dataviz/).

### Hours
Turing Way core chapters 8 · Wilke 6 · writing the draft 16. **≈ 30 h**

### Deliverable → WP9
4-page preprint-format draft: abstract, methods, three publication-quality figures, results, limitations.

### Proof of skill
> Hand the repo to someone in a different field and have them try to reproduce Figure 2 from the repo alone, with no help from you. **Every question they have to ask is a bug in your documentation.**

---

## Module 11 · Release and outreach
**~20 hours · May–Jun 2027 · → WP9**

### Skills
- Zenodo deposition and DOI minting
- Preprint submission (chemRxiv for chemistry-leaning, bioRxiv for biology-leaning — note bioRxiv does not accept undergraduate theses or term papers, but an undergraduate as author on genuine research is fine)
- Writing a cold email to a PI that gets answered

### Deliverable → WP9
Dataset on Zenodo with a DOI under CC BY 4.0. Tagged code release. Preprint posted. Emails sent.

### Proof of skill
> Email a UCI pharm-sci or chemistry PI with the preprint and repo link. **A public reproducible project makes that email answerable** in a way that "I'm interested in computational drug discovery" is not.

---

# Traps and time sinks

Ranked by how much time they will cost you.

### 1. Tutorial hell / infinite preparation
The most common failure mode, by a wide margin. You will feel unready to start the real project after Module 1. Start anyway. Every hour past ~120 h of pure tutorial before touching your own data is wasted.

### 2. The environment rabbit hole
People lose *weeks* to conda solver hangs and mixed conda/pip installs. Prevention: one `uv` project, `uv add` for everything, never `sudo pip`. **If an environment breaks, delete it and rebuild from the lockfile — do not debug it.** Rebuilding takes 90 seconds; debugging takes four hours.

### 3. Skipping standardization
Feels like boring plumbing; is actually the entire game. A model trained on un-deduplicated, salt-form-duplicated data produces beautiful meaningless numbers and you won't find out until someone asks a hard question. **Curation is not a step before the science. It is the science** — and in this project it is literally the subject matter.

### 4. Random splits and the resulting fake results
The field's most persistent self-deception. **If your R² is above 0.8 on a chemistry dataset, your first assumption should be leakage, not success.**

### 5. Jumping to deep learning
GNNs are more interesting than random forests, and that is the trap. On a 153-compound dataset a GNN is strictly worse in accuracy, runtime, interpretability, and your ability to defend it. Earn the right to use deep learning by first showing the baseline is insufficient.

### Secondary traps

- **Docking-as-oracle.** Docking scores are not binding affinities. For RNA, top-pose success is ~54% at best (rDock), ~29% for Vina, and Boltz-2 scores at literal chance on ROBIN. **This project deliberately contains no docking.** That is a feature.
- **Out-of-order notebook execution.** Cell `[47]` above cell `[12]` means your results are unreproducible. Restart-and-run-all before you believe any number.
- **Chasing every new model.** A new AlphaFold-adjacent model drops monthly. Depth in RDKit beats breadth across twenty half-learned tools.
- **Trusting dead documentation.** Check the last-commit date before trusting any repo. `rdkit/rdkit-tutorials` has been frozen since 2023 and will hand you deprecated APIs.
- **Installing AlphaFold3 or GROMACS on your laptop.** Multi-day yaks with near-zero payoff at your stage, and this project needs neither.
- **Buying a course.** Everything here is free and better than the paid alternatives. There is no $300 Udemy course in this field worth your money.
- **Ignoring UCI's resources.** You have a **free one-time 1,000 core-hour HPC3 allocation** just for having a UCInetID ([rcic.uci.edu](https://rcic.uci.edu/hpc3/)), library access to paywalled journals (**use this in week 1 to get the Wen 2026 paper**), and faculty doing exactly this work.

---

# Beyond this project

Skills deliberately *not* in this curriculum, with a note on when to pick them up. Do not touch these until the preprint is posted.

| Skill | When it becomes worth learning |
|---|---|
| **Molecular docking** (AutoDock Vina, smina, gnina) | When you have a protein target with a good structure and a specific pose question. For RNA, know that the field's own benchmarks put it at 29–54% success — approach with calibrated skepticism. |
| **Structure prediction** (Boltz-2, Chai-1) | Boltz-2 is MIT-licensed and free, and ChimeraX has a built-in tool that installs it for you on a Mac. Fun and useful — but not for this project. |
| **Molecular dynamics** (OpenMM) | When you need conformational ensembles. Python-native, so it composes with what you know. Learn GROMACS only if a lab you join runs GROMACS. |
| **Deep learning** (PyTorch, chemprop, GNNs) | At 5,000+ compound datasets. chemprop v2 is the pragmatic entry point. |
| **PBPK / PK/PD modeling** | Directly relevant to your pharm-sci degree and a genuinely underexplored open-tooling space. [Open Systems Pharmacology](https://www.open-systems-pharmacology.org/) is free and GPL. **This is probably your best second project.** |
| **Structural visualization** (ChimeraX) | Anytime — it's free, actively developed, and 3 hours gets you publication-quality figures. |
