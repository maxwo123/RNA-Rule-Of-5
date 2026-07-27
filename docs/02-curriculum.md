# The Course

*A step-by-step plan for teaching yourself the computer skills this project needs — starting from no programming experience at all.*

**Where you're starting:** organic chemistry and intro bio done. No coding. No computational chemistry. A Mac laptop.

**Total time:** about 380 hours spread over 10 months, part-time.

*Any unfamiliar word is in [`04-glossary.md`](04-glossary.md).*

---

## How this works

**There's no separate "practice phase."** Every module here teaches you something *and* finishes a real piece of the project at the same time.

This is on purpose. The most common way self-taught projects die is what people call *tutorial hell* — doing exercises forever because you never feel ready for the real thing. You will not feel ready after Module 1. **Start anyway.** Aim for roughly 30% tutorials and 70% struggling with your own actual problem.

**Each module tells you:**
- **What you'll learn**
- **Why it matters** — how it connects to real drug discovery
- **Where to learn it** — one free resource, and why that one
- **How long** — realistic for a beginner, including time spent stuck
- **What you'll have made** — the real project piece
- **How you'll know you learned it** — a test

Tick skills off in [`../SKILLS.md`](../SKILLS.md) as you go.

---

## The schedule

You have roughly **8 weeks** before fall classes start in late September. That is not enough time for all of this, and pretending otherwise just makes you feel behind. So:

| When | Modules | Hours per week |
|---|---|---|
| **Summer (Aug – late Sep)** | 1–4 | 15–20 |
| **Fall (Oct – Dec)** | 5–7 | 6–8 |
| **Winter (Jan – Mar)** | 8–9 | 6–8 |
| **Spring (Apr – Jun)** | 10–11 | 5–6 |

By the end of summer you'll be able to pull chemical data off the internet, clean it properly, calculate molecular properties, and reproduce a published analysis. **That's already more than most students bring to a computational lab.**

---

# SUMMER

## Module 1 · Learning to program
**~55 hours · weeks 1–3 · finishes Step 0**

### What you'll learn

**Python** — the programming language. Just the basics: storing values, repeating things, making decisions, writing reusable chunks of code.

**pandas** — a Python tool for working with tables. Think of it as Excel that you write instructions for instead of clicking. Loading a file, filtering rows, grouping, combining tables, removing duplicates.

**matplotlib and seaborn** — tools for making graphs.

**Jupyter** — where you'll actually write code. It mixes code, results, and notes in one document, like a lab notebook.

**git and GitHub** — how you save versions of your work and put it online. GitHub is also where people will look to judge your work.

**Project organization** — keeping raw data separate from processed data, and never editing raw data by hand.

**Deliberately skipped:** classes, decorators, advanced git commands. You don't need them and learning them now would cost you weeks.

### Why it matters

Every decision in computational drug discovery comes down to a table — molecules as rows, properties as columns. A question like *"which of these 40,000 measurements are real, separate, comparable results?"* is a pandas question. Get it wrong and you build something that confidently produces nonsense.

**The chemistry comes after the spreadsheet.**

### Where to learn it

**[Software Carpentry: Plotting and Programming in Python](https://swcarpentry.github.io/python-novice-gapminder/)** — about 15 hours, free.

Why this one: it was built specifically for scientists with zero programming background who need tables and graphs. Other popular courses spend chapters on building websites and processing text, which you'll never do here.

For git: **[Learn Git Branching](https://learngitbranching.js.org/)** (visual and interactive, ~3 hours) plus [Software Carpentry's git lesson](https://swcarpentry.github.io/git-novice/) (~4 hours).

### Setting up your computer — do this in your first 3 hours

You need a way to install Python and its add-on tools. Use one called **`uv`**. Don't install Anaconda — it's the traditional choice but it's slow and causes problems that will eat days of your time.

```bash
# run once, ever
curl -LsSf https://astral.sh/uv/install.sh | sh

# then, inside your project folder
cd ~/Desktop/RNA-Rule-Of-5
uv sync
uv run jupyter lab
```

That last command opens Jupyter in your browser. That's where you'll work.

### Time
Software Carpentry 15 · practicing pandas on real data 15 · graphs 8 · git 7 · setup 3 · getting stuck 7. **≈ 55 hours**

### What you'll have made
A working setup, your project folders, and your first saved work on GitHub.

### How you'll know you learned it
> Download a file of chemical data. Make one figure with three panels showing different things about it. **The real test isn't the figure — it's that someone else could download your project, run it, and get the exact same figure.**

---

## Module 2 · Getting chemical data
**~20 hours · week 4 · finishes Step 1**

### What you'll learn

**File formats for molecules** — and what each one loses. **SMILES** writes a structure as a line of text but has no 3D information. **SDF** can hold 3D coordinates and extra data. **PDB** and **mmCIF** hold structures of big molecules like RNA.

**Getting data from databases automatically** — ChEMBL and PubChem both let you request data with code instead of clicking through a website. This matters because clicking isn't repeatable and code is.

**Recording where things came from** — for every file: the link, the date, a checksum (a fingerprint proving the file hasn't changed), and its license.

### Why it matters

When someone asks "which version of that database, downloaded when, filtered how?" — and someone always asks — the answer needs to already be written down. This is also the fastest way to be useful in a lab, because most research groups genuinely don't know where their own reference data came from.

### Where to learn it

The [ChEMBL data access guide](https://chembl.gitbook.io/chembl-interface-documentation/web-services) and the [PubChem tutorial](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest-tutorial). Both are short. PubChem's is just web links — no special software needed.

### Time
File formats 5 · ChEMBL 6 · PubChem and structures 4 · downloading and documenting your data 5. **≈ 20 hours**

### What you'll have made
All your raw data downloaded, with a complete record of where each file came from.

### How you'll know you learned it
> Figure out how many molecules are really in R-BIND. The paper says 153, the spreadsheet has 164 rows, another source says 175. **This is an actual unanswered question in your project, not a practice exercise.** Write down the answer and how you got it.

---

## Module 3 · Working with molecules in code
**~45 hours · weeks 5–7 · finishes Step 2**

### What you'll learn

**RDKit** — the main free software for handling molecules in Python. It's the single most important tool in this whole course. You'll use it to:

- Read structures written as SMILES text
- **Calculate properties** — molecular weight, logP, polar surface area, H-bond donors and acceptors, ring counts, fraction of sp³ carbons. You already understand what these mean from organic chemistry; RDKit just computes them for thousands of molecules at once.
- **Standardize structures** — strip off salt counterions, fix charges, pick one form when a molecule can be drawn multiple ways (tautomers, which you know from keto-enol)
- **Find duplicates reliably** — by generating a unique text fingerprint (an InChIKey) for each molecule *after* standardizing

### The mistakes that ruin datasets

Learn these now. They're the reason most computational projects quietly fail.

| Mistake | What goes wrong |
|---|---|
| **Duplicates** | The same molecule appears twice under different names, salt forms, or ID numbers. Fix: standardize first, then remove duplicates by InChIKey. |
| **Stereochemistry** | Two enantiomers can differ 100× in potency but get merged into one row. Decide on purpose what to do. |
| **Tautomers** | The same molecule drawn two valid ways looks like two different molecules to a computer. Pick one form first. |
| **Mixed units** | IC50, Ki, and EC50 are **not** the same measurement. nM, µM, and "% inhibition" mixed in one column is the classic silent disaster. |
| **Combining repeated measurements** | If one molecule was measured six times, what do you report? Take the middle value of same-type measurements — and throw out molecules whose measurements disagree by more than 10×, because that means someone's data is wrong and you don't know whose. |
| **"Greater than" values** | `>10000 nM` does not mean `10000 nM`. It means "we couldn't measure it." Decide how to handle these. |

### Why it matters

This is what computational medicinal chemistry actually *is* day to day. When a team asks "is this series of molecules worth pursuing?", the answer comes from calculating properties and comparing structures across thousands of compounds.

**For your project specifically: cleaning isn't preparation, it's the experiment.** If your RNA binders get salt-stripped and your comparison molecules don't, you'll find a "difference" you manufactured yourself. That's the exact error your paper is about. Don't commit it.

### Where to learn it

**[TeachOpenCADD](https://projects.volkamerlab.org/teachopencadd/)**, lessons T001 through T008. Free, actively maintained, written as a course rather than a reference manual, and it explains the biology behind each step.

**Do this one too:** [Pat Walters' cheminformatics tutorials](https://github.com/PatWalters/practical_cheminformatics_tutorials) — over 38 notebooks you can run in your browser without installing anything. TeachOpenCADD teaches the concepts; Walters teaches the judgment calls that no textbook writes down. [His blog](https://patwalters.github.io/) is the best writing in this field — read it regularly, forever.

> ⚠️ **Don't use the official `rdkit-tutorials` repository.** It hasn't been updated since 2023 and will teach you commands that no longer work.

### Time
TeachOpenCADD 22 · Walters 10 · building your own cleaning script 13. **≈ 45 hours**

### What you'll have made
One script that turns raw downloaded files into a clean dataset, with no manual steps, that counts how many molecules it removes at each stage.

### How you'll know you learned it
> Run your script and read its log. **If it says "3,412 in, 3,412 out," something is wrong.** You should be able to point at every molecule you lost and say why: unreadable structure, salt form merged, duplicate removed, wrong size. Write that explanation into your project's README.

---

## Module 4 · Statistics, and checking your work 🚩
**~30 hours · weeks 8–9 · finishes Step 3**

### What you'll learn

**Comparing two groups** when the data isn't a nice bell curve — which molecular properties never are. The standard tools here are called the Mann–Whitney U test and the Kolmogorov–Smirnov test. You'll learn when to use them, not the math behind them.

**Effect size** — *how big* a difference is, as opposed to how confident you are it exists. This is the number that actually matters and it's routinely missing from published papers.

**Confidence intervals** — the range showing how uncertain your number is. The computer calculates these for you with a technique called bootstrapping; you just need to know what it means.

**Correcting for testing many things at once** — if you test 20 properties, about one will look "significant" purely by chance. There's a standard adjustment for this.

### Why it matters

With 153 molecules and 20 properties, you'll find fake "significant" results if you don't correct for it. And with very large comparison groups you'll find real differences that are far too small to care about.

Your entire argument depends on telling those apart. You cannot make it without effect sizes and confidence intervals.

This also makes you a much better reader. Once you've done this, you'll start noticing how many published comparisons report only p-values — and you'll know why that's not enough.

### Where to learn it

[Common Statistical Tests are Linear Models](https://lindeloev.github.io/tests-as-linear/) for the concepts, plus the documentation for Python's `scipy.stats`. This isn't a huge amount of theory — maybe 6 hours of ideas, then practice.

### Time
Concepts 10 · practice 6 · doing the actual comparison 14. **≈ 30 hours**

### What you'll have made · **CHECKPOINT** 🚩
A table putting your calculated numbers next to the published ones, showing you can reproduce a known result.

### How you'll know you learned it
> **Do not go past this module until you can reproduce a published result, or explain exactly why you can't.**
>
> Acceptable explanations: different software version, different cleaning choices, different number of molecules. Not acceptable: "the numbers are different, moving on."
>
> If you can't get a known answer, you'd have no way to tell a real discovery from a bug in your code.

---

# FALL

## Module 5 · Comparing molecules, and building fair controls
**~40 hours · Oct–Nov · finishes Step 4**

### What you'll learn

**Molecular fingerprints** — a way of turning a molecule into a long list of 0s and 1s recording which pieces it contains. This lets a computer compare two molecules instantly. The common type is called ECFP4.

**Tanimoto similarity** — a 0-to-1 score for how alike two fingerprints are.

**Scaffolds** — the core skeleton of a molecule with the decorations stripped off. Molecules in the same drug series share one.

**Building matched control groups** — picking control molecules that are similar to your test molecules in basic ways, so those basic properties can't explain your result.

### Why it matters

Matched controls are how experimental science deals with confounding. You already know the idea from lab; computational chemistry adopted it late and unevenly.

The technique you'll use was invented in a 2012 paper for protein drug discovery. People built control molecules matched on size and greasiness so that software couldn't "win" just by noticing that real drugs are bigger. Then ten years later, other researchers showed that even those controls had exploitable flaws.

**For RNA, no matched control set exists publicly at all. You're building the first one.**

### Where to learn it

**Mysinger et al., "Directory of Useful Decoys, Enhanced," *J Med Chem* 2012, 55, 6582.** Read it as an instruction manual — this is the exact technique you're implementing. Then TeachOpenCADD lessons T004–T006 for fingerprints and similarity.

### Time
Fingerprints and similarity 12 · scaffolds 8 · reading the paper and building the matching 20. **≈ 40 hours**

### What you'll have made
A script producing three control groups, plus a figure showing all four groups' properties side by side.

### How you'll know you learned it
> Your matched controls should look **statistically the same** as your binders on size, greasiness, and H-bonding — while being **structurally different** molecules. Show both in one figure. If the matching worked, the property graphs will overlap almost perfectly while the similarity scores stay low.

---

## Module 6 · The main result 🎯
**~35 hours · Nov–Dec · finishes Step 5**

### What you'll learn

No new software. This module is about judgment: knowing which comparison actually answers the question, and how to present a result that might disappoint you.

You'll also learn to make figures good enough to publish.

### Why it matters

This is where you stop learning tools and start doing science.

### Where to learn it

[Claus Wilke's *Fundamentals of Data Visualization*](https://clauswilke.com/dataviz/) — free online, the best book there is on making scientific figures.

### Time
Analysis 20 · figures 10 · writing up what you found 5. **≈ 35 hours**

### What you'll have made
**The main table of the paper:** every property, compared against every control group, showing how the differences shrink (or don't) as the controls get fairer.

### How you'll know you learned it
> Explain the table to someone in two minutes without them needing to ask a follow-up question. If they ask "so does the rule work or not?" and you can answer with a number and an honest caveat, you've got it.

---

## Module 7 · Machine learning, done honestly
**~50 hours · Dec–Jan · finishes Step 6**

### What you'll learn — the essential part

**Why how you split your data matters more than which method you use.** If you randomly split molecules into a "teaching" set and a "testing" set, nearly identical molecules end up on both sides. Your model memorizes them and scores brilliantly. Split it so that whole molecular families stay on one side, and the score collapses. **The collapsed score is the true one.**

**Always compare against something simple first.** Before anything sophisticated: what happens if you just guess the most common answer? What about a basic method using fingerprints? If your fancy approach can't beat the basic one, you haven't found anything.

**Data leakage** — information from the test set sneaking into training, making results look far better than they are. This is the most common way this field fools itself.

**Measuring performance on lopsided data.** In screening, under 1% of molecules are hits. A model that says "nothing is a hit" is 99% accurate and completely useless. You need measures built for this situation.

**Knowing when a model shouldn't answer.** If you ask about a type of molecule the model has never seen, the honest answer is "I don't know."

### About deep learning — the honest answer

**With fewer than about 1,000 molecules, deep learning is not worth it.** A simple method called a random forest will match or beat it, train in seconds instead of hours, run on your laptop, and be something you can actually explain. This isn't caution — it's what careful comparisons have found repeatedly for years.

Deep learning starts paying off around 5,000–10,000 molecules. **Your dataset is 153.** Use a random forest and be right.

If you catch yourself installing PyTorch for this project, go reread section 3 of the project plan.

### Why it matters

The only reason to build a prediction model is to decide which molecules to make next — and each one costs a chemist weeks of work and real money. A model checked with a random split will confidently recommend variations of things you already made, look great in hindsight, and fail on the genuinely new molecule you needed.

### Where to learn it

**[INRIA's scikit-learn course](https://inria.github.io/scikit-learn-mooc/)**, modules 1–5. Free, no signup, written by the people who maintain the software. It's obsessive about *checking your work properly*, which is exactly the skill that carries over to chemistry.

Then read Pat Walters' post ["Some Thoughts on Splitting Chemical Datasets"](http://practicalcheminformatics.blogspot.com/2024/11/some-thoughts-on-splitting-chemical.html). Three times.

### Time
The course 28 · chemistry-specific practice 10 · your sticky-molecule analysis 12. **≈ 50 hours**

### What you'll have made
Your analysis of which molecules are sticky versus picky, and what happens to the main result when you use only the picky ones.

### How you'll know you learned it
> Train the same simple model three ways — random split, scaffold split, cluster split — and report all three scores.
>
> **Then break it on purpose.** Introduce the leakage mistake deliberately and watch your score jump. You will never forget it after that.

---

# WINTER

## Module 8 · Testing the rules properly
**~30 hours · Jan–Feb · finishes Step 7**

### What you'll learn

How to take a rule described in a paper and implement it exactly from the description alone.

**Enrichment factor** — if you use a rule to pick molecules, how many more hits do you get than picking at random? 2 means twice as good as random. 1 means the rule is useless.

How to put an honest uncertainty range on that number.

### Why it matters

"Enrichment factor 3.2" is the standard claim in this field, and it's usually reported with no uncertainty at all, often on datasets far too small to support it.

Learning to put a confidence interval on one of these will change how you read every screening paper for the rest of your career.

### Where to learn it

Truchon & Bayly, "Evaluating Virtual Screening Methods," *J Chem Inf Model* 2007, 47, 488. It explains clearly why the most commonly reported score is the wrong one for screening.

### Time
Concepts 8 · implementing the rules and baselines 10 · testing across splits 12. **≈ 30 hours**

### What you'll have made
A table showing how the STaR rules perform against simple baselines, with uncertainty ranges.

### How you'll know you learned it
> Report the enrichment with a confidence interval and say plainly whether that interval excludes "no better than random." The rule's own authors reported about 1.3×. Your job is to say how sure anyone can be about that.

---

## Module 9 · Slicing the data, and knowing when to stop
**~25 hours · Feb–Mar · finishes Step 8**

### What you'll learn

How to analyze subgroups, and how to tell when a subgroup is too small to say anything about.

**RNA structure vocabulary** — hairpins, bulges, internal loops, G-quadruplexes, pseudoknots, riboswitches. How bases pair in ways beyond standard Watson-Crick, and why stacking is the dominant force holding RNA shapes together.

### Why it matters

The R-BIND authors couldn't analyze certain RNA shapes because they had fewer than 5 molecules each. That's not a flaw in their paper — it's a fact about the whole field, and it deserves to be said clearly.

**"The available data can't answer this" is a legitimate result.** Having the discipline to report it instead of forcing an analysis on 4 data points is a genuine research skill, and a rare one.

This module also gives you enough vocabulary to talk to structural biologists — useful for your fall classes and for approaching a professor.

### Where to learn it

The RNA chapters of [*Molecular Biology of the Cell*](https://www.ncbi.nlm.nih.gov/books/NBK21054/), free on NCBI.

**Optional and fun, ~4 hours:** install ViennaRNA and use it to predict how an RNA sequence folds. It runs instantly on a laptop and gives you real intuition. Don't go further into structural software than this — see the traps section.

### Time
Reading about RNA structure 8 · the analysis 13 · playing with ViennaRNA 4. **≈ 25 hours**

### How you'll know you learned it
> Report how many molecules are in each category **before** reporting any result from that category. If any group has fewer than 10, say so right in the figure caption.

---

# SPRING

## Module 10 · Writing it up
**~30 hours · Apr–May · finishes Step 9**

### What you'll learn

**Making your work reproducible** — restarting and rerunning your notebooks before saving, moving heavy code out into separate files, writing notes that explain *why* rather than *what*.

**Making good figures** — save them at high resolution, use color schemes that work for colorblind readers, never use a rainbow color scale, always label axes with units, and make each figure say exactly one thing.

**Structuring a scientific write-up** — question, where the data came from, how you cleaned it and what you lost, what you did, how you know it isn't a mistake, the result with its uncertainty, and what your study can't tell you.

### Why it matters

Bluntly: as an undergraduate with no publications, **a well-documented public repository is your credential.** A professor deciding whether to take you into their lab can read your code in ten minutes and learn more than from your transcript.

And enough computational papers are irreproducible that "this person writes down their decisions" genuinely makes you stand out.

### Where to learn it

**[The Turing Way](https://the-turing-way.netlify.app/)** — a free handbook on doing reproducible research. Pair it with Wilke's visualization book from Module 6.

### Time
Turing Way 8 · figures 6 · writing the draft 16. **≈ 30 hours**

### How you'll know you learned it
> Give your repository to someone in a different field and ask them to recreate Figure 2 using only what's in it, with no help from you. **Every question they have to ask you is something missing from your documentation.**

---

## Module 11 · Publishing and reaching out
**~20 hours · May–Jun · finishes Step 9**

### What you'll learn

How to deposit a dataset so it gets a permanent ID and can be cited. How to post a preprint. How to write an email to a professor that actually gets a reply.

### What you'll have made
Your dataset published with a permanent link. Your code tagged as a release. Your preprint posted. Emails sent.

### How you'll know you learned it
> Email a UCI professor in pharmaceutical sciences or chemistry with your preprint and repository link.
>
> **A finished, reproducible project makes that email answerable** in a way that "I'm interested in computational drug discovery" never is.

---

# Traps to avoid

Ranked by how much time they'll cost you.

### 1. Never starting because you don't feel ready
By far the most common failure. You'll feel unprepared after Module 1. Start anyway. Past roughly 120 hours of tutorials without touching your own data, every additional hour is wasted.

### 2. Getting stuck installing things
People genuinely lose **weeks** to broken software installations. Prevention: use `uv`, keep everything in one project folder, never run installation commands with `sudo`. **If your setup breaks, delete it and rebuild rather than debugging.** Rebuilding takes 90 seconds. Debugging takes four hours.

### 3. Skipping the cleaning step
It feels like boring busywork. It's the entire game. A model built on messy data produces beautiful, meaningless numbers, and you won't find out until someone asks a hard question. In your project specifically, cleaning *is* the subject matter.

### 4. Splitting data randomly
The field's most persistent self-deception. **If your model scores above about 0.8 on chemistry data, assume you have a leak, not a breakthrough.**

### 5. Jumping to deep learning
Neural networks are more interesting than random forests, which is exactly the trap. On 153 molecules a neural network is worse in every way that matters. Earn the right to use one by first showing the simple thing isn't good enough.

### Smaller traps

- **Treating docking scores as truth.** Docking predicts *shapes*, not binding strength, and for RNA it gets the shape right only about half the time. **This project deliberately has no docking in it.** That's on purpose.
- **Running notebook cells out of order.** If cell 47 ran before cell 12, your results might not be reproducible. Restart and rerun before trusting any number.
- **Chasing every new AI model.** A new one comes out monthly. Getting genuinely good at RDKit beats being vaguely familiar with twenty tools.
- **Trusting old tutorials.** Check when a resource was last updated. Outdated guides teach commands that no longer work.
- **Installing heavyweight simulation software.** Multi-day struggles with nearly zero payoff at your stage. This project needs none of it.
- **Paying for a course.** Everything listed here is free and better than the paid options.
- **Forgetting UCI has resources.** You get free supercomputer time just for having a UCInetID, library access to paywalled journals (**use this in week one**), and professors who do exactly this work.

---

# Skills for later

Deliberately left out of this course. Don't touch any of them until your preprint is posted.

| Skill | When it's worth learning |
|---|---|
| **Docking** (predicting how a molecule sits in a target) | When you have a protein with a good structure and a specific question. For RNA, know it only works about half the time. |
| **Structure prediction** (AI that predicts 3D shapes) | Genuinely fun and free now. Not for this project. |
| **Molecular dynamics** (simulating movement) | When you need to know how a target flexes over time. |
| **Deep learning** | When you have 5,000+ molecules. |
| **PBPK and pharmacokinetic modeling** | Directly relevant to your pharm-sci degree, and the free software is genuinely underexplored. **This is probably your best second project.** |
| **Structure visualization** (ChimeraX) | Anytime — it's free and 3 hours gets you publication-quality images. |
