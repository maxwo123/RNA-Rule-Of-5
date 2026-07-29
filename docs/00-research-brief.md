# Background: What This Project Is About

*Read this first. It explains the science, the open question, and why nobody has answered it yet.*

*Any term you don't recognize is defined in [`04-glossary.md`](04-glossary.md).*

---

## 1. Why people want to make drugs that target RNA

Almost every drug you've heard of works by binding to a **protein**. That's the standard picture from your biology courses: a drug fits into a pocket on an enzyme or receptor and changes what it does.

But here's the thing. Only about 1.5% of your genome codes for protein. Around 70–80% of it gets copied into RNA. So if you could make drugs that bind **RNA** instead, you'd suddenly have access to a huge number of new targets — including many diseases that are currently untreatable because the protein involved has no pocket a drug can grab onto.

For a long time this was considered impossible. Then in 2020 the FDA approved **risdiplam**, a pill that treats spinal muscular atrophy by binding an RNA molecule and changing how it gets spliced. It works. It's a normal small molecule, taken orally.

So the field is real. But it's young, and two things should keep you skeptical:

- A very similar drug called **branaplam** was discontinued in clinical trials because it caused nerve damage. The reason appears to be selectivity: risdiplam recognizes basically one RNA sequence pattern, while branaplam recognizes two and therefore stuck to far more RNAs than intended.
- Risdiplam doesn't quite work the way most computational research assumes. It doesn't sit in a deep pocket in the RNA. It works more like glue, stabilizing a spot where RNA and a protein meet.

**The takeaway:** RNA is druggable, selectivity is the hard part, and the field's one big success doesn't cleanly validate the approach everyone is building computer models around.

---

## 2. The Rule of Five, and why it might not apply here

### What the rule is

In 1997 a chemist named Christopher Lipinski looked at drugs that work when swallowed as a pill and noticed a pattern. Molecules tended to absorb poorly if they had:

- more than 5 hydrogen bond donors
- more than 10 hydrogen bond acceptors
- molecular weight above 500
- logP above 5

This became **Lipinski's Rule of Five**, and it's one of the most cited ideas in all of drug discovery. It's not a law of nature — it's a rough filter that helps chemists avoid wasting time on molecules that will never make it into a pill.

### ⚠️ The most important thing to get straight

**Lipinski's rule predicts absorption, not binding.**

It answers one question: *if I swallow this, will it get into my bloodstream?* That's about crossing membranes and surviving the gut. Lipinski said explicitly that his rule tells you **nothing** about whether a molecule binds anything. A compound can pass all four criteria and be completely inert.

The rules people are now proposing for RNA — the STaR rules in the next section — answer a **completely different question**: *will this molecule stick to RNA?*

| The question | The rule | What it's really about |
|---|---|---|
| Will it get into the body? | Lipinski's Rule of Five | Absorption |
| Will it bind my target? | STaR / "RNA rules" | Target engagement |

These are not competing rules and one does not replace the other. **An oral RNA drug needs both.** Risdiplam binds RNA *and* gets absorbed well enough to be a pill.

What the RNA field borrowed from Lipinski was the **format** — a handful of simple numeric cutoffs you can count on your fingers — not the purpose. The name "a Rule of Five for RNA" is partly a branding move. Keep the two apart and a lot of this literature reads more clearly.

*(This project's repo is named `RNA-Rule-Of-5` because that's how the field talks about the idea. Strictly, you're testing a Lipinski-**style** rule for RNA binding, not Lipinski's rule itself.)*

### Why a separate rule might be needed

Here's the reasoning: **Lipinski built his rule entirely from drugs that bind proteins.** Nobody was thinking about RNA. And RNA is chemically very different from protein:

| | Protein target | RNA target |
|---|---|---|
| **Charge** | Mixed — positive and negative patches | The backbone is negatively charged everywhere |
| **Building blocks** | 20 amino acids with very different side chains | 4 bases that are chemically similar to each other |
| **Pocket shape** | Often deep and enclosed | Often shallow and open, more like a groove |
| **Main way it binds things** | H-bonds, shape fit, burying greasy parts | Stacking (like base pairs stack), plus electrostatics |
| **How much it moves** | Fairly rigid | Very flexible, flips between shapes |

So it's completely reasonable to expect that molecules binding RNA would look chemically different from molecules binding proteins.

**The real question is whether that difference is useful.** There's a big gap between:

- *Descriptive:* "the RNA binders we happen to know about look like this"
- *Predictive:* "if you make molecules that look like this, you'll find new RNA binders"

The field has been treating a descriptive observation as if it were predictive. That's the crack this project pries open.

### What exactly you're testing — be precise about this

This distinction is subtle and it's the difference between a careful paper and one that overclaims. The reasoning in the literature runs:

1. RNA is chemically different from protein, so RNA binders might be different too — *a plausible motivation. **You are not testing this.***
2. We measured it: RNA binders differ from FDA-approved drugs in these properties — ***the evidence. This is what you're testing.***
3. Therefore RNA binders occupy their own chemical space, so design your libraries this way — *the conclusion built on top of it.*

**You are attacking the measurement in step 2**, because the comparison group was chosen badly. Step 1 is fine and you're leaving it alone.

Why this matters for how you write your conclusion: even if every difference collapses under fair controls, you will **not** be able to claim "RNA binders aren't chemically distinct." The honest claim is **"we don't currently have good evidence that they are."**

Those are different statements. A reviewer will catch you if you blur them.

### The one-sentence version

For when someone asks what you're working on:

> *"People claim RNA-binding molecules occupy their own region of chemical space, based on comparing them to approved drugs. That comparison has serious confounds. I'm rebuilding it with fair controls to find out how much of the difference is real."*

---

## 3. What people have found so far

Two groups have tried to answer this. Neither answer is settled.

### Answer A: R-BIND (the Hargrove lab)

This group built **R-BIND**, a hand-curated list of small molecules known to work through an RNA target. Then they compared those molecules' properties to FDA-approved drugs.

What they reported: compared to approved drugs, RNA binders are **flatter, more aromatic, greasier, and more positively charged**, with fewer stereocenters.

> ⚠️ **A correction worth memorizing**, because a lot of secondary sources get this backwards: RNA binders came out **greasier** (higher logP), not more polar. And molecular weight, TPSA, and rotatable bonds were **not** significantly different in the original study. If you ever catch yourself writing "RNA binders are more polar," come back and reread this.

**Limitations you need to know about:**

- The whole database is **153 small molecules**. That is tiny for any claim about chemical space.
- The literature cutoff is **December 2019**. The data is over six years old.
- Molecules were included or excluded by human judgment, case by case.
- It only includes molecules with proven biological activity, so molecules that bind RNA in a test tube but were never tested in cells are missing entirely.
- The database website is **dead** (`rbind.chem.duke.edu` no longer resolves). The data survives only in the supporting information files attached to the published papers.

> ⚠️ **Your first real task involves this:** the published paper says 153 molecules, the spreadsheet has 164 rows, and one other source claims 175. **Nobody has resolved this publicly.** Figuring out the real number is a genuine contribution to your own methods section, not busywork.

### Answer B: The STaR rules (Serna Bio)

This is the only thing anyone has published that's actually shaped like Lipinski's rule — real numbers, pass or fail.

A molecule passes if it meets **at least 2 of these 4**:

| Property | Threshold |
|---|---|
| logP (greasiness) | at least 1.5 |
| Molar refractivity (roughly, bulk) | at least 130 |
| Aromatic rings | at least 4 |
| Relative polar surface area | at most 0.30 |

Notice these all point the same direction as R-BIND: greasier, bulkier, flatter, more aromatic.

**Now look at how well it actually works:**

| Tested on | Binders that pass | Non-binders that pass |
|---|---|---|
| Their own private data | over 50% | 29% |
| **ROBIN (public data)** | **34%** | **26%** |
| A generic FDA drug library | ~33% | — |

Read that middle row slowly. On the only public dataset with a fair comparison group, the rule separates binders from non-binders **34% versus 26%**. And about a third of ordinary approved drugs pass it too.

**Also worth knowing:** this paper has been sitting as an unreviewed preprint for about two and a half years. It has very few citations. Neither of the two big 2025 reviews of the field mentions it at all.

### The machine learning version: ROBIN

A third group ran an enormous experiment. They tested **24,572 molecules against 36 targets** — over 1.6 million individual measurements — and found **2,003 molecules that bind at least one RNA**.

Then they trained a computer model to tell RNA binders apart from approved drugs. It scored **AUROC 0.87**, which sounds excellent.

The authors themselves flagged three warnings: their method requires molecules to have a chemical handle to attach them to a glass slide, so molecules without one were never tested; **36% of the hits stuck to multiple unrelated RNAs**; and their model didn't work on real molecules from the published literature.

**This is your main dataset.** It's public, free, and one CSV file.

---

## 4. The problem: an unfair comparison

This section is the heart of the project. Read it twice.

### The logic being used

The published reasoning goes like this:

1. RNA binders differ from approved drugs in properties X, Y, Z
2. *therefore* binding RNA requires molecules with X, Y, Z
3. *therefore* build your screening libraries around X, Y, Z

**Step 1 is a solid measurement.** RNA binders really are flatter, greasier, and more aromatic than approved drugs. Nobody disputes this and your project won't overturn it.

**The problem is step 1 → 2.** That's a jump from "these two groups are different" to "they're different *because of RNA*."

### Why that jump doesn't hold

Think about it as a control problem, the way you would in lab. If you ran an experiment where the treated samples were prepared fresh this week and the control samples came from a batch someone else made last month, any difference you measured would be uninterpretable. Too many things differ at once.

That's the situation here. RNA binders and FDA-approved drugs differ for at least four reasons that have nothing to do with RNA:

**Approved drugs are a heavily filtered group.** They were selected over decades for oral absorption, safety, and stability — and, since 1997, actively screened against Lipinski's rule itself. Approved drugs have been *pruned to look a certain way*. Any unpruned collection of molecules will look different from them.

**The RNA binders come from a commercial screening library.** These collections are assembled by combinatorial chemistry to cover chemical space cheaply. They aren't designed to be drugs. Screening library molecules differ from approved drugs no matter what they bind.

**The experiment limits which molecules can even be tested.** ROBIN attaches molecules to a glass slide through specific chemical handles. A molecule without one of those handles was never in the experiment. So "RNA binder" here partly means "molecule that works with this particular technique."

**Sticky molecules are sticky at everything.** Flat, greasy, aromatic molecules bind lots of things nonspecifically. Remember that one molecule binding 21 of 27 targets. If your binder group is enriched in sticky molecules, it'll look flat and greasy whether or not RNA has anything to do with it.

Each of these is a **confounder** — something that differs between your groups alongside the thing you actually care about.

### What the newest papers showed

In late 2025 and 2026, two independent research groups published evidence that computer models trained on these comparisons are exploiting exactly this problem.

One group demonstrated that the **same model** scores 0.899 or 0.784 depending purely on which non-binder group you compare against. That's a huge swing from a choice that should be irrelevant.

The same group ran a devastating test: they randomly shuffled which RNA went with which molecule, so the model's information about the target was pure nonsense. **The model's performance changed by 0.2%.** It had never been using the RNA at all. It was just looking at the molecules.

This is called **shortcut learning** — getting the right answer using an irrelevant clue instead of real understanding.

### Why this leaves your question open

Here's the logical core:

> **A property rule and a property shortcut are the same thing viewed from two angles.**

If a rule can separate RNA binders from approved drugs using only molecular properties, that's *either* real chemistry *or* a description of how the two groups were assembled differently.

The published work proved that **models** suffer from this. **Nobody has gone back and asked whether the property rules themselves survive the same test.**

That's your project.

And notice the shape of it: **both possible answers are worth publishing.** If the rules mostly collapse under a fair comparison, that's an important warning the field needs. If they hold up, that's the first independent confirmation using public data anyone can check.

### The honest counter-argument

Don't go in assuming the rules are fake. One of those same 2025 papers independently confirmed that **some** differences are real and have solid physical explanations. RNA's backbone is negatively charged everywhere, so an RNA binder essentially cannot carry a net negative charge. That's basic electrostatics, not an artifact. Stacking against bases plausibly explains some of the extra aromatic rings too.

**The defensible position is: the differences are real but smaller than advertised, and they've been mistaken for predictive power nobody has demonstrated.** Your job is to measure how much survives — not to tear anything down.

---

## 5. Other unsolved problems in this field

You're not working on these. They're here so you know the neighborhood and don't accidentally wander into one.

| Problem | How sure are we it's unsolved? |
|---|---|
| **There's barely any structural data.** Fewer than 50 high-quality structures of RNA with a small molecule bound exist. For proteins there are hundreds of thousands. | Certain. Hasn't improved since 2022. |
| **No RNA drug was ever found using these rules.** Risdiplam and every other clinical candidate came from screening experiments, not property filters. | Certain. |
| **Different lab techniques give different answers.** One study tested the same 804 molecules against the same RNA two different ways: 15 hits one way, 27 the other, only 9 overlapping. | Certain, and documented by the field itself. |
| **Molecules stick to RNA nonspecifically.** Ordinary drug-like molecules bind common RNA shapes just through charge and H-bonding. No property rule addresses selectivity at all. | Certain. |
| **Do rules differ between RNA shapes?** Nobody knows — there aren't enough known molecules per shape to check. | Open, barely studied. |
| **Computer docking doesn't work well on RNA.** The best programs predict the correct binding pose about half the time. One well-known AI model scored no better than random on this exact dataset. | Certain, with hard numbers. |
| **There's no standard benchmark.** Protein drug discovery has agreed-upon test sets. RNA has nothing equivalent. | Certain. |

---

## 6. What data you can actually download

### The ones you need

| Dataset | What it is | Size | Free? |
|---|---|---|---|
| **ROBIN** | Your main dataset. 24,572 molecules × 36 targets, with 2,003 RNA binders. On GitHub. | 3.5 MB CSV | Yes, CC BY 4.0 |
| **R-BIND 2.0** | The 153 curated molecules. Only exists as spreadsheets attached to the paper. | Small | Yes |
| **HARIBOSS** | Structures of RNA with molecules bound. | 531 compounds | Yes, CC0 |
| **ChEMBL** | Huge database of molecules and their activity against protein targets. Your comparison set. | Large | Yes |
| **PubChem** | For checking whether a molecule is generally sticky across many experiments. | Huge | Yes, public domain |

### Traps in this data — read before you download

**The ChEMBL RNA trap.** ChEMBL looks like it has ~66,000 activity measurements against RNA. But about **64,700 of those are against one single target** (a microRNA called miR-21). Everything else combined is about 1,461 measurements. Never describe ChEMBL as having lots of diverse RNA data.

**The structure database trap.** If you ask the protein structure database how many RNA structures have "a molecule" bound, it counts magnesium ions, sodium ions, and antifreeze left over from the experiment. It overcounts real drug-like molecules by roughly 3.5×.

**The units trap.** ROBIN's hit rate table lists values like `0.53` with no units label. That's **0.53 percent**, not 53%. If you read it as a fraction you'd conclude half the library binds that target, which is absurd for a screen. This kind of thing is why data cleaning matters.

### Things that look useful but aren't available

Don't build any plan that depends on these: **Inforna** (not public, owned by a company), **RNAdecoyDB** (announced in a 2026 paper, no download exists), **NALDB** and **RNALID** (websites dead), **PDBbind+** (login required).

---

## 7. What NOT to do

Every item here is either already published or known not to work. This list will save you more time than anything else in this document.

| Tempting idea | Why not |
|---|---|
| "Compare R-BIND properties to FDA drugs" | Done in 2017, redone in 2022, redone again in 2023. Nothing left to find. |
| "Train a model to tell RNA binders from protein binders" | Done in 2023 — and then shown in 2026 to be mostly a shortcut. You'd be recreating a known artifact. |
| "Invent my own rule from R-BIND" | A company already tried with a private dataset over 1,000× larger and still couldn't get it through peer review in 2.5 years. You won't beat that with 153 molecules. |
| "Dock molecules against RNA and report hits" | The software gets the right answer about half the time and the best AI model scores at random on this data. Unpublishable without lab work. |
| Anything needing new software, simulations, or wet lab | Multi-year work for a funded lab. Not a part-time undergraduate project. |

**The single biggest risk is not that this is too hard.** It's drifting into building a predictive model — which would put you in direct competition with well-funded companies using private data you can't access. Stay on the side of checking and auditing, where the data is public and the gap is real.

---

## 8. What to read, in order

You don't need to understand all of these right away. Read #1 early even if most of it goes over your head, then come back to it in two months — you'll be surprised how much more makes sense.

1. **Karroucha et al. 2025**, [arXiv:2512.15645](https://arxiv.org/abs/2512.15645) — free, open access. The best introduction to the whole field *and* to the shortcut problem. **Start here.**
2. **Morgan et al. 2017** ([PMC5752130](https://pmc.ncbi.nlm.nih.gov/articles/PMC5752130/)) — the original property comparison you're re-examining.
3. **Donlic et al. 2022** ([PMC9343015](https://pmc.ncbi.nlm.nih.gov/articles/PMC9343015/)) — R-BIND 2.0. Download the supporting information files.
4. **Yazdani et al. 2023** ([PMC9992102](https://pmc.ncbi.nlm.nih.gov/articles/PMC9992102/)) — the ROBIN paper. This is where your dataset comes from.
5. **Allen et al. 2024** ([bioRxiv](https://www.biorxiv.org/content/10.1101/2024.01.31.578268v1)) — the STaR rules you'll test.
6. **Mysinger et al. 2012**, *J Med Chem* 55, 6582 — not about RNA at all. This is where the matched-control technique you'll use was invented. Read it as a how-to.
7. **Wen et al. 2026**, *J Chem Inf Model* 66, 6403 — the shortcut learning paper. Behind a paywall; get it through the UCI library.
8. **Kelly et al. 2021**, *RNA* 27, 12 — on molecules sticking to RNA nonspecifically. A good reality check.

**One blog post is worth as much as any of these:** Pat Walters, ["Some Thoughts on Splitting Chemical Datasets"](http://practicalcheminformatics.blogspot.com/2024/11/some-thoughts-on-splitting-chemical.html). It explains the most common way computational chemists accidentally fool themselves.

---

## 9. Things I couldn't verify

Being honest about the limits of this document. Check these yourself before relying on them:

- The exact performance numbers in the Wen 2026 paper (paywalled). **Get this through UCI early** — it matters for how you frame your work.
- The claim that 97% of RNA binders pass Lipinski's rule comes from a **company blog post**, not the actual paper.
- The R-BIND molecule count conflict (153 vs 164 vs 175).
- Several publisher websites block automated access, so some details above come from abstracts and databases rather than full papers.
