# The Plan

*What you're going to do, in order. Read [`00-research-brief.md`](00-research-brief.md) first if you haven't.*

**Working title:** *Do the "rules" for RNA-binding molecules hold up when you use a fair comparison group?*

**Timeline:** August 2026 → June 2027, part-time
**Goal:** a preprint, a cleaned-up public dataset anyone can reuse, and code that runs

---

## 1. The question, in one sentence

> **When you compare RNA binders against non-binders that were chosen fairly, how much of the reported difference between them is still there?**

That's it. Everything below is a way of answering that carefully.

---

## 2. What you're testing

These are written so they can turn out to be **wrong**. That's the point — if you can't picture the result that would prove you wrong, you haven't asked a real question.

| | The idea | You'd be wrong if… |
|---|---|---|
| **H1** | The differences between RNA binders and non-binders get much smaller when you use a fair comparison group instead of FDA-approved drugs. | The differences stay about the same size no matter which comparison group you use. |
| **H2** | A lot of what looks like "RNA-binding character" is really just "this molecule is sticky and binds everything." | Removing the sticky molecules doesn't change the picture at all. |
| **H3** | The STaR rules barely beat random guessing on public data, and you can't be confident they beat it at all. | The rules reliably do much better than random, with the uncertainty range clearly excluding "no better than random." |
| **H4** | Whatever signal survives isn't the same across different RNA shapes or different lab techniques. | The pattern looks consistent no matter how you slice the data. |

**Read the framing carefully.** You are not trying to prove these rules wrong. Every one of these could come out the other way, and that would be a *better* paper — the first independent confirmation using data anyone can check.

Both outcomes are publishable. That's what makes this a good question rather than a risky one.

---

## 3. Why this project fits you

| What you need | Do you have it? |
|---|---|
| Data that's free and public | ✅ Everything, and it's small |
| Runs on a laptop | ✅ No graphics card, no simulations, no supercomputer |
| Doesn't need prior computational experience | ✅ You'll learn what you need as you go |
| Can't get scooped by a big lab | ✅ It's an audit of public data — a company with private data can't beat you to it |
| Works out either way | ✅ See above |
| Small enough to finish | ✅ Fixed datasets, fixed list of properties, fixed comparisons |

**One thing to guard against.** The most likely way this project goes wrong is drifting into building a prediction model. That would put you up against funded companies with private data. If you ever find yourself training a neural network, stop and reread this section.

Write it on a sticky note: **I am checking other people's work, not building a model.**

---

## 4. The work, step by step

Each step lines up with a module in [`02-curriculum.md`](02-curriculum.md). You learn the skill *by doing the step* — there's no separate practice phase.

### Step 0 — Get set up
**Module 1 · about 2 weeks**

Install Python, set up the folders, learn enough git to save your work.

You'll create a folder structure where `data/raw` is never edited by hand, and every change happens in code. And you'll keep a file recording where every dataset came from — the link, the date you downloaded it, and its license.

**Done when:** someone else could download your project and run it.

---

### Step 1 — Get the data
**Module 2 · about 1 week**

Download ROBIN, the R-BIND spreadsheets, some structural data, and a set of protein-binding molecules to compare against.

**Also in this step:** figure out how many molecules are actually in R-BIND. The paper says 153, the spreadsheet has 164 rows, another source says 175. Nobody has sorted this out publicly. Whatever you find goes into your paper.

---

### Step 2 — Clean the data
**Module 3 · about 3 weeks · the most important step in the project**

Write one script that takes the raw files and produces a clean dataset, with no manual steps.

Cleaning means: reading every structure, removing the salt parts that aren't really the drug, making sure the same molecule written two different ways gets counted once, and throwing out anything unusable — while **counting and recording every molecule you drop and why**.

**Done when:** your log shows you lost molecules at several stages and you can explain every single loss.

If the log says "3,412 in, 3,412 out," something is wrong. Real data is never that clean.

> **Why this matters more than it sounds.** If your RNA binders get their salts stripped and your comparison molecules don't, you'll "discover" a difference that you created yourself. That's exactly the kind of mistake this whole project is about. Don't make it.

---

### Step 3 — Reproduce a known result 🚩
**Module 4 · about 2 weeks · STOP AND CHECK HERE**

**Before doing anything new, get an answer somebody already published.**

Recalculate the original R-BIND versus FDA-drugs comparison and check that you find what they found: RNA binders flatter, more aromatic, greasier, fewer stereocenters — and molecular weight and TPSA *not* significantly different.

**Why this checkpoint exists:** if you can't reproduce a known answer, then any new answer you produce afterwards means nothing. You'd have no way to tell a discovery from a bug.

It's also the most valuable thing a self-taught beginner can have — a right answer to check yourself against.

**Done when:** you have a table comparing your numbers to the published numbers, and you can explain any differences.

---

### Step 4 — Build a fair comparison group
**Module 5 · about 3 weeks · the core technique**

This is the new part.

For each RNA binder, find non-binder molecules that are similar in the basic ways — same rough size, same greasiness, same number of H-bond donors and acceptors — but structurally different molecules. That way, any difference you find afterwards *can't* be explained by size or greasiness, because you matched on those.

You'll build **three** comparison groups so this is a controlled experiment rather than a single number:

1. **The naive one** — FDA-approved drugs. What the original paper used.
2. **The fair one** — molecules from the *same experiment* that were tested and didn't bind. Same library, same technique, same everything. These are already sitting in your ROBIN file: 24,572 tested minus 2,003 binders leaves 22,569.
3. **The matched one** — molecules deliberately chosen to match the binders on basic properties.

**Done when:** you have a figure showing all four groups' properties, where groups 1 and 3 look obviously different from each other.

---

### Step 5 — The main result 🎯
**Module 6 · about 3 weeks**

Run the same comparison against all three groups, and see how the differences change.

For each property you'll report **how big** the difference is (not just whether it's statistically detectable) along with a range showing how certain you are. You'll also correct for the fact that testing 20 properties at once gives you about one false alarm by chance.

**This table is the paper.** Everything before it is setup and everything after is double-checking.

---

### Step 6 — Deal with the sticky molecules
**Module 7 · about 3 weeks**

Some molecules bind lots of unrelated things. One binds 21 of 27 targets in your dataset. Those aren't recognizing RNA — they're just sticky.

You'll count how many targets each molecule binds, check whether it shows up as active all over other public experiments, and then rerun the main comparison using only the picky molecules.

**The question:** is "looks like an RNA binder" partly just "looks sticky"? This is the most original piece of the project.

The nice part: the counting is one line of code. Your data file has one column per target, so you just add up the columns.

---

### Step 7 — Test the STaR rules properly
**Module 8 · about 3 weeks**

Take the published 2-of-4 rule, apply it to public data, and measure how much better than random it does — with an honest uncertainty range.

Compare it against simple baselines: random guessing, Lipinski's rule, and a basic prediction model.

**What to expect:** something close to the ~1.3× the rule's own authors reported. Your contribution is saying how *certain* that number is, which nobody has done.

---

### Step 8 — Check whether the answer changes by category
**Module 9 · about 2 weeks**

Redo the key comparison separately for different RNA shapes (hairpins, G-quadruplexes, and so on) and different lab techniques.

⚠️ **Count how many molecules are in each category before you analyze anything.** The R-BIND authors couldn't analyze certain RNA shapes at all because they had fewer than 5 molecules each. If your categories are too small, **say so and stop** — "the public data isn't good enough to answer this" is a legitimate and useful finding. Forcing an analysis on 4 data points is not.

---

### Step 9 — Write it up and share it
**Modules 10–11 · about 6 weeks**

Post your cleaned dataset publicly so it gets a permanent ID and other people can use it. Tag a version of your code. Write the paper. Post it as a preprint. Email it to a professor at UCI.

Structure of the write-up: the question → where the data came from → how you cleaned it and what you lost → what you did → how you know it's not a mistake → the result with its uncertainty → what your study can't tell you.

---

## 5. Milestones

| When | What | How you know it happened |
|---|---|---|
| Mid-Aug 2026 | Setup working | Someone else can run your project |
| End Aug 2026 | Data downloaded and documented | Your provenance file is complete |
| Mid-Sep 2026 | Cleaning script works | The script plus its log |
| End Sep 2026 | 🚩 **Reproduced a published result** | Your numbers next to theirs |
| Nov 2026 | Fair comparison groups built | The four-group figure |
| Dec 2026 | 🎯 **Main result** | The comparison table |
| Feb 2027 | Sticky-molecule analysis done | Picky vs. sticky comparison |
| Mar 2027 | Rule testing done | Enrichment table with uncertainty |
| Apr 2027 | Full draft written | ~4 pages with 3 figures |
| Jun 2027 | Preprint posted | A public link |

---

## 6. What could go wrong

| Risk | How likely | What to do |
|---|---|---|
| **Drifting into building a model** | High | The sticky note. Reread section 3. |
| Your numbers don't match the published ones | Medium | Expected, and fine. Different software versions shift things. Document the difference — that becomes part of your contribution. |
| Categories too small in Step 8 | High | Plan from the start to report "there isn't enough data" as your finding. Don't force it. |
| Someone publishes this first | Low | It's been open since December 2025 and nobody's taken it. Even if they did, your sticky-molecule angle is separate. |
| A key paper is paywalled | Certain | Get UCI library access in week one, not month six. |
| Losing motivation over 10 months | Real | The milestones are spaced about six weeks apart and each one produces something visible. Ship something every month. |

---

## 7. Rules to work by

These are the habits that separate work that holds up from work that doesn't.

1. **Never edit `data/raw/` by hand.** Every change happens in code.
2. **Restart your notebook and run it top to bottom before saving.** If you ran cells out of order, your results might not be real.
3. **Count every molecule you throw away, and why.** Those counts go in the paper.
4. **Always report how big a difference is, not just whether it's "significant."** A p-value alone isn't a finding.
5. **Never split data randomly** when a better method exists — and report all the ways you tried.
6. **Report results that don't work out.** "The difference disappeared once we controlled properly" is the most likely outcome here, and it's the whole point.
7. **List your study's weaknesses yourself**, before anyone else does.
8. **If you can't explain a number to a chemist in two minutes, you don't understand it yet.**
