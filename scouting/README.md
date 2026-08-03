# Scouting code — exploratory, not the project

> ⚠️ **This is not your analysis pipeline. Do not build on it.**

This folder holds the throwaway code behind [`../docs/05-scouting-report.md`](../docs/05-scouting-report.md), written with AI assistance in about an hour to check whether the project is worth ten months.

It's here for one reason: **the report makes claims, and you should be able to see where they came from.** Hiding it would be worse than including it.

## What's here

| File | What it does |
|---|---|
| `01_load_and_descriptors.py` | Loads ROBIN, splits RNA from DNA targets, checks data quality, computes 16 descriptors |
| `02_fair_comparison.py` | Compares binders against screened non-binders; tests the STaR rules; checks promiscuity |
| `degradation.csv` | Effect sizes under both control groups |
| `fair_effects.csv` | Effect sizes and confidence intervals for the fair comparison |

Written for the scratchpad, so paths point at temporary files. It will not run as-is.

## Why you shouldn't copy it

It deliberately skips almost everything the real pipeline needs:

- **No standardization.** No salt stripping, no tautomer canonicalization, no charge normalization. 400 multi-fragment molecules go straight through.
- **No deduplication.** 78 duplicate InChIKeys are counted but never removed.
- **No matched decoys.** Only the naive and fair controls. The hard one isn't built.
- **No multiple-testing correction.**
- **Coarse bootstraps** — 200 resamples with subsampling.
- **An approximated descriptor.** Relative PSA uses TPSA ÷ Labute surface area, which is not STaR's definition.
- **No provenance for the FDA set.** Pulled live from ChEMBL with no version recorded.

Every one of those is something Modules 3 through 8 teach you to do properly. Copying this code would skip the parts that make the result defensible — and would leave you unable to answer the first question any reviewer asks.

## The right way to use this

Read it the way you'd read someone else's methods section: **look for what's wrong with it.**

That's Module 3's proof-of-skill exercise, and it's the single most important habit in this course. Three real bugs are listed above. There are more.

When you build the real pipeline, build it from the plan — not from here.
