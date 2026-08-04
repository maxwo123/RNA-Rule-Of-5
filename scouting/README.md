# Scouting code — exploratory, not the project

> ⚠️ **This is not the analysis pipeline. Nothing here should be built on.**

This folder holds the throwaway code behind [`../docs/05-scouting-report.md`](../docs/05-scouting-report.md), written in about an hour to check whether the project was worth committing to.

It is included for one reason: **the report makes claims, and the code behind them should be inspectable.** Omitting it would be worse than including it.

## Contents

| File | Purpose |
|---|---|
| `01_load_and_descriptors.py` | Loads ROBIN, splits RNA from DNA targets, checks data quality, computes 16 descriptors |
| `02_fair_comparison.py` | Compares binders against screened non-binders; tests the STaR rules; checks promiscuity |
| `degradation.csv` | Effect sizes under both control groups |
| `fair_effects.csv` | Effect sizes and confidence intervals for the fair comparison |

⚠️ **Neither CSV can be regenerated from the two scripts as committed.** `02_fair_comparison.py` writes `fair_effects.csv` to `data/processed/`, and the copy here was moved by hand. `degradation.csv` came from an intermediate step against the approved-drug control that was never saved to a file. Both numbers are reported in the scouting report, and neither has a reproducible path from this folder.

This is recorded rather than quietly fixed because it is the exact failure the main pipeline is designed to prevent: a result on disk with no code that produces it. The definitive analysis regenerates both from source.

## Why it should not be reused

It deliberately skips almost everything the real pipeline requires:

- **No standardization.** No salt stripping, no tautomer canonicalization, no charge normalization. 400 multi-fragment molecules pass straight through.
- **No deduplication.** 78 duplicate InChIKeys are counted but never removed.
- **No matched decoys.** Only the naive and fair controls were built. The hard one is missing.
- **No multiple-testing correction.**
- **Coarse bootstraps** — 200 resamples with subsampling.
- **An approximated descriptor.** Relative PSA uses TPSA ÷ Labute surface area, which is not the STaR definition.
- **No provenance for the FDA reference set.** Pulled live from ChEMBL with no version recorded.

Each of these is addressed properly in the main pipeline. Reusing this code would skip the steps that make a result defensible.

## How to read it

The useful way to read this folder is the way one reads someone else's methods section: **looking for what is wrong with it.**

Three real defects are listed above. There are others — including a hardcoded output path in each script, since both were originally written against a temporary directory.

The real pipeline is built from the project plan, not from here.
