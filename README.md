# RNA-Rule-Of-5

**Do the "rules" for RNA-binding drug molecules actually hold up — or do they only look right because they were compared against the wrong control group?**

A computational pharmaceutical sciences project by Max Wo, UC Irvine.

---

## What this is about

Almost every drug in clinical use binds a **protein**. But only about 1.5% of the human genome codes for protein, while most of it is transcribed into **RNA**. Drugs that target RNA would unlock a large number of new treatments, and in 2020 the FDA approved the first one, so the approach works.

A well-known guideline called **Lipinski's Rule of Five** tells chemists roughly what a molecule needs to look like to work as an oral drug. It was built entirely from drugs that bind proteins. Since RNA is chemically very different, the field has spent a decade trying to establish the equivalent rule for RNA.

Two groups have published answers. Both have the same problem: to show that RNA-binding molecules are "different," they compared them against **FDA-approved drugs** — a group that differs from RNA binders for many reasons unrelated to RNA. It is the equivalent of running an experiment where the control samples came from a different batch, prepared a different way, by a different person.

Recently, two independent research groups showed that computer models trained on this comparison were exploiting those irrelevant differences rather than learning anything about RNA. **Nobody has gone back to check whether the property rules themselves survive a fair comparison.**

**That is what this project does.** It works out either way: if the rules largely fall apart, that is a warning the field needs. If they hold up, it is the first independent confirmation using data anyone can check.

---

## The answer, in short

On the largest public dataset available, the differences do not survive.

Against approved drugs, 7 of 14 properties separate RNA binders from the control group. Against compounds screened in the same experiment and matched on physicochemical properties, **none of them do**. Most of that collapse — 69% of it — happens before any matching, simply by comparing against compounds from the same screen. The reported chemical distinctiveness of RNA binders is, on this evidence, largely an artifact of comparing two unrelated compound libraries.

The pipeline reproduces the published comparison first, as a precondition for interpreting anything new: 15 of 16 descriptors match the published direction and significance verdict, with recomputed means within a median 0.9% of the published values. The original measurements were sound. What is in question is what they were compared against.

**The same thing happens when the rule is learned instead of written.** A gradient-boosted classifier separates RNA binders from approved drugs at AUROC 0.951 — comfortably above the 0.87 published for this dataset — and falls to 0.631 against property-matched decoys from the same screen. 99% of that collapse happens before any property matching, simply by comparing within one library. Two details are worth more than the headline: the published rules score 0.490–0.570 against approved drugs *where a model finds 0.951*, so they do not describe even the artifact; and molecular fingerprints hold a weak but real 0.629 under the fair control where the property panel reaches only 0.537. There is something in the structure that the properties do not capture — far too small to select compounds with, and too consistent to dismiss.

Three qualifications matter and are stated at length in the results:

- **One signal survives.** Oxygen count remains non-negligible under matched controls in three of five RNA structural classes. The effect is small.
- **The published claims concern R-BIND, and R-BIND cannot be tested this way.** 76% of its compounds fall outside the screening library's net-charge range entirely, so no matched control can be built for them. Those claims are neither confirmed nor refuted here — they are untestable by this method with this data.
- **The conclusion is about evidence, not about chemistry.** The defensible statement is that good evidence for an RNA-privileged chemical space does not currently exist, not that RNA binders are chemically unremarkable.

Full numbers in [`docs/08-results.md`](docs/08-results.md); how each was produced in [`docs/07-methods.md`](docs/07-methods.md).

---

## Where to start

For the findings, read **[`docs/09-informal-paper.pdf`](docs/09-informal-paper.pdf)** — the whole study in one document, built from the result files by `src/render_paper.sh`, so every number in it is regenerated rather than typed.

For the reasoning behind them, read in order:

1. **[`docs/00-research-brief.md`](docs/00-research-brief.md)** — the background. What RNA drugs are, what the rules claim, and why the question is still open.
2. **[`docs/01-project-plan.md`](docs/01-project-plan.md)** — the plan, in ten steps, with the predictions recorded before each step was run.
3. **[`docs/07-methods.md`](docs/07-methods.md)** — every data source, curation decision and statistical choice, each naming the script that implements it.
4. **[`docs/08-results.md`](docs/08-results.md)** — every result, each naming the file its numbers were read from.
5. **[`docs/10-ml-extension-plan.md`](docs/10-ml-extension-plan.md)** — the machine-learning extension: why fitting a classifier here is an audit rather than the model-building the plan warns against, and the design fixed before it was run.

Two documents are history rather than findings. **[`docs/05-scouting-report.md`](docs/05-scouting-report.md)** is a rapid feasibility analysis run before the pipeline existed; **it is not a result**, and the warnings at the top explain why. **[`docs/06-progress-report.md`](docs/06-progress-report.md)** narrates the project as of early August 2026 and has been overtaken by the two documents above.

[`docs/04-glossary.md`](docs/04-glossary.md) defines every technical term used across these documents.

[`docs/02-curriculum.md`](docs/02-curriculum.md) is the accompanying self-study plan — eleven modules covering the skills the project requires, built around a distinction between what has to be learned first-hand and what can reasonably be delegated.

---

## What's in here

| Folder or file | Contents |
|---|---|
| `docs/` | Background, plan, methods, results, the paper, curriculum, glossary |
| `src/` | The pipeline. Every result in the paper is produced by one of these scripts |
| `tests/` | Known-answer tests for the curation pipeline |
| [`SKILLS.md`](SKILLS.md) | Skills checklist — 41 entries, each requiring evidence before it is marked complete |
| `notion/` | Spreadsheets for import into Notion |
| `scouting/` | Throwaway exploratory code behind the scouting report. **Not the project pipeline.** |
| `notebooks/` | Early exploratory analyses. Superseded by `src/`; kept as a record |
| `data/raw/` | Downloaded data. **Never edited by hand.** |
| `data/processed/` | Result tables, produced only by code. The CSVs are committed so every claim can be opened without rerunning anything; the binaries they were built from are not |
| `figures/` | Generated graphs. Never edited by hand. |

---

## Status

🟢 **Analysis complete; write-up in progress.**

Steps 0 through 8 of the plan are done: curation pipeline, replication gate, matched controls, core comparison, promiscuity control, rule evaluation and stratified analysis. Step 9, the write-up, is under way — Methods and Results are drafted and the informal paper builds from them.

Steps 10 through 12, added 2026-08-17, repeat the comparison with the classifier **fitted** rather than asserted, closing a commitment Step 7 made and did not keep. The plan and its pre-registered design are in [`docs/10-ml-extension-plan.md`](docs/10-ml-extension-plan.md); the results are §3.6, and the paper carries them as §4.8. No model here is a predictor — none is tuned, none is released, and a high score is treated as an artifact to explain.

---

## Running this project

Once Python is available:

```bash
git clone https://github.com/maxwo123/RNA-Rule-Of-5.git
cd RNA-Rule-Of-5
uv sync
```

**Then fetch the data.** No dataset is stored in this repository — raw data is excluded from version control, and the publisher files cannot be redistributed. [`data/raw/PROVENANCE.md`](data/raw/PROVENANCE.md) lists every input file with its source, a download command where one exists, and a SHA-256 checksum to verify against. The ROBIN files download in one command; the four supporting-information files must be fetched from their DOIs.

**Then run the pipeline in this order.** Each script writes to `data/processed/` and prints what it wrote; later steps read the files earlier ones produce.

```bash
uv run python src/fetch_fda.py         # approved-drug reference set, with its ChEMBL release recorded
uv run python src/curate.py            # structure standardisation and deduplication
uv run python src/replication_gate.py  # reproduce the published comparison — a go/no-go check
uv run python src/matched_controls.py  # build the three comparison groups
uv run python src/core_comparison.py   # the main result
uv run python src/promiscuity.py       # robustness: is it just sticky compounds?
uv run python src/star_rules.py        # evaluate the published STaR rules
uv run python src/stratified.py        # by RNA structural class
uv run python src/rbind_matched.py     # the same design applied to R-BIND
uv run python src/coverage.py          # whether that design was viable at all
uv run python src/ml_dataset.py        # learning dataset: fingerprints, scaffolds
uv run python src/ml_models.py         # learned classifiers under the same controls
uv run python src/figures.py           # figures 1 and 2
uv run python src/ml_figures.py        # figure 3
./src/render_paper.sh                  # docs/09-informal-paper.html and .pdf
```

`src/ml_models.py` takes roughly half an hour; every other script runs in minutes.

`uv run pytest` runs the curation tests. `uv run jupyter lab` opens the exploratory notebooks, which are a record of earlier work and are not part of the pipeline.

The standard this repository holds itself to is that a stranger could follow exactly these steps and reproduce every figure. A figure that cannot be regenerated from scratch is a bug.

---

## License

Code is MIT licensed ([`LICENSE`](LICENSE)). Documentation, figures and result tables are CC BY 4.0 ([`LICENSE-docs`](LICENSE-docs)). Third-party datasets retain their original licenses — [`data/raw/PROVENANCE.md`](data/raw/PROVENANCE.md) records the provenance and license of each.
