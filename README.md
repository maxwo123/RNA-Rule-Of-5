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

## Where to start

Read these in order:

1. **[`docs/00-research-brief.md`](docs/00-research-brief.md)** — the background. What RNA drugs are, what the rules claim, and why the question is still open.
2. **[`docs/01-project-plan.md`](docs/01-project-plan.md)** — the plan, in ten steps.
3. **[`docs/05-scouting-report.md`](docs/05-scouting-report.md)** — a rapid feasibility analysis checking whether the project is viable. **It is not a result** — the warnings at the top explain why.
4. **[`docs/06-progress-report.md`](docs/06-progress-report.md)** — current status and findings so far, in narrative form.

[`docs/04-glossary.md`](docs/04-glossary.md) defines every technical term used across these documents.

[`docs/02-curriculum.md`](docs/02-curriculum.md) is the accompanying self-study plan — eleven modules covering the skills the project requires, built around a distinction between what has to be learned first-hand and what can reasonably be delegated.

---

## What's in here

| Folder or file | Contents |
|---|---|
| `docs/` | Background, plan, curriculum, glossary, scouting report, progress report |
| [`SKILLS.md`](SKILLS.md) | Skills checklist — 41 entries, each requiring evidence before it is marked complete |
| `notion/` | Spreadsheets for import into Notion |
| `scouting/` | Throwaway exploratory code behind the scouting report. **Not the project pipeline.** |
| `data/raw/` | Downloaded data. **Never edited by hand.** |
| `data/processed/` | Cleaned data, produced only by code |
| `src/` | Reusable pipeline code. **Empty so far** — the curation pipeline is the next step |
| `notebooks/` | Analyses, written as documents mixing code and explanation |
| `figures/` | Generated graphs. Never edited by hand. |

---

## Status

🟡 **Early stage.** Data acquisition complete; curation pipeline not yet built.

Completed so far: the published count of 2,003 RNA-binding compounds in the ROBIN dataset has been independently reproduced, and the long-standing ambiguity in the R-BIND compound count has been resolved at 153. Details in [`docs/06-progress-report.md`](docs/06-progress-report.md).

---

## Running this project

Once Python is available:

```bash
git clone https://github.com/maxwo123/RNA-Rule-Of-5.git
cd RNA-Rule-Of-5
uv sync
```

**Then fetch the data.** No dataset is stored in this repository — raw data is excluded from version control, and the publisher files cannot be redistributed. [`data/raw/PROVENANCE.md`](data/raw/PROVENANCE.md) lists every input file with its source, a download command where one exists, and a SHA-256 checksum to verify against. The ROBIN files download in one command; the four supporting-information files must be fetched from their DOIs.

```bash
uv run jupyter lab
```

The standard this repository holds itself to is that a stranger could follow exactly these steps and reproduce every figure. A figure that cannot be regenerated from a fresh kernel is a bug.

---

## License

Code is MIT licensed. Documentation and data are CC BY 4.0. Third-party datasets retain their original licenses — see section 6 of the research brief for the provenance of each.
