# Where the Data Came From

Every file in this folder needs a row in the table below **before** you use it for anything.

**Rule:** this folder is read-only. Never edit these files by hand. Every change happens in code, in `src/`.

To get a file's checksum (a fingerprint proving it hasn't changed since you downloaded it):

```bash
shasum -a 256 filename.csv
```

| File | Where it came from | Downloaded | Checksum | License | Paper to cite |
|---|---|---|---|---|---|
| *(example — delete this row once you have real data)* `robin_hits.csv` | https://github.com/ky66/ROBIN | 2026-08-?? | `…` | CC BY 4.0 | Yazdani et al., *Angew Chem Int Ed* 2023 |

---

## What you'll be downloading

Full details, including the traps in each dataset, are in section 6 of [`../../docs/00-research-brief.md`](../../docs/00-research-brief.md).

**The essential ones:**

- **ROBIN** — your main dataset. 24,572 molecules tested against 36 targets. [github.com/ky66/ROBIN](https://github.com/ky66/ROBIN)
- **R-BIND 2.0** — the ~153 curated RNA-binding molecules. Only exists as spreadsheets attached to the published paper.
- **HARIBOSS** — structures of RNA with molecules bound. [hariboss.pasteur.cloud](https://hariboss.pasteur.cloud/)
- **ChEMBL** — protein-binding molecules, for comparison.
- **A set of FDA-approved drugs** — needed to reproduce the original published analysis.

---

## Things to watch out for

Write down anything surprising you find here as you go. Starting with what's already known:

**The R-BIND count is unclear.** The paper says 153 molecules, the spreadsheet has 164 rows, and another source claims 175. **Figure out the real answer and write it here** — this goes into your methods section.

**ChEMBL's RNA data is misleading.** It looks like there are ~66,000 measurements against RNA targets. About 64,700 of those are against a single target. Everything else combined is around 1,461.

**Structure databases overcount.** If you ask how many RNA structures have "a molecule" bound, the answer includes magnesium ions and antifreeze left over from the experiment. It overcounts real drug-like molecules by roughly 3.5×.

**ROBIN's hit rates have no units label.** A value of `0.53` means **0.53 percent**, not 53%. Reading it wrong would tell you half the library binds that target, which is impossible for a screen.

**The R-BIND website is dead.** `rbind.chem.duke.edu` no longer exists. The supporting information files attached to the paper are the only source.

**RNA structure files often come stripped.** Some databases remove everything that isn't RNA — including the bound molecule you actually wanted. You may need to get it from the original entry.
