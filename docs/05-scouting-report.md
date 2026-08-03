# Scouting Report

> ⚠️ **This is exploratory, not a result.**
>
> This was a rapid feasibility pass, run in about an hour to establish whether the project merits the time it would require. **It has not been through the curation, controls, or statistics the real analysis requires.** Nothing here is publication-grade and nothing here should be cited.
>
> Treat every number as a **hypothesis to test**, not an answer to reproduce. Section 6 lists exactly what's missing.

**Run date:** 30 July 2026 · **Data:** ROBIN (downloaded 30 July 2026, checksums in [`../data/raw/PROVENANCE.md`](../data/raw/PROVENANCE.md)) · **Code:** [`../scouting/`](../scouting/)

---

## 1. The question this was meant to answer

Is there enough signal here to justify the project — and does the central claim survive a fair comparison group?

**Short answer: yes, the project is viable, and the central finding looks real.** Most of the difference reported in the literature appears to come from the choice of comparison group rather than from RNA.

---

## 2. Sanity checks — all passed

| Check | Result |
|---|---|
| Reproduced the published binder count | **2,003** — exact match |
| RNA vs DNA targets identified | 27 RNA, 9 DNA (all 36 columns matched) |
| Unparseable structures | 2 of 24,572 (0.01%) |
| Duplicate InChIKeys, before standardization | 78 (0.32%) |
| Multi-fragment entries (salts, mixtures) | 400 (1.63%) |

The dataset is clean by the standards of this field. The 400 multi-fragment entries are the main curation job.

**Group sizes used below:**
- RNA binders: **2,002** (one lost to an unparseable structure)
- Screened non-binders: **22,383** (bound no RNA *and* no DNA)
- DNA-only binders: 185 (excluded from both groups)
- FDA reference: **2,501** approved small molecules from ChEMBL, filtered to MW 100–900

---

## 3. The main finding — effects collapse under a fair control

The same 2,002 binders, compared two ways. **Cliff's delta** is an effect size running −1 to +1; by convention, below 0.147 is "negligible."

| Descriptor | vs FDA drugs | vs screened non-binders | 95% CI (fair) | Shrinkage |
|---|---|---|---|---|
| **Aromatic rings** | **+0.438** medium | +0.072 negligible | [+0.045, +0.099] | **84%** |
| **Oxygen count** | **−0.406** medium | −0.161 small | [−0.191, −0.138] | 60% |
| **Nitrogen count** | **+0.368** medium | **−0.047 — sign flips** | [−0.077, −0.015] | **87%** |
| **Stereocenters** | −0.327 small | −0.131 negligible | [−0.155, −0.105] | 60% |
| **Fraction sp³** | −0.311 small | −0.110 negligible | [−0.141, −0.077] | 65% |
| Ring count | +0.192 small | −0.015 negligible | [−0.044, +0.019] | 92% |
| cLogP | +0.182 small | +0.135 negligible | [+0.106, +0.163] | 26% |
| TPSA | −0.127 negligible | −0.131 negligible | [−0.164, −0.101] | −3% |
| Heteroatoms | −0.105 negligible | −0.108 negligible | [−0.141, −0.078] | −3% |
| Relative PSA | −0.104 negligible | −0.127 negligible | [−0.162, −0.095] | −22% |
| Molecular weight | −0.092 negligible | −0.024 negligible | [−0.056, +0.008] | 74% |
| Rotatable bonds | −0.043 negligible | +0.018 negligible | [−0.017, +0.046] | 60% |
| H-bond donors | −0.035 negligible | −0.004 negligible | [−0.032, +0.022] | 90% |
| H-bond acceptors | +0.027 negligible | −0.096 negligible | [−0.126, −0.065] | — |
| Formal charge | −0.017 negligible | +0.005 negligible | [+0.001, +0.009] | 72% |
| Molar refractivity | −0.017 negligible | +0.003 negligible | [−0.027, +0.037] | 81% |

### Summary

| | vs FDA drugs | vs screened non-binders |
|---|---|---|
| Mean absolute effect | **0.174** | **0.074** |
| Descriptors with non-negligible effect | **7 of 16** | **1 of 16** |
| Median shrinkage | — | **63%** |

### Three things worth noticing

**The published measurements replicate.** Against FDA drugs, every direction matches the literature — flatter, more aromatic, greasier, fewer stereocenters, fewer oxygens. Morgan 2017 and R-BIND 2.0 measured something real. This project is not claiming they made an arithmetic error.

**Nitrogen count reverses sign.** It's the strongest single piece of evidence for the comparison-group hypothesis. Against FDA drugs, binders look markedly nitrogen-rich (+0.368). Against molecules from the same screening library, they're very slightly nitrogen-*poor* (−0.047). That finding appears to be entirely about approved drugs, not about RNA.

**Four descriptors don't shrink at all** — TPSA, heteroatom count, relative PSA, and to a lesser extent cLogP. Their effects are small in both comparisons but stable. **These are the best candidates for a real, if modest, RNA-binding signal.** They deserve the most attention in the careful analysis.

---

## 4. The STaR rules — a genuine surprise

Applying the published 2-of-4 filter (cLogP ≥ 1.5, molar refractivity ≥ 130, aromatic rings ≥ 4, relative PSA ≤ 0.30):

| Group | Pass rate |
|---|---|
| RNA binders | 28.4% |
| FDA-approved drugs | 30.4% |
| Screened non-binders | 19.9% |

| Enrichment against | Value |
|---|---|
| FDA-approved drugs | **0.93×** — *worse than random* |
| Screened non-binders | **1.42×**, 95% CI **[1.32, 1.53]** |

The rules genuinely beat random against a fair control, and the interval excludes 1.0. But 1.42× is modest, and it lines up well with the ~1.31× the rule's own authors reported on this dataset.

Against approved drugs the rules are useless, because roughly a third of ordinary drugs pass anyway.

**How this squares with Section 3:** individually the four descriptors are negligible against a fair control, but combining four weak signals produces a small real enrichment. That's not a contradiction — it's what a composite filter is for. The honest reading is *"the rules work, weakly, and only against the right baseline."*

---

## 5. Two findings that should change the plan

### H2 (promiscuity) looks wrong — consider dropping it

The hypothesis was that "sticky" molecules binding many targets drive the apparent signal. Restricting to selective binders (1–2 RNA targets, n=1,614) **did not shrink the effects** — several grew slightly:

| Descriptor | All binders | Selective only |
|---|---|---|
| Aromatic rings | +0.072 | +0.085 |
| Fraction sp³ | −0.110 | −0.125 |
| cLogP | +0.135 | +0.128 |
| TPSA | −0.131 | −0.106 |

Only 86 molecules bind more than 5 targets, which is too few to move the aggregate anyway. **Worth knowing in July rather than February.** Either drop H2 or reframe it as a smaller robustness check.

### H4 (structure classes) is very much alive — and is an opportunity

I expected this to fail for lack of data, the way it failed for R-BIND. It doesn't:

| RNA structure class | Targets | Binders |
|---|---|---|
| Hairpin | 14 | 1,068 |
| G-quadruplex | 6 | 748 |
| Pseudoknot | 3 | 444 |
| Triple helix | 2 | 277 |
| Three-way junction | 2 | 228 |

R-BIND couldn't analyze triple helices or riboswitches at all — fewer than 5 molecules each. **ROBIN has hundreds in every class.** Asking whether property rules differ by RNA shape is genuinely answerable here, and nobody has done it. This may be the most distinctive part of the project.

⚠️ Caveat: these classes come from ROBIN's own annotation and use a different taxonomy than R-BIND (hairpin/pseudoknot/three-way junction vs bulge/internal loop/stem loop). Reconciling them is real work.

---

## 6. What's missing — read before trusting anything above

| Gap | Why it matters |
|---|---|
| **No property-matched decoys** | Only the naive (FDA) and fair (screened non-binder) controls were built. The hardest control — decoys matched on size, logP and H-bonding — is the actual test. **Effects could shrink further.** |
| **No standardization at all** | No salt stripping, no tautomer canonicalization, no charge normalization. Those 400 multi-fragment molecules are still in there, inflating MW and heteroatom counts. |
| **Relative PSA is a proxy** | I used TPSA ÷ Labute surface area. STaR uses a different total-surface-area definition. This is the likely reason my pass rate reads 28.4% where they published 34%. |
| **No multiple-testing correction** | Sixteen descriptors tested; roughly one "significant" result is expected by chance. |
| **Coarse bootstraps** | 200 resamples with subsampling for the descriptor CIs. Fine for scouting, not for publication. |
| **FDA set is not theirs** | 2,501 approved small molecules from a ChEMBL snapshot, not the reference library the original papers used. |
| **Cliff's delta thresholds are conventions** | The 0.147 / 0.33 / 0.474 cutoffs are a rule of thumb, not a law of nature. |
| **Single analyst, single run** | Nothing here has been independently checked. |

---

## 7. What this means for the project

**Do it.** The signal is there, the data supports it, and the central result is specific enough to be interesting and checkable.

The story is also better than a straight debunk:

> The published measurements replicate and their directions are right. But most of the apparent magnitude comes from comparing against approved drugs rather than against molecules from the same screen. What survives a fair comparison is small — and for a few descriptors, not zero.

**Suggested adjustments to the plan:**

1. **Promote the structure-class analysis (Step 8).** It was the most likely step to fail. It's now one of the most promising, and it's unclaimed.
2. **Demote or drop H2 (promiscuity).** The scouting evidence points against it.
3. **Focus the careful analysis on the four stable descriptors** — TPSA, heteroatoms, relative PSA, cLogP. Those are where a real effect most likely lives.
4. **Get the relative-PSA definition exactly right.** My proxy is the largest single source of disagreement with the published STaR numbers, and pinning it down is a genuine methods contribution.
5. **Build the matched decoys properly.** That remains the core of the project and it isn't done here.

---

## 8. A warning about this document

Knowing roughly where the answer lies creates **confirmation bias** — a standing temptation to build a pipeline that reproduces these numbers and stop once it does.

Guard against it deliberately:

- The **replication gate (Step 3)** is evaluated against the *published* numbers, not against the figures below.
- Where the definitive analysis disagrees with this report, **the definitive analysis is more likely to be right** — it will have standardization, matched controls, and proper statistics, none of which this has.
- Expectations are recorded *before* each analysis is run, so that prediction can be distinguished from rationalization afterwards.
- Everything listed in Section 6 is unexamined, and should be treated as unknown rather than as satisfactory.

**Nothing in this document enters the manuscript without independent re-derivation.**
