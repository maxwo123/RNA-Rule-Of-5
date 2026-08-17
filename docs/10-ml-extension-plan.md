# The Machine-Learning Extension — Steps 10 and 11

**Added 2026-08-17.** Extends [`01-project-plan.md`](01-project-plan.md), which ends at Step 9. Nothing in that plan is retracted. This adds one hypothesis, two work packages and one falsification condition, and closes a commitment the original plan made and did not keep.

---

## 1. Why this is not the drift the plan warns against

The plan names its own principal risk twice, in the strongest terms it uses anywhere:

> **The principal risk is drift into building a predictive model.** That would mean competing against funded groups holding private data. The defensible position is auditing. — [`01-project-plan.md`](01-project-plan.md) §3, and again in the risk table: *"Drift into model-building | High | Re-read §3. The project is an audit."*

That warning is about **shipping a predictor** — entering a performance race that this project cannot win and that would not be interesting if it did. It is not a prohibition on fitting a model. The plan itself says so: Step 7 specifies that the STaR rules be evaluated

> against baselines of random selection, Lipinski's rule, QED, **and a simple model. Reported under random, scaffold and cluster splits.** — [`01-project-plan.md`](01-project-plan.md) §4, Step 7

The rules were evaluated against random selection and Lipinski. **The simple model was never built, and no split was ever reported.** Step 7 is therefore incomplete, and the missing piece is exactly the piece that answers the strongest objection to the project's central result. Steps 10 and 11 build it.

**The distinction that keeps this an audit.** A model here is an instrument, not a product, and three commitments hold it in that role:

1. **No model is tuned for performance.** Default hyperparameters, fixed in advance, never adjusted after seeing a score. A tuned model would measure the tuner.
2. **No model is released or recommended for use.** Nothing in this repository should be used to select compounds, and the write-up says so in those words.
3. **A high score is a finding to explain, not an achievement.** The instrument is pointed at the control group, not at the compounds. If it scores well against approved drugs and badly against matched decoys, the result is about the control group — which is the only thing this project has ever been about.

### The objection this answers

The result of Steps 5 and 7 is that published property rules do not separate RNA binders from property-matched decoys. There is one serious objection to it, and a reviewer will raise it:

> The rules are hand-written thresholds on four descriptors. Showing that a blunt instrument finds no signal does not show there is no signal. Maybe the separation is there and the rules were simply too crude to find it.

That objection cannot be answered with a better rule. It can only be answered by letting a model search the space of possible rules and reporting what the best one it can find achieves. **That is the whole content of Step 11.**

---

## 2. Hypothesis H5

Stated to be falsifiable, in the form the other four use.

| | Statement | Falsified if… |
|---|---|---|
| **H5** | A classifier trained on the same descriptors shows the same collapse the hand-written rules do: strong separation of RNA binders from approved drugs, near-chance separation from property-matched decoys drawn from the same screen. | A learned model separates binders from matched decoys well above chance under scaffold-grouped validation — in which case the published rules were the failure, not the evidence, and the descriptor panel was the wrong description of the molecules. |

**Both outcomes are publishable, and they say different things.**

| If H5 holds | If H5 is falsified |
|---|---|
| No function of these features separates binders from matched decoys. The collapse is a property of the evidence, not of the rule-writing. The published AUROC of 0.87 is then quantified as a control-group artifact rather than merely argued to be one. | There is RNA-binding chemistry in this data that bulk properties do not capture. The field's error was the *choice of description*, not the existence of the signal — a more useful finding than the negative one, and one that points somewhere specific. |

A third outcome is possible and should be named in advance, because it is the most likely one and the least tidy: **the two feature sets disagree.** Bulk properties collapse to chance while structural fingerprints retain a weak but real signal. That would mean the property rules are dead *and* the field's underlying intuition is not, and it is the outcome this plan expects.

> **Outcome, 2026-08-17.** The third one. Gradient boosting on the descriptor panel falls to AUROC 0.537 against matched decoys and 0.530 on the paired test; ECFP4 holds 0.629 and 0.625, with intervals excluding chance. H5 holds for properties and is falsified for structure. Full numbers in [`08-results.md` §3.6](08-results.md).
>
> One result was not anticipated by either branch and is now the section's sharpest finding: against approved drugs, where a model extracts AUROC 0.951, the published STaR rules reach 0.490–0.570 balanced accuracy. **The rules fail against the naive control too**, where the signal is enormous — so they are not a lossy summary of a real effect. They do not describe even the artifact.

---

## 3. Step 10 — The learning dataset

**~3 days · complete 2026-08-17 · [`src/ml_dataset.py`](../src/ml_dataset.py)**

No new curation. The compound sets, the standardisation ladder and the pre-specified matching scheme are imported directly from [`src/matched_controls.py`](../src/matched_controls.py), so the learning task is posed on exactly the population the statistics were run on. The approved-drug set is taken by identifier from `fda_descriptors.parquet` rather than rebuilt, so that the 140–706 Da window Step 3 applied is not silently dropped.

Three things are added that the stored comparison table does not carry: the ECFP4 fingerprint, the Bemis-Murcko scaffold, and the binder-to-decoy edges.

**Done when** the assembled dataset reproduces the Step 4 group sizes exactly — 1,985 binders, 22,287 screened non-binders, 2,164 approved drugs — and the fingerprint array is row-aligned with the compound table.

Reconciled ✅. One incidental finding worth recording: **490 approved drugs are also present in the ROBIN screening library, and 22 of those are RNA binders.** They are excluded from the naive negative set, since a compound cannot serve as its own control.

---

## 4. Step 11 — Learned classifiers under the three control groups

**~2 weeks · [`src/ml_models.py`](../src/ml_models.py)**

The same three control groups as Step 5, the same 14-descriptor panel, with AUROC in place of Cliff's delta. Two feature sets, two models, one grouped split.

**Done when** a table shows AUROC for every combination under all three control groups, and all four validity checks below have been run and reported whatever they say.

> **Decision record, fixed 2026-08-17, before the full evaluation was run.**
>
> **Control groups:** unchanged from Step 4 — naive (approved drugs), fair (same-screen non-binders), matched (property-matched, structurally dissimilar decoys).
>
> **Features:** the 14-descriptor `PANEL` used by [`core_comparison.py`](../src/core_comparison.py); ECFP4 (Morgan, radius 2, 2048 bits); and the two concatenated. ASA and relPSA stay out for the reason given in [`07-methods.md`](07-methods.md) — the surface-area convention is unresolved, and a model must not be handed a feature the analysis refused.
>
> **Models:** L2 logistic regression, and histogram gradient boosting. Both at library defaults with `class_weight='balanced'`. **No hyperparameter is tuned, at any point, for any reason.** Logistic regression is included because it *is* a rule — one weight per descriptor and one threshold — so its coefficients can be read against what the published rules assert.
>
> **Metric:** AUROC, with a stratified percentile bootstrap interval over 1,000 resamples. Average precision is reported alongside against prevalence, because the negative sets range from 2,142 to 22,287 compounds against 1,985 binders and accuracy would be meaningless.
>
> **Split:** five folds grouped on Bemis-Murcko scaffold, per the project's standing rule that *"splits are never random where a scaffold, cluster or temporal split is available"* (§7). A random split is run alongside **solely to measure how much it inflates**, and is never reported as a result.
>
> **The four ways this number could be a lie, and the control for each.** Fixed here so that none can be added or dropped after seeing the answer.
>
> | Failure | Control | Passing looks like |
> |---|---|---|
> | Memorising analogue series | Scaffold-grouped folds, random split reported beside them | The gap is stated, not hidden |
> | Learning the matching scheme | Paired metric: each held-out binder ranked against **its own five decoys only** | Reported whatever it says |
> | Fitting noise | Label scrambling, 20 runs per control group | Lands at 0.50 ± sampling error |
> | Reading class imbalance | Average precision against prevalence; accuracy never reported | AP interpreted relative to base rate |
>
> **Why the decoy pairing is not folded into the grouping.** It was tried first and it does not work: joining each decoy to its binder and each compound to its scaffold-mates merges **59% of the library into one connected block**, because shared decoys chain unrelated binders together, and nothing is left that can be held out. It is also the wrong instinct — a decoy was built to resemble its binder while carrying the opposite label, so seeing the binder in training makes the decoy *harder* to call, not easier. The pairing is handled by the paired metric instead, which needs no grouping because the comparison is within-set.
>
> **Honest note on what was known when.** A smoke test of the properties and ECFP4 feature sets was run on 2026-08-17 *before* this record was written, so the numbers in the results are not blind predictions and are not presented as such. What was fixed before that smoke test: the control groups, the metric, the split, the models, and all four validity checks in the table above. What changed after it: the combined feature set was added, and nothing else. The project's rule is that the reader is told what was known when, and this is that disclosure.

---

## 5. Step 12 — Integration into the write-up

**~1 week**

Steps 10 and 11 do not become a second paper. They become one Results subsection and one figure inside the existing one, placed immediately after the rule evaluation, where the objection they answer is raised.

- **Methods** gains a subsection: features, models, splits, the four validity checks.
- **Results** gains the degradation table in AUROC, the paired metric, and the null.
- **Figure 3** is the AUROC degradation curve — the direct visual counterpart to Figure 1.
- **Limitations** gains the statement that no model here is offered as a predictor, and why.

---

## 6. Relationship to the published ML literature

This is the ROBIN-internal version of a result two groups have already reported on other data, and it is worth being explicit that it is a **replication with a new design**, not a new claim:

| Source | What they showed | What Step 11 adds |
|---|---|---|
| ROBIN (Yazdani et al. 2023) | AUROC 0.87 separating RNA binders from approved drugs | Reproduces the number, then measures what remains under fair controls |
| Karroucha et al. 2025 | The same model swings 0.899 → 0.784 on choice of negative set; permuting the RNA target changed performance by 0.2% | Extends the swing to a third, stricter control group |
| Wen et al. 2026 | Naive-trained model: AUROC 0.598 external, 0.433 on a second benchmark. Matched-trained: 0.899 | The complement — measures the *in-domain* cost of the honest control that Wen measured the *external* benefit of |

The Wen result matters for interpretation and must be stated wherever the degradation table appears: **a lower in-domain AUROC under matched controls is not a worse model.** Wen's matched-trained model scored lower in-domain and far higher on external benchmarks. The collapse reported here is the price of an honest control group, and the literature says that price buys transferability.

---

## 7. Risks

| Risk | Likelihood | Response |
|---|---|---|
| Drift into model-building | **High** | The three commitments in §1. No tuning, no release, no score treated as an achievement. If a hyperparameter is ever adjusted after seeing a result, the step is void and restarts. |
| The result reads as "ML project bolted on" | Medium | It is placed inside the existing Results as the answer to a stated objection, never as a standalone contribution. |
| A weak positive signal is over-read | Medium | Confidence intervals on everything; the paired metric as the strict test; the scrambling null as the floor. A signal is real only if it clears all three. |
| Reviewers read the collapse as a failed model | Medium | §6. Wen 2026 is cited at the table, not in a distant discussion section. |

---

## 8. Timeline

| Date | Deliverable | Status |
|---|---|---|
| 2026-08-17 | Step 10 — learning dataset | ✅ Complete |
| 2026-08-17 | Step 11 — first full evaluation | ✅ Complete |
| 2026-08-17 | Figure 3, AUROC degradation curve | ✅ `figures/fig3_ml_degradation.png` |
| 2026-08-17 | Methods §2.7, Results §3.6 | ✅ Drafted |
| 2026-08-17 | Step 12 — §4.8 of the built paper, Figures 8 and 9 | ✅ `src/build_paper.py` |

Steps 10 and 11 fit inside the existing Step 9 write-up window and do not move any milestone in [`01-project-plan.md`](01-project-plan.md) §5.
