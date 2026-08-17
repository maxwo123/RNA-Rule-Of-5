# Results

*Draft for the manuscript. Each subsection names the script that produced it and
the file the numbers were read from.*

---

## 3.1 The published comparison reproduces

*`src/replication_gate.py` → `data/processed/replication_gate.csv`*

Of the 16 descriptors reproducible from the published table, **15 match both the
direction and the significance verdict** of Table S6.

Agreement is closest where it matters most. Recomputed R-BIND means sit within a
**median 0.9%** of the published values, with all 14 comparable descriptors
inside 10%: molecular weight 404 against 405, TPSA 103 against 102, nitrogen
count 5.12 against 5.13, fraction sp³ 0.281 against 0.277, net charge 1.11
against 1.14.

The single failure, hydrogen bond acceptors, is attributable to the substituted
reference set rather than to curation: it deviates 0.5% on the R-BIND side and
17% on the reference side, an asymmetry no pipeline defect produces. Deviation
across the reference side generally is larger (median 4.4%, four descriptors
outside 10%), consistent with ChEMBL's approved-drug set differing from the
undistributed FDA 2020 library.

Accessible surface area and relative polar surface area deviate by roughly 73%
on **both** sides, indicating a difference in the surface-area definition rather
than in either compound set. Their directions are preserved but their absolute
values are not independently verified.

---

## 3.2 On ROBIN, the differences collapse

*`src/core_comparison.py` → `data/processed/core_comparison.csv`, `degradation.csv`*

Against approved drugs, **7 of 14** descriptors show a non-negligible difference
(|δ| ≥ 0.147). Against property-matched decoys drawn from the same screen,
**none do**, and 9 of 14 have confidence intervals spanning zero — the direction
of the difference is no longer established.

| Descriptor | vs drugs | vs same screen | vs matched | shrinkage |
|---|---|---|---|---|
| oxygen count | −0.434 | −0.172 | −0.111 | 74% |
| aromatic rings | +0.390 | +0.071 | +0.023 | 94% |
| stereocentres | −0.334 | −0.128 | −0.090 | 73% |
| nitrogen count | +0.317 | −0.047 | +0.025 | 92% |
| fraction sp³ | −0.293 | −0.110 | −0.049 | 83% |
| heterocyclic rings | +0.224 | −0.103 | −0.029 | 87% |
| TPSA | −0.171 | −0.145 | −0.049 | 71% |

*Cliff's delta; 2,000-resample bootstrap intervals; Benjamini-Hochberg across 42
tests. Full table with intervals in `core_comparison.csv`.*

**The decomposition matters more than the totals.** Of the aggregate shrinkage
in |δ| across the panel, **69% is removed by the fair control alone** — before
any property matching, simply by comparing against compounds screened in the
same experiment. Property matching removes the remaining 31%.

On this dataset, most of the apparent difference between RNA binders and other
molecules is not a property effect that matching corrects. It is an artifact of
comparing two unrelated compound libraries.

**Figure 1** shows the degradation across all 14 descriptors. **Figure 2** shows
the four distributions for the descriptors carrying the published claim.

### 3.2.1 Promiscuity does not account for it

*`src/promiscuity.py` → `data/processed/promiscuity.csv`*

80.6% of ROBIN binders engage one or two RNA targets and only 4.3% engage more
than five. Restricting to selective binders leaves every effect size unchanged —
no descriptor moves by more than 0.05, and 0 of 14 remain non-negligible.

Promiscuity cannot explain the signal because, after fair controls, there is no
signal left to explain. The broader form of the objection — frequent-hitter
behaviour across unrelated assays elsewhere — is not answerable from ROBIN and
remains untested.

### 3.2.2 One descriptor survives stratification

*`src/stratified.py` → `data/processed/stratified.csv`*

All five RNA structural classes exceeded the analysis threshold, so none was
skipped for want of data — the situation the published R-BIND analyses could not
reach, several of their classes having fewer than five compounds.

After Benjamini-Hochberg across all 68 tests, **oxygen count is the only
descriptor to survive matched controls**, in three of five classes: three-way
junction (δ = −0.224, n = 226), G-quadruplex (−0.179, n = 743), pseudoknot
(−0.173, n = 440). Hairpin (n = 1,060) and triple helix (n = 274) show nothing.

The concentration is what argues against chance. Noise across 68 comparisons
scatters over different descriptors; this recurs on one, in one direction, in
three independent classes. The effect is small and should be described as such.

---

## 3.3 On R-BIND, the comparison cannot be constructed

*`src/rbind_matched.py`, `src/coverage.py` → `rbind_matched.csv`, `coverage_nn.csv`*

The published claims concern R-BIND, not ROBIN. Applying the same matched-control
design to R-BIND's own 153 compounds appears to give the opposite answer: **12 of
14 descriptors non-negligible against approved drugs, and 11 of 14 still
non-negligible against matched decoys.**

That result is not interpretable, because the matching failed.

**Four of the six matched properties still differ by more than 0.25 SD** between
R-BIND and its decoys — hydrogen bond donors by 0.947 SD, cLogP by 0.509,
hydrogen bond acceptors by 0.349, molecular weight by 0.300. Several descriptors
are *further* from the binders after matching than before: hydrogen bond
acceptors move from δ = −0.015 to +0.209, rotatable bonds from +0.060 to +0.184.
Only **249 unique decoys** were available to serve 152 binders, the algorithm
repeatedly returning to the same few candidates.

The cause is a coverage gap, and it is large:

| | median NN distance | within 0.5 SD |
|---|---|---|
| ROBIN RNA binders | 0.082 | 94% |
| R-BIND compounds | **1.702** | **20%** |

*Distance to the nearest pool compound in the six-property z-scored space used
for matching.*

Per property, the decisive one is charge. R-BIND spans −1 to +3.45 while the
screened pool spans 0 to 0 between its 1st and 99th percentiles: **76% of R-BIND
compounds fall outside the pool's charge range entirely.** Hydrogen bond donors,
cLogP and molecular weight each leave 16–22% of R-BIND outside.

**A 22,287-compound screening library does not contain molecules resembling
R-BIND compounds.** The matched-control test therefore cannot be performed for
R-BIND with this data. Its published differences are neither confirmed nor
refuted here; they are untestable by this method.

Two further consequences follow. No same-experiment control exists for R-BIND at
all, since its compounds were curated from literature rather than screened
together — so the library effect that dominated the ROBIN analysis cannot even
be estimated. And the two datasets disagree on basic chemistry: mean net charge
is **+1.11** for R-BIND against **+0.007** for ROBIN's RNA binders. Whatever
"RNA binder" denotes, the two sources do not denote the same thing.

---

## 3.4 The STaR rules are not reproducible as published

*`src/star_rules.py` → `data/processed/star_rules.csv`*

The fourth STaR criterion, relative polar surface area ≤ 0.30, divides polar
surface area by a total surface area that neither source specifies. The two
plausible conventions disagree completely:

| | TPSA / Labute ASA | TPSA / 3D SASA |
|---|---|---|
| mean relative PSA | 0.511 | 0.176 |
| compounds meeting ≤ 0.30 | 14% | 93% |
| STaR rule pass rate | 26% | 81% |

**Each convention reproduces one publication and contradicts the other.** The 3D
convention recovers R-BIND's published relative PSA almost exactly (0.176 here
against 0.169 and 0.186 reported); the 2D convention recovers the STaR paper's
own ~34% pass rate. The two papers appear not to share a convention, and neither
states one.

Enrichment is reported under both. Against matched decoys the rule reaches
**1.15× random** (95% CI 1.08–1.22) under the 2D convention and **1.00×**
(0.98–1.02) under the 3D one. Against approved drugs it is indistinguishable
from random either way (0.98, CI 0.93–1.03; and 1.10, CI 1.08–1.12). Lipinski's
rule, included as a baseline, returns 1.00× throughout.

Under its most favourable reading the rule selects RNA binders 15% more often
than chance. Under the reading that reproduces the published descriptor values,
it performs at chance.

---

## 3.5 Data defects encountered

*`data/raw/PROVENANCE.md`*

Reported because they affect any reuse of these datasets, and because two of
them corrupt precisely the descriptors under test.

- **R-BIND compound 0023** is recorded as two structurally different molecules
  under one identifier in the two supporting files. This is an error in the
  published dataset, not a formatting difference.
- **R-BIND compound 0149** carries seven rows whose SMILES differ only in the
  final ring-closure digit; five do not parse. The structure was recovered and
  corroborated against PubChem CID 53492509.
- **The two R-BIND files store different protonation states.** Joining them
  without neutralising both sides matches 32% of compounds without warning.
- **17 ROBIN compounds appear twice with contradictory binding results**, one
  copy active and the other inactive. Deduplicating without noticing lets file
  order decide a binder label.

RDKit's default tautomer canonicalisation discards sp³ stereochemistry, which
would have stripped stereocentres from 23% of ROBIN's stereo-bearing compounds
against 47% of R-BIND's. Since stereocentre count is one of the descriptors under
test, that asymmetry would have manufactured a difference no chemistry accounts
for.

---

## 3.6 A learned classifier collapses the same way

*`src/ml_dataset.py`, `src/ml_models.py` → `data/processed/ml_performance.csv`,
`ml_paired.csv`, `ml_null.csv`, `ml_rules_vs_models.csv`, `ml_importance.csv`*

The rules tested in §3.4 are classifiers written by hand, so a null result there
invites one objection: perhaps the separation exists and four hand-tuned
thresholds were too blunt to find it. Fitting the boundary instead of asserting
it settles that. The design was fixed in advance (`docs/10-ml-extension-plan.md`)
and the models are instruments, not products — nothing is tuned, nothing is
offered as a predictor.

**The same collapse appears, and it is larger.**

| Features | Model | vs drugs | vs same screen | vs matched | shrinkage |
|---|---|---|---|---|---|
| properties + ECFP4 | gradient boosting | 0.951 | 0.635 | 0.631 | 71% |
| ECFP4 | gradient boosting | 0.933 | 0.633 | 0.629 | 70% |
| properties | gradient boosting | 0.906 | 0.579 | **0.537** | 91% |
| properties + ECFP4 | logistic | 0.868 | 0.606 | 0.601 | 73% |
| ECFP4 | logistic | 0.866 | 0.607 | 0.601 | 72% |
| properties | logistic | 0.809 | 0.632 | 0.601 | 67% |

*AUROC under five scaffold-grouped folds; 1,000-resample stratified bootstrap
intervals in `ml_performance.csv`. Shrinkage is measured on AUROC above chance,
since 0.50 is the floor. **Figure 3.***

Against approved drugs the best model reaches **0.951**, exceeding the **0.87**
reported for this dataset in 2023. This is not a replication of that figure —
the features, the model and the split all differ, and the comparison is offered
only to establish that the naive separation is at least as large here as it was
there. The number is reproduced not as a success but as the quantity to be
explained: against compounds screened in the same experiment it falls to
**0.635**, and against property-matched decoys to **0.631**.

**The decomposition is more extreme than for the descriptors.** Of the total
collapse in AUROC above chance, **99% is removed by the fair control alone**
(0.951 → 0.635); property matching removes the remaining 1% (0.635 → 0.631). The
descriptor analysis in §3.2 attributed 69% of its shrinkage to the library
artifact. Measured through a model, the library artifact accounts for essentially
all of it.

### 3.6.1 The rules fail even where the signal is large

*`ml_rules_vs_models.csv`*

A binary rule has one operating point, and the AUROC of a binary classifier is
its balanced accuracy — which puts a hand-written rule and a fitted model on one
axis.

| Classifier | vs approved drugs | vs matched decoys |
|---|---|---|
| STaR rule (2D relPSA) | 0.490 | 0.530 |
| STaR rule (3D relPSA) | 0.570 | 0.511 |
| Lipinski (≥3 of 4) | 0.530 | 0.499 |
| best learned model | **0.951** | **0.631** |

This is the sharpest result in the section, and it is not the one the extension
was built to find. Against approved drugs there is a great deal of separation
available — a model extracts 0.951 of it — and **the published rules capture
almost none**, one convention of the STaR rule landing below chance at 0.490.
The rules do not fail only because the fair control removes the signal. They
fail against the naive control too, where the signal is enormous.

The rules are therefore not a lossy summary of a real effect. They do not
describe even the artifact.

### 3.6.2 What survives, and what it is made of

Under matched decoys the two feature sets part company, and the difference is
the most informative thing here.

- **Bulk properties carry almost nothing.** Gradient boosting on the 14-descriptor
  panel reaches 0.537, and on the paired test — each held-out binder ranked
  against its own five decoys — **0.530 [0.515, 0.546]**.
- **Structure carries a weak but real signal.** ECFP4 reaches 0.629, and the
  paired test gives **0.625 [0.610, 0.640]**, an interval clearly excluding
  chance.
- **Adding properties to fingerprints changes nothing** (0.631 versus 0.629),
  so whatever the model is using is not the descriptor panel.

The honest reading is two-part and neither half should be dropped. The
property-based description of RNA binders is exhausted: no function of these 14
descriptors separates binders from matched decoys. But there is something in the
molecular structure that the descriptors do not capture, worth roughly 0.13
AUROC above chance. It is far too weak to select compounds with, and far too
consistent to dismiss.

### 3.6.3 The learned coefficients relocate the published claim

*`ml_importance.csv`*

Standardised logistic coefficients on the descriptor panel, fitted separately
against each control group. A coefficient that changes sign between columns was
describing the control group rather than the binders.

| Descriptor | vs drugs | vs same screen | vs matched |
|---|---|---|---|
| oxygen count | −1.347 | −0.901 | −0.833 |
| H-bond acceptors | +1.138 | +0.306 | +0.331 |
| nitrogen count | −0.514 | −0.615 | −0.527 |
| **aromatic rings** | **+0.510** | **−0.193** | **−0.174** |
| **molecular weight** | **−0.580** | **+0.202** | **+0.418** |
| **TPSA** | **−0.247** | **+0.125** | **+0.039** |
| **fraction sp³** | **+0.076** | **−0.177** | **−0.161** |

**Aromatic ring count flips sign.** More aromatic rings push a compound towards
"RNA binder" when the comparison is approved drugs (+0.510) and away from it when
the comparison is matched decoys (−0.174). The field's central structural claim —
that RNA binders are flatter and more aromatic — is, on this evidence, a
statement about approved drugs. Molecular weight, TPSA and fraction sp³ flip the
same way.

**Oxygen count does not flip.** It is the largest coefficient in every column and
holds its sign and most of its magnitude throughout (−1.347, −0.901, −0.833).
That is the same descriptor §3.2.2 found surviving stratification in three of
five structural classes, recovered here by a different method. Two independent
analyses agreeing on one descriptor out of fourteen is the strongest single
signal this project has produced — and no mechanism is offered for it.

### 3.6.4 The validity checks

All three were fixed before the evaluation (§2.7.1) and all three are reported
whatever they say.

**Label scrambling** lands where it must: 0.495 ± 0.023 against matched decoys,
0.506 ± 0.039 against the fair control, 0.519 ± 0.065 against approved drugs over
20 runs each. The evaluation itself does not leak. The naive comparison's wider
spread reflects its smaller control set (2,142 compounds) and is the reason its
intervals should be read less confidently than the others'.

**Random splitting inflates, and it inflates worst where the signal is weakest.**
The same model scored with random folds instead of scaffold-grouped folds gains
+0.007 to +0.011 on the naive comparison but **+0.028 to +0.042** on the fair and
matched comparisons. A careless split would have turned the properties-only
matched result from 0.537 into 0.579 — from "chance" into "something" — which is
precisely the failure mode this project exists to document.

**The paired test** is reported in §3.6.2 and agrees with the pooled estimate
throughout, so the decoy pairing is not carrying the result.

### 3.6.5 What this does not show

A lower AUROC under matched controls is **not a worse model**. Wen et al. (2026)
report the complement of this result: a model trained on naive negatives scored
0.598 on an external benchmark and 0.433 on a second — worse than random — while
the same model trained on property-matched decoys reached 0.899. The collapse
reported here is the price of an honest control group, and the published evidence
is that the price buys transferability.

No model in this section is offered for use. None was tuned, none was validated
on an external set, and the surviving effect is far too small to select compounds
with. The claim is about what the evidence supports, not about what predicts.
