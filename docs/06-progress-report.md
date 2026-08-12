# Progress Report

**Project:** Does the reported "RNA-privileged chemical space" survive a fair comparison group?
**Investigator:** Max Wo, Pharmaceutical Sciences, UC Irvine
**Period covered:** 26 July – 2 August 2026
**Status:** Setup and feasibility complete. First analysis under way.

> **This report is a snapshot, not the current state.** It describes the project
> as of 2 August 2026, before the pipeline existed. Its numbers come from the
> exploratory scouting analysis and were superseded by the definitive ones in
> [`07-methods.md`](07-methods.md) and [`08-results.md`](08-results.md). Where the
> two disagree, the later documents are correct. Kept as a record of how the
> project developed.

---

## Background and rationale

Nearly every drug in clinical use works by binding a protein. This is a narrow foundation for medicine, because protein-coding sequence accounts for only about 1.5% of the human genome while something on the order of 70–80% is transcribed into RNA. If small molecules could be designed to act on RNA reliably, the number of addressable disease targets would expand enormously, including many currently considered undruggable because their protein products present no suitable binding pocket.

The field is no longer hypothetical. Risdiplam, approved by the FDA in 2020 for spinal muscular atrophy, is an orally available small molecule that acts by binding SMN2 pre-mRNA and altering how it is spliced. Its close relative branaplam, however, was discontinued in clinical development after causing peripheral neuropathy, a failure attributed to insufficient selectivity: it engages a broader set of splice sites than risdiplam does. The pair illustrates both the promise of the modality and the fact that selectivity, rather than affinity, is its central difficulty.

Against this background, a practical question has occupied the field for roughly a decade. Lipinski's Rule of Five, published in 1997, gives medicinal chemists a rough filter for whether a molecule is likely to be absorbed when taken orally. It was derived entirely from drugs that act on proteins. Because RNA differs from protein in almost every relevant respect — a uniformly polyanionic backbone, only four chemically similar building blocks, shallow and solvent-exposed binding surfaces, and far greater conformational flexibility — it is reasonable to suppose that molecules binding RNA occupy a different region of chemical space, and that a different design rule is therefore needed.

It is worth stating clearly, because the literature often blurs it, that Lipinski's rule predicts absorption rather than binding. The rules now proposed for RNA predict binding. They are not competing rules; an orally administered RNA-targeted drug would need to satisfy both. What the RNA field borrowed from Lipinski was the format — a small number of numeric cutoffs — rather than the purpose.

## The specific gap this project addresses

Two candidate answers exist. The Hargrove laboratory's R-BIND database, comprising roughly 153 curated small molecules with demonstrated RNA-mediated bioactivity, was compared against FDA-approved drugs in analyses published in 2017 and 2022. Those comparisons reported that RNA binders are flatter, more aromatic, more lipophilic, more cationic, and possess fewer stereocenters than approved drugs. Separately, a 2024 preprint from Serna Bio proposed the STaR rules, the only published Lipinski-style filter for RNA binding, requiring a molecule to satisfy at least two of four numeric criteria. That preprint remains unreviewed after approximately two and a half years and is not cited in either of the field's two most thorough recent reviews.

In late 2025 and 2026, two independent groups published evidence that machine learning models trained on these comparisons exploit differences in how the compared groups were assembled rather than learning anything about RNA recognition. One demonstrated that an identical model scores AUROC 0.899 or 0.784 depending only on which set of non-binders it is evaluated against. A target-permutation control in the same work showed one prominent model's performance changing by 0.2% when the RNA identities were randomly shuffled, indicating that the model was never using the RNA at all.

This establishes the problem for models. It leaves open the equivalent question for the descriptor-level claims themselves. No published work has asked whether the reported property differences survive a properly controlled comparison. That is the gap this project occupies.

A distinction that will matter when writing this up: the project tests whether the published *evidence* supports the claim, not whether the claim is *true*. Even if every difference collapses under fair controls, the defensible conclusion is that good evidence for RNA-privileged chemical space does not currently exist — not that RNA binders are chemically unremarkable.

## Work completed

A reproducible project structure was established with version control, a pinned Python environment, and a strict separation between raw data, which is never edited, and processed data, which is produced only by code. All work is public.

The ROBIN dataset was acquired on 30 July 2026 from its GitHub repository, with SHA-256 checksums and licensing recorded. ROBIN derives from a small-molecule microarray experiment in which 24,572 compounds were assayed against 36 nucleic acid targets, yielding over 1.6 million individual measurements. Twenty-seven of those targets are RNA and nine are DNA. It is the largest public experimental dataset of its kind and forms the basis of the analyses below.

A rapid feasibility analysis was carried out on 30 July 2026 to determine whether the project merits the time it would require. It is documented separately in the scouting report and is explicitly exploratory: it omits structure standardization, deduplication, property-matched controls, and correction for multiple testing. Nothing from it will enter the final manuscript without independent re-derivation.

## Findings to date

The published count of 2,003 compounds binding at least one RNA target was reproduced exactly, confirming that the dataset is intact and the published analysis is reproducible in its most basic respect.

Data quality is unusually good for this field. Of 24,572 structures, only two fail to parse. Seventy-eight duplicate InChIKeys are present before any standardization, and 400 entries contain multiple fragments and will require salt stripping. These figures give concrete expectations against which a curation pipeline can be validated.

The central finding concerns the choice of comparison group. When the 2,002 parseable RNA binders are compared against FDA-approved drugs, seven of sixteen physicochemical descriptors show a non-negligible difference by Cliff's delta, with a mean absolute effect size of 0.174. When the same binders are compared instead against the 22,383 compounds screened in the identical experiment that bound nothing, only one of sixteen descriptors remains non-negligible and the mean absolute effect size falls to 0.074. The median shrinkage across descriptors is 63%.

The directions of the effects replicate the published literature in the comparison against approved drugs. The original measurements were therefore sound; what is in question is their interpretation. One descriptor, nitrogen count, does not merely diminish but reverses sign, appearing markedly elevated against approved drugs and very slightly depressed against compounds from the same screening library. That finding appears to be entirely an artifact of the comparison group.

Fraction sp3, a measure of three-dimensionality where lower values indicate flatter molecules, illustrates the mechanism concretely. Median values are 0.417 for approved drugs, 0.333 for screened non-binders, and 0.286 for RNA binders. The larger of the two gaps separates approved drugs from screening compounds generally, not RNA binders from their peers. Most of the reported flatness of RNA binders reflects the fact that commercial screening libraries are flatter than approved drugs.

Four descriptors — topological polar surface area, heteroatom count, relative polar surface area, and to a lesser degree cLogP — do not shrink appreciably between the two comparisons. If a genuine RNA-binding signal exists in this dataset, these are its most probable location, and they warrant disproportionate attention in the definitive analysis.

Applying the STaR rules produced an instructive result. The filter is passed by 28.4% of RNA binders, 30.4% of approved drugs, and 19.9% of screened non-binders. Enrichment against approved drugs is therefore 0.93, marginally worse than random selection, because a comparable proportion of ordinary drugs satisfies the filter. Enrichment against screened non-binders is 1.42, with a bootstrap 95% confidence interval of 1.32 to 1.53 that excludes unity. The rules are thus genuinely predictive, but weakly, and only relative to an appropriate baseline. This is consistent with the roughly 1.31-fold enrichment the rules' own authors reported on this dataset. The modest discrepancy between the pass rate obtained here and the 34% they published is most likely attributable to ambiguity in how relative polar surface area is defined; resolving that definition is itself a worthwhile methodological contribution, since the published result cannot presently be reproduced from the paper alone.

Two working hypotheses were revised in light of these results. The proposition that promiscuous or non-specific binders account for the observed property differences was not supported: restricting the analysis to the 1,614 compounds binding one or two targets left effect sizes unchanged or marginally larger, and only 86 compounds engage more than five targets. This hypothesis has been demoted to a brief robustness check. Conversely, the proposition that property signatures differ by RNA structural class, which had been expected to fail for want of data, proved tractable. The dataset contains 1,068 binders for hairpins, 748 for G-quadruplexes, 444 for pseudoknots, 277 for triple helices, and 228 for three-way junctions. The R-BIND analyses could not address several of these classes because fewer than five compounds were available. This question is therefore both answerable here and unanswered in the literature, and has been promoted accordingly.

## Current position and immediate work

The computational environment is functional and data acquisition is complete. The published count of 2,003 RNA-binding compounds in ROBIN has been reproduced independently, by identifying RNA targets from the sequence table and counting compounds registering a hit against at least one of them.

The R-BIND compound count has been resolved at 153. The competing figures in circulation count different things: the supporting spreadsheet holds 1,494 rows, one per reported measurement, across 159 unique identifiers, of which six are duplicate entries carrying A and B suffixes for separate assay contexts. Those six were confirmed structurally identical by InChIKey, leaving 153 distinct compounds numbered without gaps.

Three defects in the R-BIND supporting information were characterised in the course of that work: one compound carrying six variant structure strings of which only one parses, four compounds whose two published records disagree even after full standardisation, and a systematic difference in charge state between the two supporting files that causes a naive join to match only a third of the data. These are recorded in `data/raw/PROVENANCE.md`.

Immediate priorities are to decide how the corrupted compound is handled in the pipeline, and to obtain institutional access to the main text of the 2026 shortcut-learning paper, whose quantitative results bear directly on how this work should be framed. Its supporting information has been obtained and read.

The subsequent stage is construction of a curation pipeline performing structure normalization, salt removal, charge neutralization, tautomer canonicalization, and InChIKey-based deduplication, applied identically to every compound set. Inconsistent standardization between comparison groups would manufacture precisely the kind of artifact this project exists to characterize, and the pipeline will therefore be audited rather than merely executed.

Following that, a replication of the published R-BIND comparison will serve as a validation checkpoint before any novel analysis proceeds.

## A note on the exploratory findings

The feasibility analysis described above establishes expectations that could bias the definitive work. The replication checkpoint will accordingly be evaluated against published values rather than against the exploratory results, predictions will be recorded before each analysis is run, and any disagreement between the definitive analysis and the exploratory one will be resolved in favour of the former, which will incorporate the standardization, controls, and statistical corrections the exploratory work omits.
