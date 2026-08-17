"""
Step 11: learn the rule instead of writing it, and see whether that survives too.

Run from the project root:

    uv run python src/ml_models.py

Reads data/processed/ml_dataset.parquet and ml_ecfp4.npy (step 10). Writes five
tables: ml_performance.csv, ml_rules_vs_models.csv, ml_paired.csv, ml_null.csv
and ml_importance.csv.

THE QUESTION THIS STEP ANSWERS
------------------------------
Steps 5 and 7 showed that the published property rules do not separate RNA
binders from property-matched decoys. A rule is a classifier somebody wrote by
hand, so the obvious objection to that result is that the rules were simply
badly written — that the separation exists and hand-tuned thresholds on four
descriptors were too blunt to find it.

This step removes that objection by letting a model find the best boundary it
can, on the same compounds, under the same three control groups:

  naive    approved drugs, as the published analyses used
  fair     compounds screened in the same experiment that bound nothing
  matched  property-matched, structurally dissimilar decoys from that pool

The deliverable is the same degradation curve as step 5, with AUROC in place of
Cliff's delta. If a learned model also collapses towards chance as the control
gets fairer, the collapse is a property of the evidence and not of the rule
writing. If it does not collapse, the rules were the problem and the model has
found something they missed — which is a positive result and is reported as one.

WHY THIS IS NOT THE MODEL-BUILDING THE PLAN WARNS AGAINST
---------------------------------------------------------
docs/01-project-plan.md names "drift into model-building" as the project's
principal risk, on the grounds that competing on predictive performance against
funded groups holding private data is not winnable. That warning is about
shipping a predictor. Nothing here is offered as a predictor: no model is tuned
for performance, none is released for use, and a high score would be reported as
a problem to investigate rather than a success.

The model is a measuring instrument, used the way step 7 used enrichment factor
— to put a number on how much separable signal the control group leaves behind.
Step 7 of the plan in fact already specified this: the rules were to be scored
"against baselines of random selection, Lipinski's rule, QED, and a simple
model. Reported under random, scaffold and cluster splits." The simple model and
the splits were never implemented. This step implements them.

WHAT WOULD MAKE THE HEADLINE NUMBER A LIE
-----------------------------------------
Four ways to get a good AUROC here without having learned anything, each with
the control that catches it:

  memorising analogue series      scaffold-grouped folds; a random split is run
                                  alongside and the gap between them reported

  learning the matching scheme    the paired metric — each held-out binder is
                                  ranked only against its own five decoys

  fitting noise                   label scrambling, which must land at 0.50

  reading class imbalance         average precision reported against prevalence,
                                  never accuracy

A number that survives all four is worth interpreting. One that does not is an
artifact, and this project exists because artifacts of exactly this kind went
into the literature unchallenged.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    matthews_corrcoef,
    roc_auc_score,
)
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"

# The same 14 descriptors the statistics were run on. ASA and relPSA stay out
# for the reason given in docs/07-methods.md: the surface-area convention is
# unresolved, and a model must not be handed a feature the analysis refused.
PANEL = ["Fsp3", "ArRings", "nStereo", "tPSA", "MW", "LogP", "HBA", "HBD",
         "RotB", "TC", "N", "O", "Rings", "HetRings"]

TASKS = [
    ("naive", "naive: approved drugs"),
    ("fair", "fair: same-screen non-binders"),
    ("matched", "matched: property-matched decoys"),
]

N_FOLDS = 5
N_BOOT = 1000
N_SCRAMBLE = 20
SEED = 20260817      # fixed before the first run; results must be reproducible
RNG = np.random.default_rng(SEED)


# --------------------------------------------------------------------------
# models
# --------------------------------------------------------------------------

def logistic() -> object:
    """
    The learned equivalent of a rule: one weight per descriptor, one threshold.

    class_weight='balanced' because the negative sets run from 2,142 to 22,287
    against 1,985 binders, and an unweighted fit on the fair comparison would
    find that predicting "not a binder" every time is 92% accurate.
    """
    return make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=5000, class_weight="balanced",
                           random_state=SEED))


def gbm() -> object:
    """Gradient boosting: the check that no interaction or threshold was missed."""
    return HistGradientBoostingClassifier(
        max_iter=300, learning_rate=0.1, early_stopping=False,
        class_weight="balanced", random_state=SEED)


MODELS = {"logistic regression": logistic, "gradient boosting": gbm}


# --------------------------------------------------------------------------
# data
# --------------------------------------------------------------------------

def load() -> tuple[pd.DataFrame, np.ndarray]:
    d = PROC / "ml_dataset.parquet"
    f = PROC / "ml_ecfp4.npy"
    if not d.exists() or not f.exists():
        print(f"  !! missing {d.relative_to(ROOT)} or {f.relative_to(ROOT)}",
              file=sys.stderr)
        print("     run: uv run python src/ml_dataset.py", file=sys.stderr)
        raise SystemExit(1)
    data = pd.read_parquet(d)
    fps = np.unpackbits(np.load(f), axis=1)[:, :2048]
    if len(data) != len(fps):
        raise SystemExit("  !! parquet and .npy are out of step; rerun step 10")
    return data, fps


def task_rows(data: pd.DataFrame, task: str) -> np.ndarray:
    """Row mask selecting the positives and the negatives for one comparison."""
    pos = data.is_binder.to_numpy()
    if task == "naive":
        neg = data.is_fda.to_numpy() & ~pos
    elif task == "fair":
        neg = data.in_fair.to_numpy()
    elif task == "matched":
        neg = data.in_matched.to_numpy()
    else:
        raise ValueError(task)
    return pos | neg


def features(data: pd.DataFrame, fps: np.ndarray, mask: np.ndarray,
             kind: str) -> np.ndarray:
    props = data.loc[mask, PANEL].to_numpy(dtype=np.float32)
    if kind == "properties":
        return props
    bits = fps[mask].astype(np.float32)
    # Bits nobody in this comparison sets carry no information and only slow
    # the fit; dropping them changes no result.
    bits = bits[:, bits.sum(axis=0) > 0]
    if kind == "ECFP4":
        return bits
    return np.hstack([props, bits])


# --------------------------------------------------------------------------
# evaluation
# --------------------------------------------------------------------------

def oof_scores(X: np.ndarray, y: np.ndarray, groups: np.ndarray,
               make_model, split: str) -> np.ndarray:
    """
    Out-of-fold predicted probabilities: every compound scored by a model that
    never saw it, nor anything sharing its scaffold.
    """
    if split == "scaffold":
        folds = GroupKFold(n_splits=N_FOLDS).split(X, y, groups)
    else:
        folds = StratifiedKFold(n_splits=N_FOLDS, shuffle=True,
                                random_state=SEED).split(X, y)
    out = np.full(len(y), np.nan)
    for tr, te in folds:
        m = make_model()
        m.fit(X[tr], y[tr])
        out[te] = m.predict_proba(X[te])[:, 1]
    return out


def auroc_ci(y: np.ndarray, s: np.ndarray) -> tuple[float, float]:
    """Percentile bootstrap interval, stratified so a resample keeps both classes."""
    ip, ineg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    vals = np.empty(N_BOOT)
    for i in range(N_BOOT):
        idx = np.concatenate([RNG.choice(ip, len(ip)), RNG.choice(ineg, len(ineg))])
        vals[i] = roc_auc_score(y[idx], s[idx])
    return float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))


def score_row(y: np.ndarray, s: np.ndarray) -> dict:
    lo, hi = auroc_ci(y, s)
    pred = (s >= 0.5).astype(int)
    return {"n_pos": int(y.sum()), "n_neg": int((~y.astype(bool)).sum()),
            "auroc": round(float(roc_auc_score(y, s)), 4),
            "auroc_lo": round(lo, 4), "auroc_hi": round(hi, 4),
            "avg_precision": round(float(average_precision_score(y, s)), 4),
            "prevalence": round(float(y.mean()), 4),
            "mcc": round(float(matthews_corrcoef(y, pred)), 4),
            "balanced_acc": round(float(balanced_accuracy_score(y, pred)), 4)}


def magnitude(a: float) -> str:
    """Plain-language reading of an AUROC, so the table needs no interpreting."""
    if a < 0.55:
        return "indistinguishable from chance"
    if a < 0.65:
        return "weak"
    if a < 0.75:
        return "moderate"
    if a < 0.85:
        return "strong"
    return "very strong"


# --------------------------------------------------------------------------

def main() -> int:
    data, fps = load()
    print("Learned classifiers under the three control groups\n")
    print(f"  compounds available      {len(data):,}")
    print(f"  RNA binders (positives)  {int(data.is_binder.sum()):,}")
    print(f"  folds                    {N_FOLDS}, grouped on Bemis-Murcko scaffold")
    print(f"  seed                     {SEED}\n")

    perf, paired_rows = [], []
    oof_cache: dict[tuple, tuple] = {}

    for task, label in TASKS:
        mask = task_rows(data, task)
        sub = data.loc[mask]
        y = sub.is_binder.to_numpy().astype(int)
        groups = sub.scaffold_group.to_numpy()
        print(f"  {label}   {int(y.sum()):,} binders vs {int((y == 0).sum()):,} "
              f"controls, {pd.Series(groups).nunique():,} scaffolds")

        for fkind in ("properties", "ECFP4", "properties + ECFP4"):
            X = features(data, fps, mask, fkind)
            for mname, maker in MODELS.items():
                t0 = time.time()
                s = oof_scores(X, y, groups, maker, "scaffold")
                row = {"task": task, "control": label, "features": fkind,
                       "model": mname, "split": "scaffold", **score_row(y, s)}
                row["reading"] = magnitude(row["auroc"])
                perf.append(row)
                oof_cache[(task, fkind, mname)] = (sub, y, s)
                print(f"    {fkind:<20} {mname:<20} AUROC {row['auroc']:.3f} "
                      f"[{row['auroc_lo']:.3f}, {row['auroc_hi']:.3f}]"
                      f"   {time.time() - t0:5.1f}s")

            # How much a random split would have inflated the same number.
            s = oof_scores(X, y, groups, MODELS["gradient boosting"], "random")
            row = {"task": task, "control": label, "features": fkind,
                   "model": "gradient boosting", "split": "random",
                   **score_row(y, s)}
            row["reading"] = magnitude(row["auroc"])
            perf.append(row)
        print()

    perf = pd.DataFrame(perf)

    # ---- the degradation curve, the point of the step --------------------
    w = 86
    print("=" * w)
    print("  DEGRADATION — AUROC as the control group gets fairer")
    print("  (scaffold-grouped folds; 0.50 is chance)")
    print("=" * w)
    piv = (perf[perf.split == "scaffold"]
           .pivot_table(index=["features", "model"], columns="task",
                        values="auroc")[["naive", "fair", "matched"]])
    print(f"  {'features':<21}{'model':<21}{'naive':>8}{'fair':>8}"
          f"{'matched':>9}{'shrinkage':>11}")
    print("  " + "-" * 76)
    for (f, m), r in piv.iterrows():
        drop = (r["naive"] - 0.5 - (r["matched"] - 0.5)) / (r["naive"] - 0.5) * 100
        print(f"  {f:<21}{m:<21}{r['naive']:>8.3f}{r['fair']:>8.3f}"
              f"{r['matched']:>9.3f}{drop:>10.0f}%")
    print("\n  Shrinkage is measured on AUROC above chance, since 0.50 and not")
    print("  0.00 is the floor.")

    # ---- what a random split would have said -----------------------------
    print("\n" + "=" * w)
    print("  SPLIT INFLATION — the same model, scored the careless way")
    print("=" * w)
    cmp = perf[perf.model == "gradient boosting"].pivot_table(
        index=["task", "features"], columns="split", values="auroc")
    print(f"  {'control':<10}{'features':<22}{'scaffold':>10}{'random':>9}"
          f"{'inflation':>11}")
    print("  " + "-" * 62)
    for (t, f), r in cmp.iterrows():
        print(f"  {t:<10}{f:<22}{r['scaffold']:>10.3f}{r['random']:>9.3f}"
              f"{r['random'] - r['scaffold']:>+11.3f}")

    # ---- the paired test -------------------------------------------------
    print("\n" + "=" * w)
    print("  PAIRED TEST — each binder ranked against its own five decoys")
    print("  (0.50 is chance; no grouping needed, the comparison is within-set)")
    print("=" * w)
    dmap = pd.read_csv(PROC / "ml_decoy_map.csv")
    for (task, fkind, mname), (sub, y, s) in oof_cache.items():
        if task != "matched":
            continue
        score_by_id = dict(zip(sub["id"].astype(str), s))
        wins, total, per_binder = 0, 0, []
        for bid, grp in dmap.groupby("binder_id"):
            bs = score_by_id.get(str(bid))
            if bs is None:
                continue
            ds = [score_by_id[str(d)] for d in grp.decoy_id.astype(str)
                  if str(d) in score_by_id]
            if not ds:
                continue
            w_ = sum((bs > d) + 0.5 * (bs == d) for d in ds)
            wins += w_
            total += len(ds)
            per_binder.append(w_ / len(ds))
        pauc = wins / total if total else float("nan")
        arr = np.array(per_binder)
        boot = np.array([RNG.choice(arr, len(arr)).mean() for _ in range(N_BOOT)])
        paired_rows.append({"features": fkind, "model": mname,
                            "n_binders": len(per_binder), "n_pairs": total,
                            "paired_auc": round(pauc, 4),
                            "ci_lo": round(float(np.percentile(boot, 2.5)), 4),
                            "ci_hi": round(float(np.percentile(boot, 97.5)), 4),
                            "reading": magnitude(pauc)})
    paired = pd.DataFrame(paired_rows)
    print(f"  {'features':<21}{'model':<21}{'paired AUC':>12}{'95% CI':>18}")
    print("  " + "-" * 72)
    for r in paired.itertuples():
        ci = f"[{r.ci_lo:.3f}, {r.ci_hi:.3f}]"
        flag = "" if r.ci_lo > 0.5 else "   CI includes chance"
        print(f"  {r.features:<21}{r.model:<21}{r.paired_auc:>12.3f}{ci:>18}{flag}")

    # ---- the null --------------------------------------------------------
    print("\n" + "=" * w)
    print(f"  LABEL SCRAMBLING — {N_SCRAMBLE} runs per control, labels permuted")
    print("  (anything other than ~0.50 means the evaluation itself leaks)")
    print("=" * w)
    null_rows = []
    for task, label in TASKS:
        mask = task_rows(data, task)
        sub = data.loc[mask]
        y = sub.is_binder.to_numpy().astype(int)
        groups = sub.scaffold_group.to_numpy()
        X = features(data, fps, mask, "properties")
        vals = []
        for _ in range(N_SCRAMBLE):
            vals.append(roc_auc_score(
                y, oof_scores(X, RNG.permutation(y), groups,
                              MODELS["logistic regression"], "scaffold")))
        vals = np.array(vals)
        null_rows.append({"task": task, "control": label,
                          "n_runs": N_SCRAMBLE,
                          "mean_auroc": round(float(vals.mean()), 4),
                          "sd": round(float(vals.std(ddof=1)), 4),
                          "max_auroc": round(float(vals.max()), 4)})
        print(f"  {label:<36} {vals.mean():.3f} +/- {vals.std(ddof=1):.3f}"
              f"   (max {vals.max():.3f})")
    null = pd.DataFrame(null_rows)

    # ---- the published rules, scored on the same axis --------------------
    # A binary rule has one operating point, and the AUROC of a binary
    # classifier equals its balanced accuracy. That puts a hand-written rule and
    # a fitted model on the same scale and makes "did learning help?" a
    # subtraction rather than an argument.
    print("\n" + "=" * w)
    print("  PUBLISHED RULES vs LEARNED MODELS, same compounds, same axis")
    print("=" * w)
    rules = []
    star_path = PROC / "star_descriptors.parquet"
    if not star_path.exists():
        print("  !! star_descriptors.parquet not found; run src/star_rules.py")
    else:
        star = pd.read_parquet(star_path).drop_duplicates("id")
        star["id"] = star["id"].astype(str)
        for task in ("naive", "matched"):
            mask = task_rows(data, task)
            sub = data.loc[mask].copy()
            sub["id"] = sub["id"].astype(str)
            j = sub.merge(star[["id", "star_relPSA_2d", "star_relPSA_3d",
                                "lipinski"]], on="id", how="inner")
            if j.empty:
                continue
            yj = j.is_binder.to_numpy().astype(int)
            print(f"\n  {dict(TASKS)[task]}   ({int(yj.sum()):,} binders, "
                  f"{int((yj == 0).sum()):,} controls)")
            print(f"    {'classifier':<34}{'AUROC / bal.acc':>16}{'MCC':>8}"
                  f"{'EF':>7}")
            print("    " + "-" * 65)
            for name, col in [("STaR rule (2D relPSA)", "star_relPSA_2d"),
                              ("STaR rule (3D relPSA)", "star_relPSA_3d"),
                              ("Lipinski (>=3 of 4)", "lipinski")]:
                sel = j[col].to_numpy().astype(bool)
                ba = balanced_accuracy_score(yj, sel.astype(int))
                ef = (yj[sel].mean() / yj.mean()) if sel.sum() else float("nan")
                mcc = matthews_corrcoef(yj, sel.astype(int))
                rules.append({"task": task, "classifier": name, "kind": "rule",
                              "auroc_or_balacc": round(float(ba), 4),
                              "mcc": round(float(mcc), 4),
                              "enrichment": round(float(ef), 3)})
                print(f"    {name:<34}{ba:>16.3f}{mcc:>8.3f}{ef:>7.2f}")
            best = perf[(perf.task == task) & (perf.split == "scaffold")]
            best = best.loc[best.auroc.idxmax()]
            rules.append({"task": task,
                          "classifier": f"best model: {best.features} / {best.model}",
                          "kind": "model",
                          "auroc_or_balacc": best.auroc, "mcc": best.mcc,
                          "enrichment": float("nan")})
            print(f"    {'best learned model':<34}{best.auroc:>16.3f}"
                  f"{best.mcc:>8.3f}{'':>7}")
            print(f"      ^ {best.features} / {best.model}, scaffold-grouped")

    # ---- what the model actually used ------------------------------------
    # Standardised logistic coefficients: the learned analogue of a rule's
    # thresholds, on comparable units, so the sign and the ranking can be read
    # against what the published rules assert.
    print("\n" + "=" * w)
    print("  THE LEARNED RULE — standardised logistic coefficients on the panel")
    print("  (positive = higher values push towards 'RNA binder')")
    print("=" * w)
    imp_rows = []
    coefs: dict[str, pd.Series] = {}
    for task, label in TASKS:
        mask = task_rows(data, task)
        sub = data.loc[mask]
        y = sub.is_binder.to_numpy().astype(int)
        groups = sub.scaffold_group.to_numpy()
        X = features(data, fps, mask, "properties")
        acc = []
        for tr, _ in GroupKFold(n_splits=N_FOLDS).split(X, y, groups):
            m = logistic()
            m.fit(X[tr], y[tr])
            acc.append(m[-1].coef_[0])
        arr = np.vstack(acc)
        coefs[task] = pd.Series(arr.mean(axis=0), index=PANEL)
        for d, mu, sd in zip(PANEL, arr.mean(axis=0), arr.std(axis=0, ddof=1)):
            imp_rows.append({"task": task, "control": label, "descriptor": d,
                             "coef_mean": round(float(mu), 4),
                             "coef_sd": round(float(sd), 4)})
    table = pd.DataFrame(coefs)
    table = table.reindex(table["naive"].abs().sort_values(ascending=False).index)
    print(f"  {'descriptor':<12}{'naive':>10}{'fair':>10}{'matched':>10}")
    print("  " + "-" * 42)
    for d, r in table.iterrows():
        print(f"  {d:<12}{r['naive']:>+10.3f}{r['fair']:>+10.3f}"
              f"{r['matched']:>+10.3f}")
    print("\n  A coefficient that changes sign between columns was describing the")
    print("  control group, not the binders.")
    importance = pd.DataFrame(imp_rows)

    # ---- write -----------------------------------------------------------
    pd.DataFrame(rules).to_csv(PROC / "ml_rules_vs_models.csv", index=False)
    importance.to_csv(PROC / "ml_importance.csv", index=False)
    perf.to_csv(PROC / "ml_performance.csv", index=False)
    paired.to_csv(PROC / "ml_paired.csv", index=False)
    null.to_csv(PROC / "ml_null.csv", index=False)
    print()
    for f in ("ml_performance.csv", "ml_rules_vs_models.csv", "ml_paired.csv",
              "ml_null.csv", "ml_importance.csv"):
        print(f"  wrote {(PROC / f).relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
