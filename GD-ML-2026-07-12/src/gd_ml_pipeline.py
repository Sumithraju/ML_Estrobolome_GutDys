"""
===============================================================================
 gd_ml_pipeline.py  —  Gut-Dysbiosis 5-class classifier (ALL-IN-ONE)
===============================================================================

GOAL
----
From gut-microbiome bacterial taxa, classify a woman into ONE of five groups and
report which taxa drive each group:

    0 Healthy
    1 Endometriosis
    2 PCOS_Lean
    3 PCOS_Obese
    4 PCOS_InsulinResistant


PIPELINE (each a def)
-----------------------------------
    load_data                   -> read CSV from data/, make X / y, drop leakage columns
    run_eda                     -> class balance, missingness, distributions
    taxa_group_comparison       -> which taxa are high in which group (+ graph)
    preprocess/build_pipeline   -> impute + engineer + scale INSIDE the pipeline
    engineer_features           -> estrobolome ratio features (leakage-free)
    screen_models / tune_best   -> One-vs-One sweep, over/under-fit check, tuning
    evaluate + plots            -> confusion, ROC, learning curve, importances
    main                        -> run everything, pick best model, save results

SAFEGUARDS
----------
* No leakage: sample_id/subtype-defining columns are never features; imputation/
  scaling are re-fit inside each CV fold.
* Over-fitting watched via train-vs-CV gap + learning curves; trees are depth-
  capped, the MLP uses early stopping.
* Under-fitting avoided by sweeping flexible models and picking on CV macro-F1.

Run:  python3 gd_ml_pipeline.py
===============================================================================
"""

from __future__ import annotations
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import joblib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler, FunctionTransformer, label_binarize
from sklearn.impute import KNNImputer
from sklearn.model_selection import (train_test_split, StratifiedKFold,
                                     cross_val_score, GridSearchCV, learning_curve)
from sklearn.multiclass import OneVsOneClassifier, OneVsRestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neighbors import KNeighborsClassifier
from sklearn.naive_bayes import GaussianNB
from sklearn.tree import DecisionTreeClassifier
from sklearn.ensemble import (RandomForestClassifier, ExtraTreesClassifier,
                              GradientBoostingClassifier, AdaBoostClassifier)
from sklearn.svm import SVC
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import (classification_report, confusion_matrix, f1_score,
                             accuracy_score, balanced_accuracy_score,
                             roc_curve, auc)

warnings.filterwarnings("ignore")


#  CONFIG                                                                      #

SRC_DIR = Path(__file__).resolve().parent
PROJECT_DIR = SRC_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
RESULTS_DIR = PROJECT_DIR / "results"
EDA_DIR = RESULTS_DIR / "eda"
MODELS_DIR = RESULTS_DIR / "models"
REPORTS_DIR = RESULTS_DIR / "reports"
DATA_CSV = DATA_DIR / "literature_microbiome_5class.csv"

RANDOM_STATE = 42
TEST_SIZE = 0.20
CV_FOLDS = 5
SCORING = "f1_macro"
N_JOBS = -1
EPS = 1e-6

TARGET_COL = "diagnosis"
CLASS_NAMES = ("Healthy", "Endometriosis", "PCOS_Lean",
               "PCOS_Obese", "PCOS_InsulinResistant")
LABEL_MAP = {name: i for i, name in enumerate(CLASS_NAMES)}
LEAKAGE_COLS = ("sample_id",)          # identifiers that must never be features
RATIO_FEATURES = ["FB_ratio", "BL_ratio", "Fae_Bact_ratio",
                  "BG_Lacto_ratio", "PB_ratio", "dysbiosis_index"]

# --- the taxa we model (relative-abundance-like features) ------------------ #
TAXA = ["Firmicutes", "Bacteroidetes", "Proteobacteria", "Bacteroides",
        "Prevotella", "Lactobacillus", "Faecalibacterium", "Bifidobacterium",
        "Ruminococcus_gnavus", "Akkermansia", "Escherichia_coli",
        "beta_glucuronidase", "shannon_diversity"]

# --- per-class MEAN taxa profile, grounded in 2024-2026 literature --------- #
#   Values are plausible relative abundances / proxy scores.  Directions match
#   the reviews: Healthy = protective+diverse; Endo = Proteobacteria/E.coli/
#   Bacteroides up, Lactobacillus/SCFA down; PCOS subtypes differ mainly in
#   Prevotella (lean high), Ruminococcus & Bacteroides (obese/IR up), diversity
#   (IR lowest), and beta-glucuronidase (rises with dysbiosis).
LIT_MEANS = {
    "Healthy":               [53, 33, 3.5, 14.0, 12.0, 15.0, 10.5, 5.0, 0.8, 3.2, 0.4, 25, 3.45],
    "Endometriosis":         [48, 40, 8.5, 22.0,  8.0,  6.0,  6.5, 3.0, 1.8, 1.2, 2.4, 41, 2.95],
    "PCOS_Lean":             [50, 37, 5.0, 17.0, 18.0,  8.0,  7.5, 3.8, 1.2, 2.2, 0.9, 31, 3.20],
    "PCOS_Obese":            [46, 41, 6.5, 20.0,  6.0,  6.5,  6.0, 3.2, 2.6, 1.4, 1.3, 34, 3.00],
    "PCOS_InsulinResistant": [45, 42, 7.0, 21.5,  4.0,  5.3,  5.2, 2.9, 3.0, 1.1, 1.6, 37, 2.85],
}
# how many samples per class (mildly imbalanced, like real cohorts)
CLASS_N = {"Healthy": 300, "Endometriosis": 180, "PCOS_Lean": 150,
           "PCOS_Obese": 200, "PCOS_InsulinResistant": 170}


def ensure_dirs() -> None:
    for d in (DATA_DIR, RESULTS_DIR, EDA_DIR, MODELS_DIR, REPORTS_DIR):
        d.mkdir(parents=True, exist_ok=True)


def save_fig(fig, folder: Path, name: str) -> None:
    fig.tight_layout()
    fig.savefig(folder / name, dpi=130, bbox_inches="tight")
    plt.close(fig)


#  STEP 1  —  LOAD
def load_data(path: Path = DATA_CSV):
    """Read the CSV directly from the data folder and return raw df, X, y, feats."""
    if not path.exists():
        raise FileNotFoundError(
            f"Expected dataset at {path}. Place the CSV in {DATA_DIR} before running."
        )
    raw = pd.read_csv(path)
    raw[TARGET_COL] = raw[TARGET_COL].astype(str).str.strip()
    raw = raw[raw[TARGET_COL].isin(LABEL_MAP)].copy()

    y = raw[TARGET_COL].map(LABEL_MAP).to_numpy(dtype=int)
    drop = set(LEAKAGE_COLS) | {TARGET_COL}
    feats = [c for c in raw.columns
             if c not in drop and pd.api.types.is_numeric_dtype(raw[c])]
    X = raw[feats].copy()
    return raw, X, y, feats



#  STEP 2  —  EDA                                                              #

def run_eda(raw: pd.DataFrame, features: list[str]) -> None:
    """Class balance, missingness and per-class feature distributions."""
    sns.set_theme(style="whitegrid")

    # class balance
    fig, ax = plt.subplots(figsize=(7, 4))
    order = [c for c in CLASS_NAMES if c in raw[TARGET_COL].unique()]
    sns.countplot(data=raw, x=TARGET_COL, order=order, hue=TARGET_COL,
                  palette="viridis", legend=False, ax=ax)
    ax.set_title("Class distribution"); ax.tick_params(axis="x", rotation=20)
    for p in ax.patches:
        ax.annotate(int(p.get_height()), (p.get_x()+p.get_width()/2, p.get_height()),
                    ha="center", va="bottom", fontsize=8)
    save_fig(fig, EDA_DIR, "01_class_distribution.png")

    # missingness
    miss = raw[features].isna().mean().sort_values(ascending=False) * 100
    miss = miss[miss > 0]
    if not miss.empty:
        fig, ax = plt.subplots(figsize=(7, max(3, 0.4*len(miss))))
        sns.barplot(x=miss.values, y=miss.index, hue=miss.index,
                    palette="rocket", legend=False, ax=ax)
        ax.set_title("Missing data by taxon"); ax.set_xlabel("% missing")
        save_fig(fig, EDA_DIR, "02_missingness.png")

    # correlation heatmap
    fig, ax = plt.subplots(figsize=(10, 8))
    sns.heatmap(raw[features].corr(), annot=False, cmap="coolwarm", center=0,
                square=True, cbar_kws={"shrink": .7}, ax=ax)
    ax.set_title("Taxon correlation")
    save_fig(fig, EDA_DIR, "03_correlation.png")



#  STEP 3  —  BIOLOGY: which taxa are high in which group                      #

def taxa_group_comparison(raw: pd.DataFrame, features: list[str],
                          target_col: str = TARGET_COL,
                          class_names: tuple = CLASS_NAMES,
                          out_dir: Path = None,
                          eda_dir: Path = None,
                          title: str = "Mean taxon abundance by group") -> pd.DataFrame:
    """
    Per-class mean of each taxon + which class it peaks in; saves table+graph.
    Generalized (target_col/class_names/out_dir/eda_dir) so the same function
    is reused by all three branches (literature/pooled/real), not just main().
    Defaults match the original literature-branch behavior exactly.
    """
    out_dir = out_dir or REPORTS_DIR
    eda_dir = eda_dir or EDA_DIR
    classes = [c for c in class_names if c in raw[target_col].unique()]
    means = raw.groupby(target_col)[features].mean().T[classes]
    table = means.copy()
    table["highest_in"] = means.idxmax(axis=1)
    table.to_csv(out_dir / "taxa_group_comparison.csv")

    # grouped bar chart of every taxon across the groups
    long = means.reset_index().melt(id_vars="index", var_name=target_col,
                                    value_name="mean").rename(columns={"index": "taxon"})
    fig, ax = plt.subplots(figsize=(14, 6))
    sns.barplot(data=long, x="taxon", y="mean", hue=target_col,
                palette="viridis", ax=ax)
    ax.set_title(title)
    ax.set_xlabel(""); ax.tick_params(axis="x", rotation=40)
    ax.legend(title="group", fontsize=8)
    save_fig(fig, eda_dir, "04_taxa_group_comparison.png")
    return table


# --- ties model output back to the published literature review ------------- #
# source: this project's README "Taxonomy involved" section + the LIT_MEANS
# table above, both grounded in the cited 2024-2026 gut-dysbiosis reviews.
# NOT a statistical test -- a qualitative sanity check: does the model
# rediscover the same taxon-class associations the literature reports?
LITERATURE_EXPECTATIONS = {
    "Firmicutes":          "Healthy",
    "Lactobacillus":       "Healthy",
    "Faecalibacterium":    "Healthy",
    "Bifidobacterium":     "Healthy",
    "Akkermansia":         "Healthy",
    "shannon_diversity":   "Healthy",
    "Proteobacteria":      "Endometriosis",
    "Escherichia_coli":    "Endometriosis",
    "Bacteroides":         "Endometriosis",
    "beta_glucuronidase":  "Endometriosis",
    "Prevotella":          "PCOS_Lean",
    "Bacteroidetes":       "PCOS_InsulinResistant",
    "Ruminococcus_gnavus": "PCOS_InsulinResistant",
}


def _normalize_class_label(label: str) -> str:
    """Collapse dataset-specific class names so 5-class/3-class/2-class runs
    can all be checked against the same literature expectations table."""
    label = str(label)
    if label in ("Healthy", "Control"):
        return "Healthy/Control"
    if label.startswith("PCOS"):
        return "PCOS"
    return label


def compare_to_literature(taxa_comparison: pd.DataFrame, out_path: Path,
                          dataset_label: str) -> pd.DataFrame:
    """
    For every taxon this dataset has that also appears in LITERATURE_EXPECTATIONS,
    check whether the class it empirically peaks in (from taxa_group_comparison)
    matches what the cited review reports. Saves a CSV and prints a match count.
    """
    rows = []
    for taxon, expected in LITERATURE_EXPECTATIONS.items():
        if taxon not in taxa_comparison.index:
            continue
        found = taxa_comparison.loc[taxon, "highest_in"]
        match = _normalize_class_label(found) == _normalize_class_label(expected)
        rows.append({"taxon": taxon, "literature_expected_highest_in": expected,
                     "model_found_highest_in": found, "matches_literature": match})
    report = pd.DataFrame(rows)
    if report.empty:
        print(f"[literature-check] {dataset_label}: no overlapping taxa to check")
        return report
    report.to_csv(out_path, index=False)
    n_match = int(report["matches_literature"].sum())
    print(f"[literature-check] {dataset_label}: {n_match}/{len(report)} taxa "
          f"match the published direction (see {out_path.name})")
    return report



#  STEP 4  —  FEATURE ENGINEERING (inside the pipeline => leakage-free)         #

def engineer_features(X: pd.DataFrame) -> pd.DataFrame:
    """Add estrobolome / dysbiosis ratio features (row-wise, so no leakage)."""
    df = X.copy().clip(lower=0)
    have = set(df.columns)

    def has(*c): return all(x in have for x in c)
    def div(a, b): return a / (b + EPS)

    if has("Firmicutes", "Bacteroidetes"):
        df["FB_ratio"] = div(df["Firmicutes"], df["Bacteroidetes"])
    if has("Bacteroides", "Lactobacillus"):
        df["BL_ratio"] = div(df["Bacteroides"], df["Lactobacillus"])
    if has("Faecalibacterium", "Bacteroides"):
        df["Fae_Bact_ratio"] = div(df["Faecalibacterium"], df["Bacteroides"])
    if has("beta_glucuronidase", "Lactobacillus"):
        df["BG_Lacto_ratio"] = div(df["beta_glucuronidase"], df["Lactobacillus"])
    if has("Prevotella", "Bacteroides"):
        df["PB_ratio"] = div(df["Prevotella"], df["Bacteroides"])     # lean-PCOS marker
    if has("Bacteroides", "beta_glucuronidase", "Lactobacillus", "Faecalibacterium"):
        df["dysbiosis_index"] = div(df["Bacteroides"] + df["beta_glucuronidase"],
                                    df["Lactobacillus"] + df["Faecalibacterium"])
    return df.replace([np.inf, -np.inf], np.nan).fillna(0.0)


def build_pipeline(base, strategy: str = "ovo") -> Pipeline:
    """impute -> engineer -> scale -> classifier, all inside one Pipeline."""
    clf = (OneVsOneClassifier(base, n_jobs=N_JOBS) if strategy == "ovo"
           else OneVsRestClassifier(base, n_jobs=N_JOBS) if strategy == "ovr"
           else base)
    pipe = Pipeline([
        ("impute", KNNImputer(n_neighbors=5)),
        ("engineer", FunctionTransformer(engineer_features)),
        ("scale", StandardScaler()),
        ("clf", clf),
    ])
    pipe.set_output(transform="pandas")
    return pipe



#  STEP 5  —  MODELS, SCREEN, TUNE                                              #

def get_models() -> dict:
    """The model zoo — a deliberate mix so we neither under- nor over-fit blindly."""
    m = {
        "LogisticRegression": LogisticRegression(max_iter=2000, random_state=RANDOM_STATE),
        "KNN": KNeighborsClassifier(),
        "GaussianNB": GaussianNB(),
        "DecisionTree": DecisionTreeClassifier(max_depth=6, random_state=RANDOM_STATE),
        "RandomForest": RandomForestClassifier(n_estimators=300, random_state=RANDOM_STATE, n_jobs=N_JOBS),
        "ExtraTrees": ExtraTreesClassifier(n_estimators=300, random_state=RANDOM_STATE, n_jobs=N_JOBS),
        "GradientBoosting": GradientBoostingClassifier(random_state=RANDOM_STATE),
        "AdaBoost": AdaBoostClassifier(random_state=RANDOM_STATE),
        "SVC_RBF": SVC(kernel="rbf", random_state=RANDOM_STATE),
        "MLP": MLPClassifier(hidden_layer_sizes=(64, 32), max_iter=800,
                             early_stopping=True, random_state=RANDOM_STATE),
    }
    return m


def cv_splitter():
    return StratifiedKFold(CV_FOLDS, shuffle=True, random_state=RANDOM_STATE)


def screen_models(X, y) -> pd.DataFrame:
    """One-vs-One CV screen of every model; records the train-vs-CV overfit gap."""
    rows = []
    for name, base in get_models().items():
        pipe = build_pipeline(base, "ovo")
        try:
            cv = cross_val_score(pipe, X, y, cv=cv_splitter(), scoring=SCORING, n_jobs=N_JOBS)
            pipe.fit(X, y)
            train_f1 = f1_score(y, pipe.predict(X), average="macro")
            rows.append({"name": name, "strategy": "ovo",
                         "cv_f1_mean": float(cv.mean()), "cv_f1_std": float(cv.std()),
                         "train_f1": float(train_f1),
                         "overfit_gap": float(train_f1 - cv.mean())})
        except Exception as exc:
            print(f"  ! {name} failed: {exc}")
    return pd.DataFrame(rows).sort_values("cv_f1_mean", ascending=False).reset_index(drop=True)


PARAM_GRIDS = {
    "RandomForest": {"clf__estimator__n_estimators": [200, 400],
                     "clf__estimator__max_depth": [None, 10, 16],
                     "clf__estimator__min_samples_leaf": [1, 3]},
    "ExtraTrees": {"clf__estimator__n_estimators": [200, 400],
                   "clf__estimator__max_depth": [None, 12, 18]},
    "GradientBoosting": {"clf__estimator__n_estimators": [150, 300],
                         "clf__estimator__max_depth": [2, 3],
                         "clf__estimator__learning_rate": [0.05, 0.1]},
    "LogisticRegression": {"clf__estimator__C": [0.1, 1.0, 10.0]},
    "SVC_RBF": {"clf__estimator__C": [1, 10], "clf__estimator__gamma": ["scale", 0.1]},
}


def tune_best(name, base, X, y):
    """GridSearchCV the winner (OvO). Returns (model, params, cv_score)."""
    grid = PARAM_GRIDS.get(name)
    pipe = build_pipeline(base, "ovo")
    if grid is None:
        pipe.fit(X, y)
        return pipe, {}, None
    gs = GridSearchCV(pipe, grid, scoring=SCORING, cv=cv_splitter(), n_jobs=N_JOBS)
    gs.fit(X, y)
    return gs.best_estimator_, gs.best_params_, float(gs.best_score_)



#  STEP 6  —  EVALUATION + CURVES                                              #

def plot_confusion(y_true, y_pred) -> None:
    cm = confusion_matrix(y_true, y_pred)
    fig, ax = plt.subplots(figsize=(6, 5))
    sns.heatmap(cm, annot=True, fmt="d", cmap="Blues",
                xticklabels=CLASS_NAMES, yticklabels=CLASS_NAMES, ax=ax)
    ax.set_xlabel("Predicted"); ax.set_ylabel("True"); ax.set_title("Confusion matrix")
    ax.tick_params(axis="x", rotation=35); ax.tick_params(axis="y", rotation=0)
    save_fig(fig, MODELS_DIR, "confusion_matrix.png")


def plot_learning_curve(model, X, y) -> None:
    sizes, tr, va = learning_curve(model, X, y, cv=CV_FOLDS, scoring=SCORING,
                                   train_sizes=np.linspace(0.2, 1.0, 5),
                                   n_jobs=N_JOBS, random_state=RANDOM_STATE)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(sizes, tr.mean(1), "o-", label="Training")
    ax.plot(sizes, va.mean(1), "s-", label="Cross-val")
    ax.fill_between(sizes, tr.mean(1)-tr.std(1), tr.mean(1)+tr.std(1), alpha=.15)
    ax.fill_between(sizes, va.mean(1)-va.std(1), va.mean(1)+va.std(1), alpha=.15)
    ax.set_xlabel("Training samples"); ax.set_ylabel(SCORING)
    ax.set_title("Learning curve (gap = over-fitting)"); ax.legend()
    save_fig(fig, MODELS_DIR, "learning_curve.png")


def plot_roc(best_base, X_tr, y_tr, X_te, y_te) -> dict:
    """
    One-vs-Rest ROC per class (needs probabilities). We wrap the winning base
    estimator in OvR purely for probability estimates; skips gracefully if the
    model has no predict_proba.
    """
    ovr = build_pipeline(best_base, "ovr")
    ovr.fit(X_tr, y_tr)
    clf = ovr.named_steps["clf"]
    if not hasattr(clf, "predict_proba"):
        return {}
    proba = ovr.predict_proba(X_te)
    y_bin = label_binarize(y_te, classes=list(range(len(CLASS_NAMES))))
    aucs = {}
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    for i, name in enumerate(CLASS_NAMES):
        if y_bin[:, i].sum() == 0:
            continue
        fpr, tpr, _ = roc_curve(y_bin[:, i], proba[:, i])
        a = auc(fpr, tpr); aucs[name] = round(float(a), 3)
        ax.plot(fpr, tpr, label=f"{name} (AUC={a:.2f})")
    ax.plot([0, 1], [0, 1], "k--", alpha=.4)
    ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
    ax.set_title("One-vs-Rest ROC per class"); ax.legend(fontsize=8)
    save_fig(fig, MODELS_DIR, "roc_curves.png")
    return aucs


def plot_feature_importance(model, feat_names) -> None:
    clf = model.named_steps["clf"]
    est = getattr(clf, "estimator", clf)
    imp = None
    if hasattr(est, "feature_importances_"):
        # OvO holds many sub-estimators; average their importances
        subs = getattr(clf, "estimators_", None)
        if subs and hasattr(subs[0], "feature_importances_"):
            imp = np.mean([s.feature_importances_ for s in subs], axis=0)
        else:
            imp = est.feature_importances_
    elif hasattr(est, "coef_"):
        subs = getattr(clf, "estimators_", None)
        if subs and hasattr(subs[0], "coef_"):
            imp = np.mean([np.abs(s.coef_).mean(0) for s in subs], axis=0)
    if imp is None:
        return
    n = min(len(imp), len(feat_names))
    s = pd.Series(imp[:n], index=feat_names[:n]).sort_values()
    fig, ax = plt.subplots(figsize=(7, max(4, 0.4*n)))
    s.plot.barh(ax=ax, color="teal")
    ax.set_title("Feature importance (taxa driving the classification)")
    save_fig(fig, MODELS_DIR, "feature_importance.png")


# --- SHAP: per-class, model-agnostic explanation ---------------------------- #
# Requires `pip install shap`. Reused by all three branches (literature/pooled/
# real) via a shared helper rather than three copies, since the underlying
# preprocessing (impute -> [engineer] -> scale) is identical in shape.

def plot_shap_importance(pipe_ovr, X, feat_names, class_names, out_dir: Path,
                         prefix: str = "shap", background_n: int = 50) -> None:
    """
    Explains an already-fit One-vs-Rest pipeline (built the same way plot_roc()
    builds one, purely for interpretability) with SHAP. Produces one beeswarm
    plot per class plus a combined mean-|SHAP| bar chart. Model-agnostic via
    shap.Explainer's auto-dispatch (linear explainer for LogisticRegression/
    linear SVM, tree explainer for tree ensembles, falls back to a general
    explainer otherwise). Skips gracefully if `shap` isn't installed, or if a
    given class can't be explained, so it never breaks the rest of the run.
    """
    try:
        import shap
    except ImportError:
        print("[shap] package not installed (pip install shap) - skipping SHAP explanation")
        return

    # everything in the pipeline except the final classifier step, already
    # fitted (Pipeline.fit mutates each step's transformer in place), so this
    # reproduces exactly what the classifier sees without re-fitting anything.
    pre = Pipeline(pipe_ovr.steps[:-1])
    X_transformed = pre.transform(X)
    all_feat_names = (list(X_transformed.columns)
                      if hasattr(X_transformed, "columns") else list(feat_names))
    X_arr = np.asarray(X_transformed)

    clf = pipe_ovr.named_steps["clf"]
    estimators = getattr(clf, "estimators_", None) or [clf]

    rng = np.random.default_rng(RANDOM_STATE)
    bg_idx = rng.choice(len(X_arr), size=min(background_n, len(X_arr)), replace=False)
    background = X_arr[bg_idx]

    mean_abs_shap = np.zeros(X_arr.shape[1])
    any_ok = False
    for i, name in enumerate(class_names):
        est = estimators[i] if i < len(estimators) else estimators[0]
        try:
            explainer = shap.Explainer(est, background, feature_names=all_feat_names)
            sv = explainer(X_arr)
        except Exception as exc:
            print(f"  ! SHAP failed for class '{name}': {exc}")
            continue
        any_ok = True
        vals = sv.values if sv.values.ndim == 2 else sv.values[:, :, -1]
        fig = plt.figure(figsize=(7, max(4, 0.3 * len(all_feat_names))))
        try:
            shap.summary_plot(vals, X_arr, feature_names=all_feat_names,
                              show=False, max_display=15)
        except Exception:
            plt.close(fig)
            continue
        plt.title(f"SHAP summary — {name}")
        save_fig(fig, out_dir, f"{prefix}_beeswarm_{name}.png")
        mean_abs_shap += np.abs(vals).mean(axis=0)

    if not any_ok:
        return
    s = pd.Series(mean_abs_shap, index=all_feat_names).sort_values()
    fig, ax = plt.subplots(figsize=(7, max(4, 0.3 * len(all_feat_names))))
    s.plot.barh(ax=ax, color="purple")
    ax.set_title(f"Mean |SHAP| across classes — {prefix}")
    save_fig(fig, out_dir, f"{prefix}_mean_abs_shap.png")


def evaluate(model, X_te, y_te) -> dict:
    y_pred = model.predict(X_te)
    plot_confusion(y_te, y_pred)
    return {"accuracy": accuracy_score(y_te, y_pred),
            "balanced_accuracy": balanced_accuracy_score(y_te, y_pred),
            "f1_macro": f1_score(y_te, y_pred, average="macro"),
            "f1_weighted": f1_score(y_te, y_pred, average="weighted"),
            "report": classification_report(y_te, y_pred, target_names=CLASS_NAMES,
                                            output_dict=True, zero_division=0)}



#  MAIN                                                                        #

def main() -> None:
    ensure_dirs()
    print("================  GD-ML  5-class Gut-Dysbiosis pipeline  ================")

    # 1) data (generate from literature if needed) + load
    raw, X, y, feats = load_data()
    print(f"[load] {len(raw)} samples, {len(feats)} taxa, classes={list(CLASS_NAMES)}")

    # 2) EDA + 3) biology
    run_eda(raw, feats)
    taxa_tbl = taxa_group_comparison(raw, feats)
    print("[biology] taxa peaking per group:")
    print(taxa_tbl["highest_in"].to_string())
    compare_to_literature(taxa_tbl, REPORTS_DIR / "literature_comparison.csv", "literature 5-class")

    # split: held-out test kept aside; CV only on the training part
    X_tr, X_te, y_tr, y_te = train_test_split(
        X, y, test_size=TEST_SIZE, stratify=y, random_state=RANDOM_STATE)

    # 4/5) screen all models (OvO), watch the overfit gap
    board = screen_models(X_tr, y_tr)
    board.to_csv(REPORTS_DIR / "model_leaderboard.csv", index=False)
    print("\n[screen] One-vs-One leaderboard:")
    print(board.to_string(index=False))

    # tune the winner
    best = board.iloc[0]
    base = get_models()[best["name"]]
    model, params, cv_score = tune_best(best["name"], base, X_tr, y_tr)
    print(f"\n[best] {best['name']} (OvO)  tuned_params={params}")

    # 6) evaluate on the untouched test set + all curves
    metrics = evaluate(model, X_te, y_te)
    plot_learning_curve(model, X_tr, y_tr)
    aucs = plot_roc(base, X_tr, y_tr, X_te, y_te)
    feat_names = list(X_tr.columns) + RATIO_FEATURES
    plot_feature_importance(model, feat_names)
    shap_ovr = build_pipeline(base, "ovr")
    shap_ovr.fit(X_tr, y_tr)
    plot_shap_importance(shap_ovr, X_te, feat_names, CLASS_NAMES, MODELS_DIR, prefix="literature")
    print(f"[test] acc={metrics['accuracy']:.3f}  f1_macro={metrics['f1_macro']:.3f}  "
          f"bal_acc={metrics['balanced_accuracy']:.3f}")
    print(f"[test] per-class ROC AUC (OvR): {aucs}")

    # save model + summary
    joblib.dump(model, MODELS_DIR / "best_model.joblib")
    summary = {
        "data_note": "literature-parameterised SIMULATION (not real patient data)",
        "classes": list(CLASS_NAMES),
        "n_samples": int(len(raw)),
        "best_model": {"name": best["name"], "strategy": "ovo", "tuned_params": params,
                       "tuned_cv_f1": None if cv_score is None else round(cv_score, 4),
                       "screen_cv_f1": round(float(best["cv_f1_mean"]), 4),
                       "overfit_gap": round(float(best["overfit_gap"]), 4)},
        "test_metrics": {k: round(float(v), 4) for k, v in metrics.items() if k != "report"},
        "per_class_report": metrics["report"],
        "roc_auc_ovr": aucs,
        "taxa_highest_in": taxa_tbl["highest_in"].to_dict(),
    }
    (REPORTS_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print("\nDone. See results/ for leaderboard, plots, best model and taxonomy table.")




# ==============================================================================
#  OPTIONAL BRANCH — "Pooled Combined Dataset" (synthetic/demo): apply the SAME
#  kind of pipeline to the pooled dataset (Control / Endometriosis / PCOS, from
#  collected_dataset/03_processed_derived/microbiome_processed.csv). This is a
#  self-contained addition: it
#  defines its own config, its own output folders, and its own functions. It
#  does NOT call, modify, or share state with load_data/build_pipeline/main/etc.
#  above, so the literature-simulated 5-class run is completely unaffected.
#
#  Why not just reuse build_pipeline()/engineer_features()? Because this file
#  already has FB_ratio/BL_ratio/... computed upstream AND the taxa are already
#  z-scored per study (batch-corrected) — re-deriving ratios from scaled,
#  sometimes-negative values would be meaningless, so this branch skips
#  engineer_features and goes straight from impute -> scale -> classifier.
# ==============================================================================

POOLED_DATA_CSV = DATA_DIR / "synthetic_demo_pooled_3class.csv"
POOLED_TARGET_COL = "label"                      # already 0/1/2 in the file
POOLED_CLASS_NAMES = ("Control", "Endometriosis", "PCOS")   # label 0,1,2
POOLED_NON_FEATURE_COLS = ("sample_id", "study", "diagnosis",
                              "sample_type", "country", POOLED_TARGET_COL)

POOLED_EDA_DIR = RESULTS_DIR / "pooled_eda"
POOLED_MODELS_DIR = RESULTS_DIR / "pooled_models"
POOLED_REPORTS_DIR = RESULTS_DIR / "pooled_reports"


def ensure_pooled_dirs() -> None:
    for d in (POOLED_EDA_DIR, POOLED_MODELS_DIR, POOLED_REPORTS_DIR):
        d.mkdir(parents=True, exist_ok=True)


def load_pooled_data(path: Path = POOLED_DATA_CSV):
    """Read the pooled SYNTHETIC/DEMO Control/Endo/PCOS CSV; return raw df, X, y, feats."""
    if not path.exists():
        raise FileNotFoundError(
            f"Expected synthetic/demo dataset at {path}. Copy "
            f"collected_dataset/03_processed_derived/microbiome_processed.csv "
            f"(NOTE: this is synthetic/demo, not real 16S data) "
            f"into {DATA_DIR} first."
        )
    raw = pd.read_csv(path)
    y = raw[POOLED_TARGET_COL].to_numpy(dtype=int)
    feats = [c for c in raw.columns
             if c not in POOLED_NON_FEATURE_COLS and pd.api.types.is_numeric_dtype(raw[c])]
    X = raw[feats].copy()
    return raw, X, y, feats


def run_pooled_eda(raw: pd.DataFrame, features: list[str]) -> None:
    """Class balance + missingness + correlation, mirroring run_eda() but for the synthetic/demo pooled data."""
    sns.set_theme(style="whitegrid")

    fig, ax = plt.subplots(figsize=(6, 4))
    order = [i for i in range(len(POOLED_CLASS_NAMES))]
    counts = pd.Series(raw[POOLED_TARGET_COL]).value_counts().reindex(order, fill_value=0)
    ax.bar([POOLED_CLASS_NAMES[i] for i in order], counts.values, color="teal")
    ax.set_title("Class distribution — pooled combined dataset (synthetic/demo)")
    ax.tick_params(axis="x", rotation=15)
    for i, v in enumerate(counts.values):
        ax.annotate(int(v), (i, v), ha="center", va="bottom", fontsize=8)
    save_fig(fig, POOLED_EDA_DIR, "01_class_distribution.png")

    miss = raw[features].isna().mean().sort_values(ascending=False) * 100
    miss = miss[miss > 0]
    if not miss.empty:
        fig, ax = plt.subplots(figsize=(7, max(3, 0.4 * len(miss))))
        sns.barplot(x=miss.values, y=miss.index, hue=miss.index,
                    palette="rocket", legend=False, ax=ax)
        ax.set_title("Missing data by feature — pooled combined dataset (synthetic/demo)")
        ax.set_xlabel("% missing")
        save_fig(fig, POOLED_EDA_DIR, "02_missingness.png")

    fig, ax = plt.subplots(figsize=(10, 8))
    sns.heatmap(raw[features].corr(), annot=False, cmap="coolwarm", center=0,
                square=True, cbar_kws={"shrink": .7}, ax=ax)
    ax.set_title("Feature correlation — pooled combined dataset (synthetic/demo)")
    save_fig(fig, POOLED_EDA_DIR, "03_correlation.png")


def build_pooled_pipeline(base, strategy: str = "ovo") -> Pipeline:
    """impute -> scale -> classifier (no engineer_features; ratios already exist)."""
    clf = (OneVsOneClassifier(base, n_jobs=N_JOBS) if strategy == "ovo"
           else OneVsRestClassifier(base, n_jobs=N_JOBS) if strategy == "ovr"
           else base)
    pipe = Pipeline([
        ("impute", KNNImputer(n_neighbors=5)),
        ("scale", StandardScaler()),
        ("clf", clf),
    ])
    pipe.set_output(transform="pandas")
    return pipe


def screen_pooled_models(X, y) -> pd.DataFrame:
    """Same CV screen as screen_models(), but using build_pooled_pipeline()."""
    rows = []
    for name, base in get_models().items():
        pipe = build_pooled_pipeline(base)
        try:
            cv = cross_val_score(pipe, X, y, cv=cv_splitter(), scoring=SCORING, n_jobs=N_JOBS)
            pipe.fit(X, y)
            train_f1 = f1_score(y, pipe.predict(X), average="macro")
            rows.append({"name": name, "cv_f1_mean": float(cv.mean()),
                         "cv_f1_std": float(cv.std()), "train_f1": float(train_f1),
                         "overfit_gap": float(train_f1 - cv.mean())})
        except Exception as exc:
            print(f"  ! {name} failed on pooled combined dataset: {exc}")
    return pd.DataFrame(rows).sort_values("cv_f1_mean", ascending=False).reset_index(drop=True)


def tune_pooled_best(name, base, X, y):
    """GridSearchCV the winner using build_pooled_pipeline(). Returns (model, params, cv_score)."""
    grid = PARAM_GRIDS.get(name)
    pipe = build_pooled_pipeline(base)
    if grid is None:
        pipe.fit(X, y)
        return pipe, {}, None
    gs = GridSearchCV(pipe, grid, scoring=SCORING, cv=cv_splitter(), n_jobs=N_JOBS)
    gs.fit(X, y)
    return gs.best_estimator_, gs.best_params_, float(gs.best_score_)


def plot_confusion_pooled(y_true, y_pred) -> None:
    cm = confusion_matrix(y_true, y_pred)
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    sns.heatmap(cm, annot=True, fmt="d", cmap="Blues",
                xticklabels=POOLED_CLASS_NAMES, yticklabels=POOLED_CLASS_NAMES, ax=ax)
    ax.set_xlabel("Predicted"); ax.set_ylabel("True")
    ax.set_title("Confusion matrix — pooled combined dataset (synthetic/demo)")
    save_fig(fig, POOLED_MODELS_DIR, "confusion_matrix.png")


def plot_learning_curve_pooled(model, X, y) -> None:
    sizes, tr, va = learning_curve(model, X, y, cv=CV_FOLDS, scoring=SCORING,
                                   train_sizes=np.linspace(0.2, 1.0, 5),
                                   n_jobs=N_JOBS, random_state=RANDOM_STATE)
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(sizes, tr.mean(1), "o-", label="Training")
    ax.plot(sizes, va.mean(1), "s-", label="Cross-val")
    ax.fill_between(sizes, tr.mean(1) - tr.std(1), tr.mean(1) + tr.std(1), alpha=.15)
    ax.fill_between(sizes, va.mean(1) - va.std(1), va.mean(1) + va.std(1), alpha=.15)
    ax.set_xlabel("Training samples"); ax.set_ylabel(SCORING)
    ax.set_title("Learning curve — pooled combined dataset (synthetic/demo)"); ax.legend()
    save_fig(fig, POOLED_MODELS_DIR, "learning_curve.png")


def plot_roc_pooled(best_base, X_tr, y_tr, X_te, y_te) -> dict:
    ovr = Pipeline([
        ("impute", KNNImputer(n_neighbors=5)),
        ("scale", StandardScaler()),
        ("clf", OneVsRestClassifier(best_base, n_jobs=N_JOBS)),
    ])
    ovr.fit(X_tr, y_tr)
    clf = ovr.named_steps["clf"]
    if not hasattr(clf, "predict_proba"):
        return {}
    proba = ovr.predict_proba(X_te)
    y_bin = label_binarize(y_te, classes=list(range(len(POOLED_CLASS_NAMES))))
    aucs = {}
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    for i, name in enumerate(POOLED_CLASS_NAMES):
        if y_bin[:, i].sum() == 0:
            continue
        fpr, tpr, _ = roc_curve(y_bin[:, i], proba[:, i])
        a = auc(fpr, tpr); aucs[name] = round(float(a), 3)
        ax.plot(fpr, tpr, label=f"{name} (AUC={a:.2f})")
    ax.plot([0, 1], [0, 1], "k--", alpha=.4)
    ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
    ax.set_title("One-vs-Rest ROC — pooled combined dataset (synthetic/demo)"); ax.legend(fontsize=8)
    save_fig(fig, POOLED_MODELS_DIR, "roc_curves.png")
    return aucs


def plot_feature_importance_pooled(model, feat_names) -> None:
    clf = model.named_steps["clf"]
    est = getattr(clf, "estimator", clf)
    imp = None
    if hasattr(est, "feature_importances_"):
        subs = getattr(clf, "estimators_", None)
        if subs and hasattr(subs[0], "feature_importances_"):
            imp = np.mean([s.feature_importances_ for s in subs], axis=0)
        else:
            imp = est.feature_importances_
    elif hasattr(est, "coef_"):
        subs = getattr(clf, "estimators_", None)
        if subs and hasattr(subs[0], "coef_"):
            imp = np.mean([np.abs(s.coef_).mean(0) for s in subs], axis=0)
    if imp is None:
        return
    n = min(len(imp), len(feat_names))
    s = pd.Series(imp[:n], index=feat_names[:n]).sort_values()
    fig, ax = plt.subplots(figsize=(7, max(4, 0.4 * n)))
    s.plot.barh(ax=ax, color="darkorange")
    ax.set_title("Feature importance — pooled combined dataset (synthetic/demo)")
    save_fig(fig, POOLED_MODELS_DIR, "feature_importance.png")


def evaluate_pooled(model, X_te, y_te) -> dict:
    y_pred = model.predict(X_te)
    plot_confusion_pooled(y_te, y_pred)
    return {"accuracy": accuracy_score(y_te, y_pred),
            "balanced_accuracy": balanced_accuracy_score(y_te, y_pred),
            "f1_macro": f1_score(y_te, y_pred, average="macro"),
            "f1_weighted": f1_score(y_te, y_pred, average="weighted"),
            "report": classification_report(y_te, y_pred, target_names=POOLED_CLASS_NAMES,
                                            output_dict=True, zero_division=0)}


def run_pooled_pipeline() -> None:
    """
    Entry point for the pooled SYNTHETIC/DEMO dataset (Control/Endometriosis/PCOS).
    NOTE: despite living under collected_dataset/, this is NOT real 16S-derived
    data — see the DATA HONESTY comment above and ../README.md. It is a second
    synthetic dataset, kept fully separate from main(): own data file, own
    output folders, own leaderboard/model/summary files — never overwrites the
    literature-simulated 5-class results produced by main().
    """
    ensure_pooled_dirs()
    print("\n============  Pooled Combined Dataset — 3-class pipeline  ============")

    raw, X, y, feats = load_pooled_data()
    print(f"[load] {len(raw)} samples, {len(feats)} features, "
          f"classes={list(POOLED_CLASS_NAMES)}")

    run_pooled_eda(raw, feats)
    pooled_taxa_tbl = taxa_group_comparison(
        raw, [f for f in feats if f in raw.columns and f not in RATIO_FEATURES],
        target_col="diagnosis", class_names=POOLED_CLASS_NAMES,
        out_dir=POOLED_REPORTS_DIR, eda_dir=POOLED_EDA_DIR,
        title="Mean taxon abundance by group — pooled combined dataset")
    compare_to_literature(pooled_taxa_tbl, POOLED_REPORTS_DIR / "literature_comparison.csv",
                          "pooled combined dataset")

    X_tr, X_te, y_tr, y_te = train_test_split(
        X, y, test_size=TEST_SIZE, stratify=y, random_state=RANDOM_STATE)

    board = screen_pooled_models(X_tr, y_tr)
    board.to_csv(POOLED_REPORTS_DIR / "model_leaderboard.csv", index=False)
    print("\n[screen] leaderboard (pooled combined dataset (synthetic/demo)):")
    print(board.to_string(index=False))

    best = board.iloc[0]
    base = get_models()[best["name"]]
    model, params, cv_score = tune_pooled_best(best["name"], base, X_tr, y_tr)
    print(f"\n[best] {best['name']} (OvO, pooled combined dataset (synthetic/demo))  tuned_params={params}")

    metrics = evaluate_pooled(model, X_te, y_te)
    plot_learning_curve_pooled(model, X_tr, y_tr)
    aucs = plot_roc_pooled(base, X_tr, y_tr, X_te, y_te)
    plot_feature_importance_pooled(model, feats)
    shap_ovr = build_pooled_pipeline(base, "ovr")
    shap_ovr.fit(X_tr, y_tr)
    plot_shap_importance(shap_ovr, X_te, feats, POOLED_CLASS_NAMES, POOLED_MODELS_DIR, prefix="pooled")
    print(f"[test] acc={metrics['accuracy']:.3f}  f1_macro={metrics['f1_macro']:.3f}  "
          f"bal_acc={metrics['balanced_accuracy']:.3f}")
    print(f"[test] per-class ROC AUC (OvR): {aucs}")

    joblib.dump(model, POOLED_MODELS_DIR / "best_model.joblib")
    summary = {
        "data_note": "SYNTHETIC/DEMO pooled data (Control/Endometriosis/PCOS), "
                     "NOT real 16S-derived taxa — derived from a harmonised "
                     "placeholder (see 2026-07-06_MROP_work/README.md and "
                     "collected_dataset/DATA_DICTIONARY.md). Real accessions "
                     "(01_real_16S_collected/) still need FASTQ + QIIME2/DADA2 "
                     "processing to produce real taxa tables.",
        "classes": list(POOLED_CLASS_NAMES),
        "n_samples": int(len(raw)),
        "taxa_highest_in": pooled_taxa_tbl["highest_in"].to_dict(),
        "best_model": {"name": best["name"], "strategy": "ovo", "tuned_params": params,
                       "tuned_cv_f1": None if cv_score is None else round(cv_score, 4),
                       "screen_cv_f1": round(float(best["cv_f1_mean"]), 4),
                       "overfit_gap": round(float(best["overfit_gap"]), 4)},
        "test_metrics": {k: round(float(v), 4) for k, v in metrics.items() if k != "report"},
        "per_class_report": metrics["report"],
        "roc_auc_ovr": aucs,
    }
    (POOLED_REPORTS_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print("\nDone. See results/pooled_* for leaderboard, plots, best model and summary.")


# ==============================================================================
#  THIRD BRANCH — genuinely REAL 16S-derived data (PRJNA1145097, endometriosis
#  stool study, Kommagani lab). FASTQ downloaded via SRA Toolkit, denoised with
#  QIIME2/DADA2, classified against SILVA 138, converted via qiime2_to_pipeline.py.
#  Labels (Control/Endometriosis) were inferred from the study's own H/E sample-
#  name prefixes (Kommagani_H## = Control, Kommagani_E## = Endometriosis) since
#  the public SraRunTable has no explicit disease column — this mapping is a
#  high-confidence inference from the lab's naming convention, not an officially
#  documented field, so it's worth a sanity-check against the source publication
#  before treating it as ground truth. n=50 (31 Control / 19 Endometriosis) is
#  small — CV scores here will be noisy; treat results as preliminary/pilot, not
#  a definitive benchmark. Raw taxa are relative abundances (0-100 scale, not
#  z-scored), same scale as the literature-simulated data, so this branch reuses
#  build_pipeline()/engineer_features()/screen_models()/tune_best() as-is rather
#  than duplicating them — only the plotting/output-path functions are new,
#  because those hardcode the literature run's MODELS_DIR/EDA_DIR.
# ==============================================================================

REAL_DATA_CSV = DATA_DIR / "PRJNA1145097_real_taxa_labeled.csv"
REAL_CLASS_NAMES = ("Control", "Endometriosis")
REAL_LABEL_MAP = {name: i for i, name in enumerate(REAL_CLASS_NAMES)}
REAL_LEAKAGE_COLS = ("sample_id", "study", "sample_type", "country")
REAL_UNMEASURABLE_COLS = ("beta_glucuronidase",)  # 100% missing: not measurable from 16S

REAL_EDA_DIR = RESULTS_DIR / "real_eda"
REAL_MODELS_DIR = RESULTS_DIR / "real_models"
REAL_REPORTS_DIR = RESULTS_DIR / "real_reports"


def ensure_real_dirs() -> None:
    for d in (REAL_EDA_DIR, REAL_MODELS_DIR, REAL_REPORTS_DIR):
        d.mkdir(parents=True, exist_ok=True)


def load_real_data(path: Path = REAL_DATA_CSV):
    """
    Read the real, QIIME2/DADA2-derived PRJNA1145097 taxa table; return raw df, X, y, feats.
    If run_picrust2_PRJNA1145097.sh has been run, it produces a
    "*_with_GUS.csv" sibling file with a real (PICRUSt2-predicted, not measured)
    beta_glucuronidase value instead of all-NaN -- prefer that file
    automatically if present, so beta_glucuronidase stops being dropped once
    it actually has data. Any column that's still 100% missing (rather than a
    hardcoded list) is dropped, so this adapts automatically either way.
    """
    gus_path = path.with_name(path.stem + "_with_GUS.csv")
    if gus_path.exists():
        path = gus_path
    if not path.exists():
        raise FileNotFoundError(
            f"Expected real taxa table at {path}. Run collected_dataset/"
            f"04_processing_scripts/run_PRJNA1145097.sh end-to-end first."
        )
    raw = pd.read_csv(path)
    raw[TARGET_COL] = raw[TARGET_COL].astype(str).str.strip()
    raw = raw[raw[TARGET_COL].isin(REAL_LABEL_MAP)].copy()

    y = raw[TARGET_COL].map(REAL_LABEL_MAP).to_numpy(dtype=int)
    all_missing_cols = {c for c in raw.columns if raw[c].isna().all()}
    drop = set(REAL_LEAKAGE_COLS) | all_missing_cols | {TARGET_COL}
    feats = [c for c in raw.columns
             if c not in drop and pd.api.types.is_numeric_dtype(raw[c])]
    X = raw[feats].copy()
    return raw, X, y, feats


def plot_confusion_real(y_true, y_pred) -> None:
    cm = confusion_matrix(y_true, y_pred)
    fig, ax = plt.subplots(figsize=(5, 4.5))
    sns.heatmap(cm, annot=True, fmt="d", cmap="Blues",
                xticklabels=REAL_CLASS_NAMES, yticklabels=REAL_CLASS_NAMES, ax=ax)
    ax.set_xlabel("Predicted"); ax.set_ylabel("True")
    ax.set_title("Confusion matrix — REAL data (PRJNA1145097, n=50)")
    save_fig(fig, REAL_MODELS_DIR, "confusion_matrix.png")


def plot_roc_real(best_base, X_tr, y_tr, X_te, y_te) -> dict:
    ovr = build_pipeline(best_base, "ovr")
    ovr.fit(X_tr, y_tr)
    clf = ovr.named_steps["clf"]
    if not hasattr(clf, "predict_proba"):
        return {}
    proba = ovr.predict_proba(X_te)
    y_bin = label_binarize(y_te, classes=list(range(len(REAL_CLASS_NAMES))))
    aucs = {}
    fig, ax = plt.subplots(figsize=(6, 5))
    for i, name in enumerate(REAL_CLASS_NAMES):
        col = y_bin[:, 0] if y_bin.shape[1] == 1 and i == 1 else (y_bin[:, i] if y_bin.shape[1] > 1 else 1 - y_bin[:, 0])
        if col.sum() == 0:
            continue
        fpr, tpr, _ = roc_curve(col, proba[:, i])
        a = auc(fpr, tpr); aucs[name] = round(float(a), 3)
        ax.plot(fpr, tpr, label=f"{name} (AUC={a:.2f})")
    ax.plot([0, 1], [0, 1], "k--", alpha=.4)
    ax.set_xlabel("False positive rate"); ax.set_ylabel("True positive rate")
    ax.set_title("ROC — REAL data (PRJNA1145097)"); ax.legend(fontsize=8)
    save_fig(fig, REAL_MODELS_DIR, "roc_curves.png")
    return aucs


def plot_feature_importance_real(model, feat_names) -> None:
    clf = model.named_steps["clf"]
    est = getattr(clf, "estimator", clf)
    imp = None
    if hasattr(est, "feature_importances_"):
        subs = getattr(clf, "estimators_", None)
        imp = (np.mean([s.feature_importances_ for s in subs], axis=0)
               if subs and hasattr(subs[0], "feature_importances_") else est.feature_importances_)
    elif hasattr(est, "coef_"):
        subs = getattr(clf, "estimators_", None)
        if subs and hasattr(subs[0], "coef_"):
            imp = np.mean([np.abs(s.coef_).mean(0) for s in subs], axis=0)
        else:
            imp = np.abs(est.coef_).mean(0)
    if imp is None:
        return
    n = min(len(imp), len(feat_names))
    s = pd.Series(imp[:n], index=feat_names[:n]).sort_values()
    fig, ax = plt.subplots(figsize=(7, max(4, 0.4 * n)))
    s.plot.barh(ax=ax, color="crimson")
    ax.set_title("Feature importance — REAL data (PRJNA1145097)")
    save_fig(fig, REAL_MODELS_DIR, "feature_importance.png")


def evaluate_real(model, X_te, y_te) -> dict:
    y_pred = model.predict(X_te)
    plot_confusion_real(y_te, y_pred)
    return {"accuracy": accuracy_score(y_te, y_pred),
            "balanced_accuracy": balanced_accuracy_score(y_te, y_pred),
            "f1_macro": f1_score(y_te, y_pred, average="macro"),
            "f1_weighted": f1_score(y_te, y_pred, average="weighted"),
            "report": classification_report(y_te, y_pred, target_names=REAL_CLASS_NAMES,
                                            output_dict=True, zero_division=0)}


def run_real_pipeline() -> None:
    """
    Entry point for the genuinely REAL data (PRJNA1145097, n=50). Fully separate
    from main() and run_pooled_pipeline(): own data file, own output folders,
    own leaderboard/model/summary — never overwrites the other two runs.
    """
    ensure_real_dirs()
    print("\n============  REAL DATA — PRJNA1145097 Control vs Endometriosis (n=50)  ============")
    print("[note] small n (31 Control / 19 Endometriosis) -> treat as pilot results, not a final benchmark")

    raw, X, y, feats = load_real_data()
    print(f"[load] {len(raw)} samples, {len(feats)} features, classes={list(REAL_CLASS_NAMES)}")

    real_taxa_tbl = taxa_group_comparison(
        raw, feats, target_col=TARGET_COL, class_names=REAL_CLASS_NAMES,
        out_dir=REAL_REPORTS_DIR, eda_dir=REAL_EDA_DIR,
        title="Mean taxon abundance by group — REAL data (PRJNA1145097)")
    compare_to_literature(real_taxa_tbl, REAL_REPORTS_DIR / "literature_comparison.csv", "REAL data (PRJNA1145097)")

    X_tr, X_te, y_tr, y_te = train_test_split(
        X, y, test_size=TEST_SIZE, stratify=y, random_state=RANDOM_STATE)

    board = screen_models(X_tr, y_tr)
    board.to_csv(REAL_REPORTS_DIR / "model_leaderboard.csv", index=False)
    print("\n[screen] leaderboard (REAL data):")
    print(board.to_string(index=False))

    best = board.iloc[0]
    base = get_models()[best["name"]]
    model, params, cv_score = tune_best(best["name"], base, X_tr, y_tr)
    print(f"\n[best] {best['name']} (OvO, REAL data)  tuned_params={params}")

    metrics = evaluate_real(model, X_te, y_te)
    aucs = plot_roc_real(base, X_tr, y_tr, X_te, y_te)
    plot_feature_importance_real(model, feats + RATIO_FEATURES)
    shap_ovr = build_pipeline(base, "ovr")
    shap_ovr.fit(X_tr, y_tr)
    plot_shap_importance(shap_ovr, X_te, feats, REAL_CLASS_NAMES, REAL_MODELS_DIR, prefix="real")
    print(f"[test] acc={metrics['accuracy']:.3f}  f1_macro={metrics['f1_macro']:.3f}  "
          f"bal_acc={metrics['balanced_accuracy']:.3f}")
    print(f"[test] per-class ROC AUC (OvR): {aucs}")

    joblib.dump(model, REAL_MODELS_DIR / "best_model.joblib")
    summary = {
        "data_note": "GENUINELY REAL 16S-derived data: PRJNA1145097 (Kommagani lab, "
                     "endometriosis stool study), processed FASTQ->QIIME2/DADA2->SILVA "
                     "138 taxonomy by this project. diagnosis labels inferred from "
                     "H/E sample-name prefixes (high-confidence but not an official "
                     "metadata field) -- verify against the source publication before "
                     "citing as ground truth. n=50 is small; results are preliminary.",
        "classes": list(REAL_CLASS_NAMES),
        "n_samples": int(len(raw)),
        "taxa_highest_in": real_taxa_tbl["highest_in"].to_dict(),
        "class_counts": {k: int(v) for k, v in raw[TARGET_COL].value_counts().items()},
        "best_model": {"name": best["name"], "strategy": "ovo", "tuned_params": params,
                       "tuned_cv_f1": None if cv_score is None else round(cv_score, 4),
                       "screen_cv_f1": round(float(best["cv_f1_mean"]), 4),
                       "overfit_gap": round(float(best["overfit_gap"]), 4)},
        "test_metrics": {k: round(float(v), 4) for k, v in metrics.items() if k != "report"},
        "per_class_report": metrics["report"],
        "roc_auc_ovr": aucs,
    }
    (REAL_REPORTS_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print("\nDone. See results/real_* for leaderboard, plots, best model and summary.")


if __name__ == "__main__":
    main()                # literature-simulated 5-class run (unchanged)
    run_pooled_pipeline()   # pooled SYNTHETIC/DEMO 3-class run (additive only, NOT real data)
    run_real_pipeline()        # NEW: genuinely REAL 16S-derived data, PRJNA1145097 (additive only)
