"""Leakage-resistant optional survival modelling with scikit-survival."""

from __future__ import annotations

import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.inspection import permutation_importance
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold, cross_val_score, train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sksurv.ensemble import RandomSurvivalForest
from sksurv.linear_model import CoxPHSurvivalAnalysis, CoxnetSurvivalAnalysis
from sksurv.metrics import concordance_index_censored, cumulative_dynamic_auc, integrated_brier_score
from sksurv.util import Surv


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
MODEL_DIR = ROOT / "outputs" / "models"
TABLE_DIR = ROOT / "outputs" / "tables"
RANDOM_STATE = 20260714

CONTINUOUS = ["age", "tumor_size", "regional_nodes_examined"]
CATEGORICAL = [
    "race", "marital_status", "n_stage", "grade_ordinal", "a_stage",
    "estrogen_status", "progesterone_status",
]
FEATURES = CONTINUOUS + CATEGORICAL


def make_preprocessor() -> ColumnTransformer:
    return ColumnTransformer([
        ("continuous", StandardScaler(), CONTINUOUS),
        ("categorical", OneHotEncoder(drop="first", handle_unknown="ignore", sparse_output=False), CATEGORICAL),
    ], remainder="drop", verbose_feature_names_out=False)


def grouped_train_test_split(df: pd.DataFrame):
    # There is no patient identifier. Identical full records receive one group id
    # so the known duplicate cannot leak across train/test.
    fingerprint_columns = [c for c in df.columns if c != "unnamed_3"]
    groups = pd.util.hash_pandas_object(df[fingerprint_columns], index=False).astype(str)
    group_frame = pd.DataFrame({"group": groups, "event": df.event}).drop_duplicates("group")
    train_groups, test_groups = train_test_split(
        group_frame.group, test_size=.20, random_state=RANDOM_STATE,
        stratify=group_frame.event,
    )
    train_mask, test_mask = groups.isin(set(train_groups)), groups.isin(set(test_groups))
    return df.loc[train_mask].copy(), df.loc[test_mask].copy(), groups.loc[train_mask], groups.loc[test_mask]


def make_y(df: pd.DataFrame) -> np.ndarray:
    return Surv.from_arrays(event=df.event.astype(bool), time=df.survival_months.astype(float))


def survival_probability_matrix(model: Pipeline, x: pd.DataFrame, times: np.ndarray) -> np.ndarray:
    functions = model.predict_survival_function(x)
    return np.vstack([fn(times) for fn in functions])


def evaluate_model(name: str, model: Pipeline, x_test: pd.DataFrame, y_train, y_test, times: np.ndarray) -> dict:
    risk = model.predict(x_test)
    c_index = concordance_index_censored(y_test["event"], y_test["time"], risk)[0]
    auc_values, mean_auc = cumulative_dynamic_auc(y_train, y_test, risk, times)
    survival = survival_probability_matrix(model, x_test, times)
    ibs = integrated_brier_score(y_train, y_test, survival, times)
    row = {
        "model": name, "test_concordance_index": float(c_index),
        "mean_time_dependent_auc": float(mean_auc), "integrated_brier_score": float(ibs),
        "evaluation_times_months": ",".join(f"{t:.1f}" for t in times),
    }
    for time, auc in zip(times, auc_values):
        row[f"auc_{int(round(time))}_months"] = float(auc)
    return row


def coefficient_importance(name: str, pipeline: Pipeline) -> pd.DataFrame:
    names = pipeline.named_steps["preprocess"].get_feature_names_out()
    coef = np.asarray(pipeline.named_steps["model"].coef_)
    if coef.ndim == 2:
        coef = coef[:, -1]
    return pd.DataFrame({
        "model": name, "feature": names, "importance_type": "standardized coefficient",
        "importance": coef, "absolute_importance": np.abs(coef),
    }).sort_values("absolute_importance", ascending=False)


def run_survival_ml() -> dict:
    df = pd.read_csv(DATA_PATH)
    train, test, train_groups, test_groups = grouped_train_test_split(df)
    x_train, x_test = train[FEATURES], test[FEATURES]
    y_train, y_test = make_y(train), make_y(test)

    cv_object = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=RANDOM_STATE)
    cv_splits = list(cv_object.split(x_train, train.event, groups=train_groups))

    regular = Pipeline([
        ("preprocess", make_preprocessor()),
        ("model", CoxPHSurvivalAnalysis(alpha=0.0)),
    ])
    regular_cv = cross_val_score(regular, x_train, y_train, cv=cv_splits, scoring=None, n_jobs=1)
    regular.fit(x_train, y_train)

    penalized_search = GridSearchCV(
        Pipeline([
            ("preprocess", make_preprocessor()),
            ("model", CoxnetSurvivalAnalysis(fit_baseline_model=True, max_iter=100000)),
        ]),
        param_grid={
            "model__alphas": [[a] for a in [0.001, 0.01, 0.1, 1.0]],
            "model__l1_ratio": [0.05, 0.5, 0.95],
        },
        cv=cv_splits, scoring=None, n_jobs=1, refit=True,
    )
    penalized_search.fit(x_train, y_train)
    penalized = penalized_search.best_estimator_

    rsf_search = GridSearchCV(
        Pipeline([
            ("preprocess", make_preprocessor()),
            ("model", RandomSurvivalForest(n_estimators=200, random_state=RANDOM_STATE, n_jobs=1)),
        ]),
        param_grid={
            "model__min_samples_leaf": [5, 15],
            "model__max_features": ["sqrt", 0.7],
            "model__max_depth": [None, 8],
        },
        cv=cv_splits, scoring=None, n_jobs=1, refit=True,
    )
    rsf_search.fit(x_train, y_train)
    rsf = rsf_search.best_estimator_

    # Use evaluation times strictly inside test follow-up and supported by train.
    upper = min(float(train.survival_months.max()), float(test.survival_months.max())) - 1
    lower = max(12.0, float(test.survival_months.min()) + 1)
    times = np.linspace(lower, min(96.0, upper), 20)

    evaluations = []
    for name, model, cv_score in [
        ("Cox PH", regular, regular_cv.mean()),
        ("Penalized Cox", penalized, penalized_search.best_score_),
        ("Random Survival Forest", rsf, rsf_search.best_score_),
    ]:
        row = evaluate_model(name, model, x_test, y_train, y_test, times)
        row["cv_concordance_index_mean"] = float(cv_score)
        evaluations.append(row)
    evaluation = pd.DataFrame(evaluations)

    importance_frames = [coefficient_importance("Cox PH", regular), coefficient_importance("Penalized Cox", penalized)]
    permutation = permutation_importance(
        rsf, x_train, y_train, scoring=None, n_repeats=10, random_state=RANDOM_STATE, n_jobs=1,
    )
    rsf_importance = pd.DataFrame({
        "model": "Random Survival Forest", "feature": FEATURES,
        "importance_type": "training permutation concordance decrease",
        "importance": permutation.importances_mean,
        "absolute_importance": np.abs(permutation.importances_mean),
        "importance_std": permutation.importances_std,
    }).sort_values("absolute_importance", ascending=False)
    importance_frames.append(rsf_importance)
    importance = pd.concat(importance_frames, ignore_index=True)

    split_summary = {
        "random_state": RANDOM_STATE, "grouping": "full-record fingerprint; identical records kept in one split",
        "features": FEATURES, "outcomes_excluded_from_features": ["survival_months", "event"],
        "train_n": len(train), "train_events": int(train.event.sum()),
        "test_n": len(test), "test_events": int(test.event.sum()),
        "duplicate_fingerprint_groups": int(df.duplicated([c for c in df.columns if c != "unnamed_3"]).sum()),
        "test_evaluated_once_after_tuning": True,
        "penalized_best_params": penalized_search.best_params_,
        "rsf_best_params": rsf_search.best_params_,
    }

    MODEL_DIR.mkdir(parents=True, exist_ok=True); TABLE_DIR.mkdir(parents=True, exist_ok=True)
    joblib.dump(regular, MODEL_DIR / "cox_ph_pipeline.joblib")
    joblib.dump(penalized, MODEL_DIR / "penalized_cox_pipeline.joblib")
    joblib.dump(rsf, MODEL_DIR / "random_survival_forest_pipeline.joblib")
    (MODEL_DIR / "survival_ml_metadata.json").write_text(json.dumps(split_summary, ensure_ascii=False, indent=2), encoding="utf-8")
    evaluation.to_csv(TABLE_DIR / "survival_ml_evaluation.csv", index=False, encoding="utf-8-sig")
    importance.to_csv(TABLE_DIR / "survival_ml_feature_importance.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(penalized_search.cv_results_).to_csv(TABLE_DIR / "penalized_cox_cv_results.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(rsf_search.cv_results_).to_csv(TABLE_DIR / "rsf_cv_results.csv", index=False, encoding="utf-8-sig")
    return {"evaluation": evaluation, "importance": importance, "metadata": split_summary}


if __name__ == "__main__":
    output = run_survival_ml()
    print(output["evaluation"].to_string(index=False))
    print(json.dumps(output["metadata"], ensure_ascii=False, indent=2))
