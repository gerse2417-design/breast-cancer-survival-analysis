"""Pre-specified multivariable Cox models and diagnostics."""

from __future__ import annotations

import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from scipy import stats
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.tools.tools import add_constant


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
TABLE_DIR = ROOT / "outputs" / "tables"
FIGURE_DIR = ROOT / "outputs" / "figures"
RESULT_PATH = TABLE_DIR / "multivariable_cox_results.csv"
FOREST_PATH = FIGURE_DIR / "multivariable_cox_forest.png"

COMMON_CATEGORICAL = {
    "race": ["White", "Black", "Other (American Indian/AK Native, Asian/Pacific Islander)"],
    "marital_status": ["Married (including common law)", "Single (never married)", "Divorced", "Widowed", "Separated"],
    "grade": [1, 2, 3, 4],
    "estrogen_status": ["Positive", "Negative"],
    "progesterone_status": ["Positive", "Negative"],
}
MODEL_SPECS = {
    "Model A": {
        "continuous": {"age": (5.0, "per 5 raw age units")},
        "categorical": {**COMMON_CATEGORICAL, "overall_stage": ["IIA", "IIB", "IIIA", "IIIB", "IIIC"]},
        "description": "Overall-stage-centred adjustment model",
    },
    "Model B": {
        "continuous": {
            "age": (5.0, "per 5 raw age units"),
            "tumor_size": (10.0, "per 10 raw tumor-size units"),
            "regional_nodes_examined": (5.0, "per 5 examined nodes"),
        },
        "categorical": {
            **COMMON_CATEGORICAL,
            "n_stage": ["N1", "N2", "N3"],
            "a_stage": ["Regional", "Distant"],
        },
        "description": "Component model using tumour size, N stage and A stage",
    },
}
COLUMN_MAP = {"grade": "grade_ordinal"}


def cramers_v(a: pd.Series, b: pd.Series) -> float:
    table = pd.crosstab(a, b)
    chi2 = stats.chi2_contingency(table, correction=False)[0]
    return float(np.sqrt(chi2 / (table.to_numpy().sum() * min(table.shape[0]-1, table.shape[1]-1))))


def variable_overlap_diagnostics(df: pd.DataFrame) -> pd.DataFrame:
    grade_map_counts = df.groupby("differentiation").grade_ordinal.nunique()
    rows = [
        {"variable_pair": "tumor_size vs t_stage", "measure": "Spearman rho", "value": stats.spearmanr(df.tumor_size, df.t_stage.map({"T1":1,"T2":2,"T3":3,"T4":4})).statistic,
         "interpretation": "Size and T stage overlap; not entered together."},
        {"variable_pair": "regional_nodes_positive vs node_positive_ratio", "measure": "Spearman rho", "value": stats.spearmanr(df.regional_nodes_positive, df.node_positive_ratio).statistic,
         "interpretation": "Numerator and ratio overlap; not entered together."},
        {"variable_pair": "regional_nodes_positive vs n_stage", "measure": "Spearman rho", "value": stats.spearmanr(df.regional_nodes_positive, df.n_stage.map({"N1":1,"N2":2,"N3":3})).statistic,
         "interpretation": "Positive-node count and N stage overlap; Model B uses N stage only."},
        {"variable_pair": "node_positive_ratio vs n_stage", "measure": "Spearman rho", "value": stats.spearmanr(df.node_positive_ratio, df.n_stage.map({"N1":1,"N2":2,"N3":3})).statistic,
         "interpretation": "Node ratio and N stage overlap; Model B uses N stage only."},
        {"variable_pair": "differentiation vs grade", "measure": "one-to-one mapping", "value": float((grade_map_counts == 1).all() and df.groupby("grade_ordinal").differentiation.nunique().eq(1).all()),
         "interpretation": "Exact one-to-one mapping; models use grade only."},
        {"variable_pair": "a_stage vs overall_stage", "measure": "Cramer's V", "value": cramers_v(df.a_stage, df.overall_stage),
         "interpretation": "Disease-extent information overlaps; variables are separated across models."},
    ]
    return pd.DataFrame(rows)


def make_design(df: pd.DataFrame, spec: dict) -> tuple[pd.DataFrame, dict[str, dict]]:
    design = df[["survival_months", "event"]].copy()
    metadata: dict[str, dict] = {}
    for variable, (scale, unit) in spec["continuous"].items():
        term = f"{variable}_scaled"
        design[term] = df[variable] / scale
        metadata[term] = {"variable": variable, "level": unit, "reference": "", "unit": unit}
    for requested, levels in spec["categorical"].items():
        source = COLUMN_MAP.get(requested, requested)
        categorical = pd.Categorical(df[source], categories=levels, ordered=True)
        dummies = pd.get_dummies(categorical, prefix=requested, prefix_sep="__", drop_first=True, dtype=float)
        design = pd.concat([design, dummies], axis=1)
        for term, level in zip(dummies.columns, levels[1:]):
            metadata[term] = {"variable": requested, "level": str(level), "reference": str(levels[0]), "unit": f"versus {levels[0]}"}
    return design, metadata


def calculate_vif(design: pd.DataFrame, model_name: str) -> pd.DataFrame:
    x = add_constant(design.drop(columns=["survival_months", "event"]).astype(float), has_constant="add")
    rows = []
    for i, term in enumerate(x.columns):
        if term == "const":
            continue
        rows.append({"model": model_name, "term": term, "vif": float(variance_inflation_factor(x.to_numpy(), i))})
    return pd.DataFrame(rows)


def fit_model(df: pd.DataFrame, model_name: str, spec: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict, CoxPHFitter]:
    design, metadata = make_design(df, spec)
    cph = CoxPHFitter().fit(design, "survival_months", "event")
    summary = cph.summary.reset_index().rename(columns={"covariate": "term"})
    summary.insert(0, "model", model_name)
    summary["variable"] = summary.term.map(lambda t: metadata[t]["variable"])
    summary["level"] = summary.term.map(lambda t: metadata[t]["level"])
    summary["reference"] = summary.term.map(lambda t: metadata[t]["reference"])
    summary["unit_interpretation"] = summary.term.map(lambda t: metadata[t]["unit"])
    result = summary.rename(columns={
        "exp(coef)": "hazard_ratio", "exp(coef) lower 95%": "ci_lower_95",
        "exp(coef) upper 95%": "ci_upper_95", "p": "p_value",
    })[["model","term","variable","level","reference","unit_interpretation","coef","hazard_ratio","ci_lower_95","ci_upper_95","p_value"]]

    ph = proportional_hazard_test(cph, design, time_transform="rank").summary.reset_index().rename(columns={"index":"term", "p":"ph_p_value"})
    ph.insert(0, "model", model_name)
    ph["ph_p_value_fdr_bh"] = multipletests(ph.ph_p_value, method="fdr_bh")[1]
    ph["violates_ph_fdr_0_05"] = ph.ph_p_value_fdr_bh < .05

    delta = cph.compute_residuals(design, kind="delta_beta")
    deviance = cph.compute_residuals(design, kind="deviance")["deviance"]
    influence = pd.DataFrame({
        "model": model_name, "row_index": design.index,
        "max_abs_delta_beta": delta.abs().max(axis=1).reindex(design.index),
        "deviance_residual": deviance.reindex(design.index),
    })
    threshold = 2 / np.sqrt(len(design))
    influence["delta_beta_flag"] = influence.max_abs_delta_beta > threshold
    influence["large_deviance_flag"] = influence.deviance_residual.abs() > 3

    k = len(cph.params_); events = int(design.event.sum())
    metrics = {
        "model": model_name, "description": spec["description"], "n": len(design), "events": events,
        "parameters": k, "log_likelihood": float(cph.log_likelihood_), "partial_aic": float(cph.AIC_partial_),
        "partial_bic_events": float(-2*cph.log_likelihood_ + k*np.log(events)),
        "concordance_index": float(cph.concordance_index_),
        "likelihood_ratio_chi2": float(cph.log_likelihood_ratio_test().test_statistic),
        "likelihood_ratio_p": float(cph.log_likelihood_ratio_test().p_value),
        "ph_violating_terms_fdr": int(ph.violates_ph_fdr_0_05.sum()),
        "delta_beta_flagged_rows": int(influence.delta_beta_flag.sum()),
        "large_deviance_rows": int(influence.large_deviance_flag.sum()),
    }
    return result, ph, influence, metrics, cph


def create_forest_plot(results: pd.DataFrame) -> None:
    models = list(MODEL_SPECS)
    fig, axes = plt.subplots(1, 2, figsize=(15, 11), sharex=False)
    for ax, model in zip(axes, models):
        plot = results[results.model == model].copy().iloc[::-1].reset_index(drop=True)
        labels = plot.apply(lambda r: f"{r.variable}: {r.level}", axis=1).map(lambda x: "\n".join(textwrap.wrap(x, 38)))
        y = np.arange(len(plot))
        ax.errorbar(plot.hazard_ratio, y,
                    xerr=[plot.hazard_ratio-plot.ci_lower_95, plot.ci_upper_95-plot.hazard_ratio],
                    fmt="o", color="#2878A4", ecolor="#7A9EAF", capsize=2.5)
        ax.axvline(1, color="#555555", linestyle="--", linewidth=1.1)
        ax.set_xscale("log"); ax.set_yticks(y, labels); ax.set_xlabel("Adjusted hazard ratio (log scale)")
        ax.set_title(model); ax.grid(axis="x", alpha=.2)
    fig.suptitle("Pre-specified multivariable Cox models")
    fig.tight_layout(); FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FOREST_PATH, dpi=180, bbox_inches="tight"); plt.close(fig)


def run_multivariable_analysis() -> dict:
    df = pd.read_csv(DATA_PATH)
    results_all, ph_all, influence_all, metrics_all, vif_all = [], [], [], [], []
    for model_name, spec in MODEL_SPECS.items():
        design, _ = make_design(df, spec)
        vif_all.append(calculate_vif(design, model_name))
        results, ph, influence, metrics, _ = fit_model(df, model_name, spec)
        results_all.append(results); ph_all.append(ph); influence_all.append(influence); metrics_all.append(metrics)
    results = pd.concat(results_all, ignore_index=True)
    ph = pd.concat(ph_all, ignore_index=True)
    influence = pd.concat(influence_all, ignore_index=True)
    vif = pd.concat(vif_all, ignore_index=True)
    metrics = pd.DataFrame(metrics_all)
    overlap = variable_overlap_diagnostics(df)
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    results.to_csv(RESULT_PATH, index=False, encoding="utf-8-sig")
    ph.to_csv(TABLE_DIR / "cox_ph_assumption_tests.csv", index=False, encoding="utf-8-sig")
    vif.to_csv(TABLE_DIR / "cox_vif_diagnostics.csv", index=False, encoding="utf-8-sig")
    metrics.to_csv(TABLE_DIR / "cox_model_comparison.csv", index=False, encoding="utf-8-sig")
    influence.sort_values(["model","max_abs_delta_beta"], ascending=[True,False]).to_csv(TABLE_DIR / "cox_influence_diagnostics.csv", index=False, encoding="utf-8-sig")
    overlap.to_csv(TABLE_DIR / "variable_overlap_diagnostics.csv", index=False, encoding="utf-8-sig")
    create_forest_plot(results)
    return {"results": results, "ph": ph, "vif": vif, "metrics": metrics, "influence": influence, "overlap": overlap}


if __name__ == "__main__":
    output = run_multivariable_analysis()
    print(output["metrics"].to_string(index=False))
