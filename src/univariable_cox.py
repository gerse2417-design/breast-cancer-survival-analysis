"""Univariable Cox proportional-hazards analyses for pre-specified candidates."""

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


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
OUTPUT_PATH = ROOT / "outputs" / "tables" / "univariable_cox_results.csv"
FOREST_PATH = ROOT / "outputs" / "figures" / "univariable_cox_forest.png"

# scale is the increase represented by one model unit.
CONTINUOUS = {
    "age": (5.0, "per 5 raw age units"),
    "tumor_size": (10.0, "per 10 raw tumor-size units"),
    "regional_nodes_examined": (5.0, "per 5 examined nodes"),
    "regional_nodes_positive": (5.0, "per 5 positive nodes"),
    "node_positive_ratio": (0.1, "per 0.10 increase"),
}

CATEGORICAL = {
    "race": ["White", "Black", "Other (American Indian/AK Native, Asian/Pacific Islander)"],
    "marital_status": ["Married (including common law)", "Single (never married)", "Divorced", "Widowed", "Separated"],
    "t_stage": ["T1", "T2", "T3", "T4"],
    "n_stage": ["N1", "N2", "N3"],
    "overall_stage": ["IIA", "IIB", "IIIA", "IIIB", "IIIC"],
    "differentiation": ["Well differentiated", "Moderately differentiated", "Poorly differentiated", "Undifferentiated; anaplastic"],
    "grade": [1, 2, 3, 4],
    "a_stage": ["Regional", "Distant"],
    "estrogen_status": ["Positive", "Negative"],
    "progesterone_status": ["Positive", "Negative"],
    "hormone_receptor_group": ["Positive/Positive", "Positive/Negative", "Negative/Positive", "Negative/Negative"],
}
COLUMN_MAP = {"grade": "grade_ordinal"}


def _sparse_warning(n: int, events: int) -> str:
    if n < 30 or events < 10:
        return f"Sparse category: n={n}, events={events}; estimate may be unstable."
    return ""


def fit_continuous(df: pd.DataFrame, variable: str, scale: float, unit_label: str) -> dict:
    model = df[["survival_months", "event", variable]].dropna().copy()
    model[variable] = model[variable] / scale
    cph = CoxPHFitter().fit(model, "survival_months", "event")
    row = cph.summary.loc[variable]
    ph_p = float(proportional_hazard_test(cph, model, time_transform="rank").summary.loc[variable, "p"])
    return {
        "variable": variable, "source_column": variable, "variable_type": "continuous",
        "level": unit_label, "reference": "", "is_reference": False,
        "n": int(len(model)), "events": int(model.event.sum()), "non_events": int((model.event == 0).sum()),
        "hazard_ratio": float(row["exp(coef)"]),
        "ci_lower_95": float(row["exp(coef) lower 95%"]), "ci_upper_95": float(row["exp(coef) upper 95%"]),
        "p_value": float(row["p"]), "global_lrt_p_value": float(cph.log_likelihood_ratio_test().p_value),
        "ph_test_p_value": ph_p, "scale": scale, "unit_interpretation": unit_label,
        "warning": "Raw measurement unit should be confirmed from the source data dictionary." if variable in {"age", "tumor_size"} else "",
    }


def fit_categorical(df: pd.DataFrame, requested: str, levels: list) -> list[dict]:
    source = COLUMN_MAP.get(requested, requested)
    data = df[["survival_months", "event", source]].dropna().copy()
    data[source] = pd.Categorical(data[source], categories=levels, ordered=True)
    dummies = pd.get_dummies(data[source], prefix=requested, drop_first=True, dtype=float)
    model = pd.concat([data[["survival_months", "event"]], dummies], axis=1)
    cph = CoxPHFitter().fit(model, "survival_months", "event")
    global_p = float(cph.log_likelihood_ratio_test().p_value)
    ph = proportional_hazard_test(cph, model, time_transform="rank").summary
    counts = data.groupby(source, observed=False).event.agg(["size", "sum"])
    reference = levels[0]
    rows = [{
        "variable": requested, "source_column": source, "variable_type": "categorical",
        "level": str(reference), "reference": str(reference), "is_reference": True,
        "n": int(counts.loc[reference, "size"]), "events": int(counts.loc[reference, "sum"]),
        "non_events": int(counts.loc[reference, "size"] - counts.loc[reference, "sum"]),
        "hazard_ratio": 1.0, "ci_lower_95": 1.0, "ci_upper_95": 1.0,
        "p_value": np.nan, "global_lrt_p_value": global_p, "ph_test_p_value": np.nan,
        "scale": np.nan, "unit_interpretation": f"reference={reference}",
        "warning": _sparse_warning(int(counts.loc[reference, "size"]), int(counts.loc[reference, "sum"])),
    }]
    for level, term in zip(levels[1:], dummies.columns):
        result = cph.summary.loc[term]
        n, events = int(counts.loc[level, "size"]), int(counts.loc[level, "sum"])
        rows.append({
            "variable": requested, "source_column": source, "variable_type": "categorical",
            "level": str(level), "reference": str(reference), "is_reference": False,
            "n": n, "events": events, "non_events": n-events,
            "hazard_ratio": float(result["exp(coef)"]),
            "ci_lower_95": float(result["exp(coef) lower 95%"]), "ci_upper_95": float(result["exp(coef) upper 95%"]),
            "p_value": float(result["p"]), "global_lrt_p_value": global_p,
            "ph_test_p_value": float(ph.loc[term, "p"]), "scale": np.nan,
            "unit_interpretation": f"versus {reference}", "warning": _sparse_warning(n, events),
        })
    return rows


def create_forest_plot(results: pd.DataFrame) -> None:
    plot = results[~results.is_reference].copy()
    plot["label"] = plot.apply(
        lambda r: f"{r.variable}: {r.level}" if r.variable_type == "categorical" else f"{r.variable}: {r.unit_interpretation}", axis=1
    )
    plot["label"] = plot.label.map(lambda x: "\n".join(textwrap.wrap(x, 48)))
    plot = plot.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(plot))
    fig, ax = plt.subplots(figsize=(12, max(10, .42*len(plot))))
    colors = np.where(plot.warning.fillna("").ne(""), "#C8553D", "#2878A4")
    for i, row in plot.iterrows():
        ax.errorbar(row.hazard_ratio, i,
                    xerr=[[row.hazard_ratio-row.ci_lower_95], [row.ci_upper_95-row.hazard_ratio]],
                    fmt="o", color=colors[i], ecolor=colors[i], capsize=2.5, markersize=5)
    ax.axvline(1, color="#555555", linestyle="--", linewidth=1.2)
    ax.set_xscale("log"); ax.set_yticks(y, plot.label); ax.set_xlabel("Univariable hazard ratio (log scale)")
    ax.set_title("Univariable Cox proportional-hazards models")
    ax.grid(axis="x", alpha=.2); fig.tight_layout(); FOREST_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FOREST_PATH, dpi=180, bbox_inches="tight"); plt.close(fig)


def run_univariable_cox() -> pd.DataFrame:
    df = pd.read_csv(DATA_PATH)
    rows = [fit_continuous(df, variable, scale, label) for variable, (scale, label) in CONTINUOUS.items()]
    for variable, levels in CATEGORICAL.items():
        rows.extend(fit_categorical(df, variable, levels))
    results = pd.DataFrame(rows)
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(OUTPUT_PATH, index=False, encoding="utf-8-sig")
    create_forest_plot(results)
    return results


if __name__ == "__main__":
    result = run_univariable_cox()
    print(result[~result.is_reference][["variable", "level", "hazard_ratio", "ci_lower_95", "ci_upper_95", "p_value", "warning"]].to_string(index=False))
