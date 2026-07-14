"""Descriptive exploratory analysis without hypothesis testing."""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
TABLE_DIR = ROOT / "outputs" / "tables"
FIGURE_DIR = ROOT / "outputs" / "figures"

CONTINUOUS = [
    "age", "survival_months", "tumor_size", "regional_nodes_examined",
    "regional_nodes_positive", "node_positive_ratio",
]
CATEGORICAL = [
    "race", "marital_status", "t_stage", "n_stage", "overall_stage",
    "differentiation", "grade_ordinal", "a_stage", "estrogen_status",
    "progesterone_status", "hormone_receptor_group", "age_group", "status",
]


def save_table(df: pd.DataFrame, name: str, index: bool = False) -> None:
    TABLE_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(TABLE_DIR / name, index=index, encoding="utf-8-sig")


def load_data() -> pd.DataFrame:
    return pd.read_csv(DATA_PATH)


def create_tables(df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    cohort = pd.DataFrame({
        "metric": ["patients", "events", "censored", "event_rate_pct"],
        "value": [len(df), int(df.event.sum()), int((df.event == 0).sum()), 100 * df.event.mean()],
    })
    status = df.status.value_counts().rename_axis("status").reset_index(name="n")
    status["pct"] = 100 * status.n / len(df)

    continuous = df[CONTINUOUS].describe(percentiles=[.01, .25, .5, .75, .99]).T.reset_index(names="variable")
    by_status = df.groupby("status")[CONTINUOUS].agg(["count", "mean", "std", "median", "min", "max"])
    by_status.columns = [f"{v}_{stat}" for v, stat in by_status.columns]
    by_status = by_status.reset_index()

    cat_rows = []
    cat_status_rows = []
    for variable in CATEGORICAL:
        counts = df[variable].value_counts(dropna=False)
        for level, n in counts.items():
            cat_rows.append({"variable": variable, "level": level, "n": n, "pct": 100*n/len(df)})
        grouped = df.groupby(variable, dropna=False).event.agg(["count", "sum", "mean"]).reset_index()
        for _, row in grouped.iterrows():
            cat_status_rows.append({
                "variable": variable, "level": row[variable], "n": int(row["count"]),
                "events": int(row["sum"]), "event_rate_pct": 100*row["mean"],
            })
    categorical = pd.DataFrame(cat_rows)
    categorical_by_status = pd.DataFrame(cat_status_rows)

    correlation = df[CONTINUOUS].corr(method="spearman")

    outlier_rows = []
    for variable in CONTINUOUS:
        q1, q3 = df[variable].quantile([.25, .75])
        iqr = q3-q1
        lower, upper = q1-1.5*iqr, q3+1.5*iqr
        outlier_rows.append({
            "variable": variable, "q1": q1, "q3": q3, "iqr": iqr,
            "lower_fence": lower, "upper_fence": upper,
            "outside_iqr_fence_n": int(((df[variable] < lower) | (df[variable] > upper)).sum()),
        })
    outliers = pd.DataFrame(outlier_rows)
    sparse = categorical[categorical.n < 50].copy()

    stage_rows = []
    for variable in ["t_stage", "n_stage", "overall_stage"]:
        summary = df.groupby(variable).agg(
            n=("event", "size"), events=("event", "sum"),
            event_rate_pct=("event", lambda x: 100*x.mean()),
            observed_survival_median=("survival_months", "median"),
            observed_survival_q1=("survival_months", lambda x: x.quantile(.25)),
            observed_survival_q3=("survival_months", lambda x: x.quantile(.75)),
        ).reset_index(names="level")
        summary.insert(0, "variable", variable)
        stage_rows.append(summary)
    stage_summary = pd.concat(stage_rows, ignore_index=True)

    tables = {
        "cohort_summary.csv": cohort,
        "status_distribution.csv": status,
        "continuous_summary.csv": continuous,
        "continuous_by_status.csv": by_status,
        "categorical_distribution.csv": categorical,
        "categorical_event_rates.csv": categorical_by_status,
        "correlation_spearman.csv": correlation,
        "outlier_summary.csv": outliers,
        "sparse_categories.csv": sparse,
        "stage_descriptive_summary.csv": stage_summary,
    }
    for name, table in tables.items():
        save_table(table, name, index=name == "correlation_spearman.csv")
    return tables


def create_figures(df: pd.DataFrame, tables: dict[str, pd.DataFrame]) -> None:
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    sns.set_theme(style="whitegrid", context="notebook")
    alive_dead = {"Alive": "#3A7CA5", "Dead": "#C8553D"}

    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    order = ["Alive", "Dead"]
    sns.countplot(data=df, x="status", order=order, hue="status", palette=alive_dead, legend=False, ax=ax)
    for patch in ax.patches:
        n = int(patch.get_height()); ax.annotate(f"{n:,}\n({100*n/len(df):.1f}%)", (patch.get_x()+patch.get_width()/2, n), ha="center", va="bottom")
    ax.set(title="Observation status", xlabel="Status", ylabel="Patients")
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "status_distribution.png", dpi=180); plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    sns.histplot(df, x="survival_months", bins=24, hue="status", palette=alive_dead, element="step", alpha=.35, ax=ax)
    ax.axvline(df.survival_months.median(), color="#555555", linestyle="--", label=f"Overall median={df.survival_months.median():.0f}")
    ax.set(title="Observed follow-up time", xlabel="Survival months", ylabel="Patients"); ax.legend()
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "followup_distribution.png", dpi=180); plt.close(fig)

    plot_vars = ["age", "tumor_size", "regional_nodes_examined", "regional_nodes_positive", "node_positive_ratio"]
    labels = ["Age", "Tumor size", "Nodes examined", "Nodes positive", "Node-positive ratio"]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5)); axes = axes.flat
    for ax, var, label in zip(axes, plot_vars, labels):
        sns.histplot(df, x=var, bins=25, color="#3A7CA5", ax=ax)
        ax.set_title(label); ax.set_xlabel("")
    axes[-1].axis("off")
    fig.suptitle("Continuous-variable distributions"); fig.tight_layout(); fig.savefig(FIGURE_DIR / "continuous_distributions.png", dpi=180); plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    for ax, var, order in zip(axes, ["t_stage", "n_stage", "overall_stage"], [["T1","T2","T3","T4"], ["N1","N2","N3"], ["IIA","IIB","IIIA","IIIB","IIIC"]]):
        sns.countplot(df, x=var, order=order, color="#3A7CA5", ax=ax)
        ax.set_title(var.replace("_", " ").title()); ax.set_xlabel(""); ax.tick_params(axis="x", rotation=25)
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "stage_distributions.png", dpi=180); plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    grade_order = [1,2,3,4]
    sns.countplot(df, x="grade_ordinal", order=grade_order, color="#3A7CA5", ax=axes[0])
    diff_order = ["Well differentiated", "Moderately differentiated", "Poorly differentiated", "Undifferentiated; anaplastic"]
    sns.countplot(df, y="differentiation", order=diff_order, color="#3A7CA5", ax=axes[1])
    axes[0].set_title("Grade ordinal"); axes[1].set_title("Differentiation"); fig.tight_layout(); fig.savefig(FIGURE_DIR / "grade_differentiation_distribution.png", dpi=180); plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    for ax, var in zip(axes, ["estrogen_status", "progesterone_status", "hormone_receptor_group"]):
        sns.countplot(df, x=var, color="#3A7CA5", ax=ax)
        ax.set_title(var.replace("_", " ").title()); ax.set_xlabel(""); ax.tick_params(axis="x", rotation=30)
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "hormone_receptor_distribution.png", dpi=180); plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5)); axes = axes.flat
    for ax, var in zip(axes, ["age", "tumor_size", "regional_nodes_examined", "regional_nodes_positive", "node_positive_ratio"]):
        sns.boxplot(df, x="status", y=var, order=["Alive", "Dead"], hue="status", palette=alive_dead, legend=False, showfliers=False, ax=ax)
        ax.set_title(var.replace("_", " ").title()); ax.set_xlabel("")
    axes[-1].axis("off")
    fig.suptitle("Continuous variables by observation status (fliers hidden)"); fig.tight_layout(); fig.savefig(FIGURE_DIR / "continuous_by_status.png", dpi=180); plt.close(fig)

    selected = tables["categorical_event_rates.csv"]
    selected = selected[selected.variable.isin(["t_stage", "n_stage", "overall_stage", "grade_ordinal", "estrogen_status", "progesterone_status"])]
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5)); axes=axes.flat
    for ax, variable in zip(axes, selected.variable.unique()):
        part = selected[selected.variable == variable]
        sns.barplot(part, x="level", y="event_rate_pct", color="#C8553D", ax=ax)
        ax.set_title(variable.replace("_", " ").title()); ax.set_xlabel(""); ax.set_ylabel("Observed event rate (%)"); ax.tick_params(axis="x", rotation=25)
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "categorical_event_rates.png", dpi=180); plt.close(fig)

    corr = tables["correlation_spearman.csv"]
    fig, ax = plt.subplots(figsize=(8, 6.5))
    sns.heatmap(corr, annot=True, fmt=".2f", cmap="vlag", center=0, vmin=-1, vmax=1, square=True, ax=ax)
    ax.set_title("Spearman correlation among numeric variables")
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "correlation_heatmap.png", dpi=180); plt.close(fig)

    stage = tables["stage_descriptive_summary.csv"]
    fig, axes = plt.subplots(3, 2, figsize=(11, 11))
    for row, variable in enumerate(["t_stage", "n_stage", "overall_stage"]):
        part = stage[stage.variable == variable]
        sns.barplot(part, x="level", y="event_rate_pct", color="#C8553D", ax=axes[row,0])
        sns.barplot(part, x="level", y="observed_survival_median", color="#3A7CA5", ax=axes[row,1])
        axes[row,0].set(title=f"{variable}: observed event rate", xlabel="", ylabel="Event rate (%)")
        axes[row,1].set(title=f"{variable}: median observed time", xlabel="", ylabel="Months")
    fig.tight_layout(); fig.savefig(FIGURE_DIR / "stage_event_and_observed_time.png", dpi=180); plt.close(fig)


def run_eda() -> dict:
    df = load_data()
    tables = create_tables(df)
    create_figures(df, tables)
    return {"rows": len(df), "events": int(df.event.sum()), "tables": len(tables), "figures": len(list(FIGURE_DIR.glob("*.png")))}


if __name__ == "__main__":
    print(run_eda())
