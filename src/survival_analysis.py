"""Kaplan-Meier and log-rank analyses without Cox regression."""

from __future__ import annotations

from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from lifelines import KaplanMeierFitter
from lifelines.plotting import add_at_risk_counts
from lifelines.statistics import logrank_test, multivariate_logrank_test
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
FIGURE_DIR = ROOT / "outputs" / "figures"
TABLE_DIR = ROOT / "outputs" / "tables"
LOGRANK_PATH = TABLE_DIR / "logrank_results.csv"
SUMMARY_PATH = TABLE_DIR / "km_group_summary.csv"

GROUPS = {
    "t_stage": "t_stage",
    "n_stage": "n_stage",
    "overall_stage": "overall_stage",
    "a_stage": "a_stage",
    "grade": "grade_ordinal",
    "differentiation": "differentiation",
    "estrogen_status": "estrogen_status",
    "progesterone_status": "progesterone_status",
    "hormone_receptor_group": "hormone_receptor_group",
    "age_group": "age_group",
}

ORDERS = {
    "t_stage": ["T1", "T2", "T3", "T4"],
    "n_stage": ["N1", "N2", "N3"],
    "overall_stage": ["IIA", "IIB", "IIIA", "IIIB", "IIIC"],
    "a_stage": ["Regional", "Distant"],
    "grade": [1, 2, 3, 4],
    "differentiation": ["Well differentiated", "Moderately differentiated", "Poorly differentiated", "Undifferentiated; anaplastic"],
    "estrogen_status": ["Positive", "Negative"],
    "progesterone_status": ["Positive", "Negative"],
    "hormone_receptor_group": ["Positive/Positive", "Positive/Negative", "Negative/Positive", "Negative/Negative"],
    "age_group": ["<40", "40-49", "50-59", "60-69", "70+"],
}


def _label(variable: str, value: object) -> str:
    if variable == "grade":
        return f"Grade {int(value)}"
    if variable == "differentiation":
        return {
            "Well differentiated": "Well",
            "Moderately differentiated": "Moderate",
            "Poorly differentiated": "Poor",
            "Undifferentiated; anaplastic": "Undifferentiated",
        }[str(value)]
    return str(value)


def _at_risk_at(kmf: KaplanMeierFitter, time: float) -> int:
    event_table = kmf.event_table
    eligible = event_table.index[event_table.index <= time]
    if len(eligible) == 0:
        return int(event_table.at_risk.iloc[0])
    row_time = eligible[-1]
    return int(event_table.loc[row_time, "at_risk"] - event_table.loc[row_time, "removed"])


def fit_group_summaries(df: pd.DataFrame, horizon: int = 60) -> pd.DataFrame:
    rows = []
    analyses = {"overall": None, **GROUPS}
    for analysis, source in analyses.items():
        levels = ["All"] if source is None else [x for x in ORDERS[analysis] if x in set(df[source].dropna())]
        for level in levels:
            group = df if source is None else df[df[source] == level]
            kmf = KaplanMeierFitter().fit(group.survival_months, group.event)
            median = kmf.median_survival_time_
            at_risk = _at_risk_at(kmf, horizon)
            survival_horizon = float(kmf.predict(horizon)) if at_risk >= 10 and group.survival_months.max() >= horizon else np.nan
            rows.append({
                "analysis": analysis, "source_column": source or "all", "group": _label(analysis, level) if analysis != "overall" else "All",
                "n": int(len(group)), "events": int(group.event.sum()), "censored": int((group.event == 0).sum()),
                "median_survival_months": np.nan if np.isinf(median) else float(median),
                f"at_risk_{horizon}_months": at_risk,
                f"survival_probability_{horizon}_months": survival_horizon,
                "max_observed_months": int(group.survival_months.max()),
            })
    return pd.DataFrame(rows)


def run_logrank_tests(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for analysis, source in GROUPS.items():
        clean = df[["survival_months", "event", source]].dropna()
        levels = [x for x in ORDERS[analysis] if x in set(clean[source])]
        global_result = multivariate_logrank_test(clean.survival_months, clean[source], clean.event)
        rows.append({
            "analysis": analysis, "test_type": "global", "group_1": "All groups", "group_2": "",
            "n_groups": len(levels), "test_statistic": float(global_result.test_statistic),
            "degrees_of_freedom": len(levels)-1, "p_value": float(global_result.p_value),
            "p_value_adjusted": float(global_result.p_value), "adjustment": "none",
        })

        if len(levels) >= 3 and global_result.p_value < .05:
            pair_rows = []
            for level_1, level_2 in combinations(levels, 2):
                g1, g2 = clean[clean[source] == level_1], clean[clean[source] == level_2]
                result = logrank_test(g1.survival_months, g2.survival_months, g1.event, g2.event)
                pair_rows.append({
                    "analysis": analysis, "test_type": "pairwise",
                    "group_1": _label(analysis, level_1), "group_2": _label(analysis, level_2),
                    "n_groups": 2, "test_statistic": float(result.test_statistic),
                    "degrees_of_freedom": 1, "p_value": float(result.p_value),
                })
            adjusted = multipletests([row["p_value"] for row in pair_rows], method="holm")[1]
            for row, p_adjusted in zip(pair_rows, adjusted):
                row.update({"p_value_adjusted": float(p_adjusted), "adjustment": "Holm within analysis"})
                rows.append(row)
    results = pd.DataFrame(rows)
    results["significant_0_05"] = results.p_value_adjusted < .05
    return results


def plot_overall(df: pd.DataFrame) -> None:
    kmf = KaplanMeierFitter(label="All patients").fit(df.survival_months, df.event)
    fig, ax = plt.subplots(figsize=(8.5, 6.5))
    kmf.plot_survival_function(ax=ax, ci_show=True, color="#2878A4", linewidth=2)
    add_at_risk_counts(kmf, ax=ax, rows_to_show=["At risk"], ypos=-.25)
    ax.set(title="Kaplan–Meier survival estimate: all patients", xlabel="Months", ylabel="Survival probability", ylim=(0, 1.02))
    ax.grid(alpha=.2); fig.subplots_adjust(bottom=.23); fig.savefig(FIGURE_DIR / "km_overall.png", dpi=180, bbox_inches="tight"); plt.close(fig)


def plot_group(df: pd.DataFrame, analysis: str, source: str, global_p: float) -> None:
    levels = [x for x in ORDERS[analysis] if x in set(df[source].dropna())]
    palette = sns.color_palette("colorblind", len(levels))
    fig, ax = plt.subplots(figsize=(9.5, 7.3))
    fitters = []
    for color, level in zip(palette, levels):
        group = df[df[source] == level]
        label = f"{_label(analysis, level)} (n={len(group)}, events={int(group.event.sum())})"
        kmf = KaplanMeierFitter(label=label).fit(group.survival_months, group.event)
        kmf.plot_survival_function(ax=ax, ci_show=True, color=color, linewidth=1.9)
        fitters.append(kmf)
    add_at_risk_counts(*fitters, ax=ax, rows_to_show=["At risk"], ypos=-.25)
    ax.set(title=f"Kaplan–Meier survival by {analysis}\nGlobal log-rank p={global_p:.3g}", xlabel="Months", ylabel="Survival probability", ylim=(0, 1.02))
    ax.grid(alpha=.2); ax.legend(fontsize=8, loc="lower left")
    fig.subplots_adjust(bottom=.27); fig.savefig(FIGURE_DIR / f"km_{analysis}.png", dpi=180, bbox_inches="tight"); plt.close(fig)


def run_survival_analysis() -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(DATA_PATH)
    FIGURE_DIR.mkdir(parents=True, exist_ok=True); TABLE_DIR.mkdir(parents=True, exist_ok=True)
    summaries = fit_group_summaries(df)
    tests = run_logrank_tests(df)
    summaries.to_csv(SUMMARY_PATH, index=False, encoding="utf-8-sig")
    tests.to_csv(LOGRANK_PATH, index=False, encoding="utf-8-sig")
    sns.set_theme(style="whitegrid", context="notebook")
    plot_overall(df)
    global_ps = tests[tests.test_type == "global"].set_index("analysis").p_value
    for analysis, source in GROUPS.items():
        plot_group(df, analysis, source, float(global_ps[analysis]))
    return summaries, tests


if __name__ == "__main__":
    summary, tests = run_survival_analysis()
    print(tests[tests.test_type == "global"][["analysis", "test_statistic", "p_value"]].to_string(index=False))
