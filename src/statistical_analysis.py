"""Alive/Dead group comparisons; no time-to-event modelling is performed here."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
OUTPUT_PATH = ROOT / "outputs" / "tables" / "group_comparison_results.csv"

CONTINUOUS = [
    "age", "tumor_size", "regional_nodes_examined",
    "regional_nodes_positive", "node_positive_ratio",
]
CATEGORICAL = [
    "race", "marital_status", "t_stage", "n_stage", "overall_stage",
    "differentiation", "grade", "a_stage", "estrogen_status",
    "progesterone_status", "hormone_receptor_group",
]
COLUMN_MAP = {"grade": "grade_ordinal"}


def _fisher_freeman_halton_mc(table: np.ndarray, simulations: int = 100_000, seed: int = 20260714) -> tuple[float, float]:
    """Monte Carlo Fisher-Freeman-Halton test conditional on table margins."""
    row_sums = table.sum(axis=1)
    col_sums = table.sum(axis=0)
    observed_log_probability = stats.random_table.logpmf(table, row_sums, col_sums)
    rng = np.random.default_rng(seed)
    extreme = 0
    batch = 10_000
    for start in range(0, simulations, batch):
        size = min(batch, simulations - start)
        sampled = stats.random_table.rvs(row_sums, col_sums, size=size, random_state=rng)
        sampled_log_probability = stats.random_table.logpmf(sampled, row_sums, col_sums)
        extreme += int((sampled_log_probability <= observed_log_probability + 1e-12).sum())
    p_value = (extreme + 1) / (simulations + 1)
    return float(observed_log_probability), float(p_value)


def _hedges_g(dead: np.ndarray, alive: np.ndarray) -> float:
    n1, n0 = len(dead), len(alive)
    pooled = np.sqrt(((n1 - 1) * dead.var(ddof=1) + (n0 - 1) * alive.var(ddof=1)) / (n1 + n0 - 2))
    if pooled == 0:
        return 0.0
    d = (dead.mean() - alive.mean()) / pooled
    correction = 1 - 3 / (4 * (n1 + n0) - 9)
    return float(d * correction)


def compare_continuous(df: pd.DataFrame, variable: str) -> dict:
    alive = df.loc[df.event == 0, variable].dropna().to_numpy(dtype=float)
    dead = df.loc[df.event == 1, variable].dropna().to_numpy(dtype=float)
    skew_alive = float(stats.skew(alive, bias=False))
    skew_dead = float(stats.skew(dead, bias=False))
    normal_alive_p = float(stats.normaltest(alive).pvalue)
    normal_dead_p = float(stats.normaltest(dead).pvalue)
    levene_p = float(stats.levene(alive, dead, center="median").pvalue)

    # Pre-specified practical rule: Welch when both groups have >=30 observations
    # and absolute skewness <=1; otherwise use the rank-based Mann-Whitney test.
    approximately_symmetric = abs(skew_alive) <= 1 and abs(skew_dead) <= 1
    if len(alive) >= 30 and len(dead) >= 30 and approximately_symmetric:
        test = "Welch t-test"
        result = stats.ttest_ind(dead, alive, equal_var=False)
        statistic, p_value = float(result.statistic), float(result.pvalue)
        effect_name, effect_size = "Hedges g", _hedges_g(dead, alive)
        primary_difference = float(dead.mean() - alive.mean())
        difference_name = "mean difference (Dead-Alive)"
    else:
        test = "Mann-Whitney U"
        result = stats.mannwhitneyu(dead, alive, alternative="two-sided")
        statistic, p_value = float(result.statistic), float(result.pvalue)
        effect_name = "rank-biserial correlation"
        effect_size = float(2 * statistic / (len(dead) * len(alive)) - 1)
        primary_difference = float(np.median(dead) - np.median(alive))
        difference_name = "median difference (Dead-Alive)"

    return {
        "variable": variable, "variable_type": "continuous", "test": test,
        "statistic": statistic, "p_value": p_value,
        "effect_name": effect_name, "effect_size": effect_size,
        "difference_name": difference_name, "difference": primary_difference,
        "alive_n": len(alive), "dead_n": len(dead),
        "alive_mean": alive.mean(), "dead_mean": dead.mean(),
        "alive_median": np.median(alive), "dead_median": np.median(dead),
        "alive_q1": np.quantile(alive, .25), "alive_q3": np.quantile(alive, .75),
        "dead_q1": np.quantile(dead, .25), "dead_q3": np.quantile(dead, .75),
        "skew_alive": skew_alive, "skew_dead": skew_dead,
        "normality_p_alive": normal_alive_p, "normality_p_dead": normal_dead_p,
        "levene_p": levene_p,
        "assumption_note": (
            "Welch selected: both groups |skew|<=1; unequal variance allowed."
            if test == "Welch t-test"
            else "Mann-Whitney selected: at least one group |skew|>1; compares distributions/ranks."
        ),
    }


def compare_categorical(df: pd.DataFrame, requested_variable: str) -> dict:
    variable = COLUMN_MAP.get(requested_variable, requested_variable)
    table = pd.crosstab(df[variable], df["event"])
    chi2, chi_p, dof, expected = stats.chi2_contingency(table, correction=False)
    low_expected_cells = int((expected < 5).sum())

    if table.shape == (2, 2) and low_expected_cells > 0:
        odds_ratio, p_value = stats.fisher_exact(table.to_numpy(), alternative="two-sided")
        test, statistic = "Fisher exact", float(odds_ratio)
        test_note = "Fisher selected because a 2x2 expected count was <5."
    elif low_expected_cells > 0:
        statistic, p_value = _fisher_freeman_halton_mc(table.to_numpy())
        test = "Fisher-Freeman-Halton Monte Carlo"
        test_note = "Exact conditional Monte Carlo test used because an RxC expected count was <5 (100,000 simulations; fixed seed)."
    else:
        test, statistic, p_value = "Pearson chi-square", float(chi2), float(chi_p)
        test_note = (
            f"Chi-square used; {low_expected_cells} expected cells <5. Interpret cautiously."
            if low_expected_cells else "Chi-square expected-count condition satisfied."
        )

    n = table.to_numpy().sum()
    denominator = min(table.shape[0] - 1, table.shape[1] - 1)
    cramers_v = float(np.sqrt(chi2 / (n * denominator))) if denominator > 0 else np.nan
    event_rates = df.groupby(variable).event.mean().sort_values()

    return {
        "variable": requested_variable, "source_column": variable,
        "variable_type": "categorical", "test": test,
        "statistic": statistic, "p_value": p_value,
        "effect_name": "Cramer's V", "effect_size": cramers_v,
        "difference_name": "event-rate range (percentage points)",
        "difference": float(100 * (event_rates.max() - event_rates.min())),
        "levels": int(table.shape[0]), "low_expected_cells": low_expected_cells,
        "lowest_event_rate_level": str(event_rates.index[0]),
        "lowest_event_rate_pct": float(100 * event_rates.iloc[0]),
        "highest_event_rate_level": str(event_rates.index[-1]),
        "highest_event_rate_pct": float(100 * event_rates.iloc[-1]),
        "assumption_note": test_note,
    }


def run_group_comparisons() -> pd.DataFrame:
    df = pd.read_csv(DATA_PATH)
    rows = [compare_continuous(df, variable) for variable in CONTINUOUS]
    rows += [compare_categorical(df, variable) for variable in CATEGORICAL]
    results = pd.DataFrame(rows)
    results["p_value_fdr_bh"] = multipletests(results.p_value, method="fdr_bh")[1]
    results["significant_fdr_0_05"] = results.p_value_fdr_bh < .05
    results = results.sort_values(["p_value_fdr_bh", "variable"]).reset_index(drop=True)
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(OUTPUT_PATH, index=False, encoding="utf-8-sig")
    return results


if __name__ == "__main__":
    result = run_group_comparisons()
    print(result[["variable", "test", "p_value", "p_value_fdr_bh", "effect_name", "effect_size", "difference"]].to_string(index=False))
