"""Validation rules for the processed breast-cancer survival dataset."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd


REQUIRED_COLUMNS = {
    "age", "race", "marital_status", "t_stage", "n_stage", "overall_stage",
    "grade_raw", "a_stage", "tumor_size", "estrogen_status",
    "progesterone_status", "regional_nodes_examined", "regional_nodes_positive",
    "survival_months", "status", "event", "node_positive_ratio", "age_group",
    "hormone_receptor_group", "grade_ordinal", "differentiation",
}

ALLOWED_CATEGORIES = {
    "race": {"White", "Black", "Other (American Indian/AK Native, Asian/Pacific Islander)"},
    "marital_status": {"Married (including common law)", "Single (never married)", "Divorced", "Widowed", "Separated"},
    "t_stage": {"T1", "T2", "T3", "T4"},
    "n_stage": {"N1", "N2", "N3"},
    "overall_stage": {"IIA", "IIB", "IIIA", "IIIB", "IIIC"},
    "a_stage": {"Regional", "Distant"},
    "estrogen_status": {"Positive", "Negative"},
    "progesterone_status": {"Positive", "Negative"},
    "status": {"Alive", "Dead"},
}


def validate_processed_data(df: pd.DataFrame) -> dict[str, Any]:
    """Return a serialisable validation report without modifying *df*."""
    missing_required = sorted(REQUIRED_COLUMNS - set(df.columns))
    unexpected_categories = {
        col: sorted(set(df[col].dropna().astype(str)) - allowed)
        for col, allowed in ALLOWED_CATEGORIES.items()
        if col in df.columns and set(df[col].dropna().astype(str)) - allowed
    }

    string_columns = df.select_dtypes(include=["object", "string", "category"]).columns
    whitespace_issues = {}
    for col in string_columns:
        values = df[col].dropna().astype(str)
        count = int((values != values.str.strip()).sum())
        if count:
            whitespace_issues[col] = count

    event_mismatch = int((df["event"] != df["status"].map({"Dead": 1, "Alive": 0})).sum())
    expected_ratio = df["regional_nodes_positive"] / df["regional_nodes_examined"]
    ratio_mismatch = int((~np.isclose(df["node_positive_ratio"], expected_ratio, equal_nan=True)).sum())
    invalid_ratio = int((~np.isfinite(df["node_positive_ratio"])).sum())

    expected_hr = df["estrogen_status"].str.cat(df["progesterone_status"], sep="/")
    hr_mismatch = int((df["hormone_receptor_group"].astype(str) != expected_hr).sum())

    age_labels = pd.cut(
        df["age"], bins=[0, 39, 49, 59, 69, np.inf],
        labels=["<40", "40-49", "50-59", "60-69", "70+"], right=True,
    )
    age_group_mismatch = int((df["age_group"].astype(str) != age_labels.astype(str)).sum())

    report = {
        "rows": int(len(df)),
        "columns": int(df.shape[1]),
        "missing_required_columns": missing_required,
        "unexpected_categories": unexpected_categories,
        "string_whitespace_issues": whitespace_issues,
        "complete_duplicate_rows": int(df.duplicated(subset=[c for c in df.columns if c != "unnamed_3"]).sum()),
        "nonpositive_survival_months": int((df["survival_months"] <= 0).sum()),
        "nonpositive_nodes_examined": int((df["regional_nodes_examined"] <= 0).sum()),
        "nodes_positive_gt_examined": int((df["regional_nodes_positive"] > df["regional_nodes_examined"]).sum()),
        "event_mismatch": event_mismatch,
        "nonfinite_node_positive_ratio": invalid_ratio,
        "node_positive_ratio_mismatch": ratio_mismatch,
        "hormone_receptor_group_mismatch": hr_mismatch,
        "age_group_mismatch": age_group_mismatch,
        "grade_ordinal_missing": int(df["grade_ordinal"].isna().sum()),
    }
    report["passed"] = not any([
        missing_required, unexpected_categories, whitespace_issues,
        report["nonpositive_survival_months"], report["nonpositive_nodes_examined"],
        report["nodes_positive_gt_examined"], event_mismatch, invalid_ratio,
        ratio_mismatch, hr_mismatch, age_group_mismatch, report["grade_ordinal_missing"],
    ])
    # A retained duplicate is documented, not a validation failure.
    return report


def assert_valid_processed_data(df: pd.DataFrame) -> dict[str, Any]:
    """Validate and raise when any error-level rule fails."""
    report = validate_processed_data(df)
    if not report["passed"]:
        raise ValueError(f"Processed-data validation failed: {report}")
    return report

