"""Reproducible preprocessing pipeline for the breast-cancer survival data."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

from data_validation import assert_valid_processed_data


PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_PATH = PROJECT_ROOT / "data" / "raw" / "Breast_Cancer.csv"
OUTPUT_PATH = PROJECT_ROOT / "data" / "processed" / "breast_cancer_clean.csv"
VALIDATION_PATH = PROJECT_ROOT / "outputs" / "reports" / "preprocessing_validation.json"


GRADE_MAPPING = {
    "Well differentiated; Grade I": ("Well differentiated", 1),
    "Moderately differentiated; Grade II": ("Moderately differentiated", 2),
    "Poorly differentiated; Grade III": ("Poorly differentiated", 3),
    "Undifferentiated; anaplastic; Grade IV": ("Undifferentiated; anaplastic", 4),
}

CATEGORY_CANONICAL = {
    "race": ["White", "Black", "Other (American Indian/AK Native, Asian/Pacific Islander)"],
    "marital_status": ["Married (including common law)", "Single (never married)", "Divorced", "Widowed", "Separated"],
    "t_stage": ["T1", "T2", "T3", "T4"],
    "n_stage": ["N1", "N2", "N3"],
    "overall_stage": ["IIA", "IIB", "IIIA", "IIIB", "IIIC"],
    "a_stage": ["Regional", "Distant"],
    "estrogen_status": ["Positive", "Negative"],
    "progesterone_status": ["Positive", "Negative"],
    "status": ["Alive", "Dead"],
}


def to_snake_case(name: str) -> str:
    """Normalise a source column name to snake_case."""
    name = name.strip()
    name = re.sub(r"[^0-9A-Za-z]+", "_", name)
    return name.strip("_").lower()


def load_raw_data(path: Path = RAW_PATH) -> pd.DataFrame:
    """Load the source CSV without mutating it."""
    if not path.exists():
        raise FileNotFoundError(f"Raw data not found: {path}")
    return pd.read_csv(path)


def standardise_column_names(df: pd.DataFrame) -> pd.DataFrame:
    """Return a copy with deterministic, documented column names."""
    out = df.copy()
    out.columns = [to_snake_case(c) for c in out.columns]
    rename = {
        "6th_stage": "overall_stage",
        "grade": "grade_raw",
        "reginol_node_positive": "regional_nodes_positive",
        "regional_node_examined": "regional_nodes_examined",
    }
    out = out.rename(columns=rename)
    if out.columns.duplicated().any():
        raise ValueError("Column normalisation created duplicate names.")
    return out


def strip_string_values(df: pd.DataFrame) -> pd.DataFrame:
    """Strip leading/trailing whitespace from every string value."""
    out = df.copy()
    for col in out.select_dtypes(include=["object", "string"]).columns:
        out[col] = out[col].astype("string").str.strip()
    return out


def standardise_categories(df: pd.DataFrame) -> pd.DataFrame:
    """Canonicalise known categorical labels and reject unknown spellings."""
    out = df.copy()
    for col, canonical_values in CATEGORY_CANONICAL.items():
        lookup = {value.casefold(): value for value in canonical_values}
        normalised = out[col].str.casefold().map(lookup)
        unknown = sorted(out.loc[normalised.isna() & out[col].notna(), col].unique().tolist())
        if unknown:
            raise ValueError(f"Unexpected category in {col}: {unknown}")
        out[col] = normalised.astype("string")
    return out


def derive_grade_variables(df: pd.DataFrame) -> pd.DataFrame:
    """Parse the observed one-to-one Grade/differentiation strings, preserving raw text."""
    out = df.copy()
    unknown = sorted(set(out["grade_raw"].dropna()) - set(GRADE_MAPPING))
    if unknown:
        raise ValueError(f"Unmapped grade values: {unknown}")
    out["differentiation"] = out["grade_raw"].map(lambda value: GRADE_MAPPING[value][0]).astype("string")
    out["grade_ordinal"] = out["grade_raw"].map(lambda value: GRADE_MAPPING[value][1]).astype("Int8")
    return out


def add_derived_variables(df: pd.DataFrame) -> pd.DataFrame:
    """Create event, node ratio, age group, and ER/PR combination variables."""
    out = df.copy()
    out["event"] = out["status"].map({"Dead": 1, "Alive": 0}).astype("Int8")

    if (out["regional_nodes_examined"] <= 0).any():
        bad = int((out["regional_nodes_examined"] <= 0).sum())
        raise ValueError(f"Cannot calculate node ratio: {bad} non-positive denominators.")
    out["node_positive_ratio"] = out["regional_nodes_positive"] / out["regional_nodes_examined"]

    out["age_group"] = pd.cut(
        out["age"], bins=[0, 39, 49, 59, 69, np.inf],
        labels=["<40", "40-49", "50-59", "60-69", "70+"], right=True,
    )
    out["hormone_receptor_group"] = out["estrogen_status"].str.cat(
        out["progesterone_status"], sep="/"
    ).astype("string")
    return out


def preprocess_data(raw_df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Apply all transformations and return clean data plus an audit summary."""
    before_shape = tuple(raw_df.shape)
    duplicate_rows = int(raw_df.duplicated().sum())

    clean = standardise_column_names(raw_df)
    clean = strip_string_values(clean)
    clean = standardise_categories(clean)
    clean = derive_grade_variables(clean)
    clean = add_derived_variables(clean)

    # Retain the single exact duplicate: without a patient identifier it cannot be
    # established that the two records represent the same patient.
    validation = assert_valid_processed_data(clean)
    audit = {
        "before_shape": list(before_shape),
        "after_shape": list(clean.shape),
        "rows_removed": 0,
        "rows_modified": 0,
        "duplicate_rows_detected_and_retained": duplicate_rows,
        "new_columns": [
            "differentiation", "grade_ordinal", "event", "node_positive_ratio",
            "age_group", "hormone_receptor_group",
        ],
        "validation": validation,
    }
    return clean, audit


def run_pipeline(
    input_path: Path = RAW_PATH,
    output_path: Path = OUTPUT_PATH,
    validation_path: Path = VALIDATION_PATH,
) -> dict:
    """Run, validate, and persist the processed dataset and audit report."""
    raw = load_raw_data(input_path)
    clean, audit = preprocess_data(raw)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    validation_path.parent.mkdir(parents=True, exist_ok=True)
    clean.to_csv(output_path, index=False)
    validation_path.write_text(json.dumps(audit, ensure_ascii=False, indent=2), encoding="utf-8")
    return audit


if __name__ == "__main__":
    print(json.dumps(run_pipeline(), ensure_ascii=False, indent=2))
