"""Sensitivity analyses for the selected multivariable Cox model."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter


ROOT = Path(__file__).resolve().parents[1]
DATA_PATH = ROOT / "data" / "processed" / "breast_cancer_clean.csv"
TABLE_DIR = ROOT / "outputs" / "tables"
REPORT_PATH = ROOT / "outputs" / "reports" / "sensitivity_analysis.md"

COMMON = {
    "race": ["White", "Black", "Other (American Indian/AK Native, Asian/Pacific Islander)"],
    "marital_status": ["Married (including common law)", "Single (never married)", "Divorced", "Widowed", "Separated"],
    "grade_ordinal": [1, 2, 3, 4],
    "estrogen_status": ["Positive", "Negative"],
    "progesterone_status": ["Positive", "Negative"],
}


def build_design(
    df: pd.DataFrame,
    continuous: dict[str, tuple[float, str]],
    categorical: dict[str, list],
    semantic_overrides: dict[tuple[str, object], str] | None = None,
) -> tuple[pd.DataFrame, dict]:
    design = df[["survival_months", "event"]].copy()
    metadata = {}
    semantic_overrides = semantic_overrides or {}
    for variable, (scale, unit) in continuous.items():
        term = f"{variable}_scaled"
        design[term] = df[variable] / scale
        metadata[term] = {"semantic_term": variable, "variable": variable, "level": unit}
    for variable, levels in categorical.items():
        cat = pd.Series(pd.Categorical(df[variable], categories=levels, ordered=True), index=df.index)
        dummies = pd.get_dummies(cat, prefix=variable, prefix_sep="__", drop_first=True, dtype=float)
        design = pd.concat([design, dummies], axis=1)
        for term, level in zip(dummies.columns, levels[1:]):
            semantic = semantic_overrides.get((variable, level), f"{variable}:{level}")
            metadata[term] = {"semantic_term": semantic, "variable": variable, "level": f"{level} vs {levels[0]}"}
    return design, metadata


def fit(name: str, design: pd.DataFrame, metadata: dict, note: str, strata: list[str] | None = None) -> tuple[pd.DataFrame, dict]:
    cph = CoxPHFitter().fit(design, "survival_months", "event", strata=strata)
    rows = []
    for term, result in cph.summary.iterrows():
        info = metadata[term]
        rows.append({
            "model": name, "semantic_term": info["semantic_term"], "term": term,
            "variable": info["variable"], "level": info["level"],
            "hazard_ratio": float(result["exp(coef)"]),
            "ci_lower_95": float(result["exp(coef) lower 95%"]),
            "ci_upper_95": float(result["exp(coef) upper 95%"]), "p_value": float(result["p"]),
        })
    metrics = {
        "model": name, "n": len(design), "events": int(design.event.sum()), "parameters": len(cph.params_),
        "partial_aic": float(cph.AIC_partial_), "concordance_index": float(cph.concordance_index_),
        "log_likelihood": float(cph.log_likelihood_), "note": note,
        "aic_comparable_to_base": not bool(strata),
    }
    return pd.DataFrame(rows), metrics


def base_components(df: pd.DataFrame):
    continuous = {"age": (5, "per 5"), "tumor_size": (10, "per 10"), "regional_nodes_examined": (5, "per 5")}
    categorical = {**COMMON, "n_stage": ["N1","N2","N3"], "a_stage": ["Regional","Distant"]}
    return build_design(df, continuous, categorical)


def run_sensitivity_analysis() -> dict:
    df = pd.read_csv(DATA_PATH)
    outputs, metrics = [], []

    # Base selected Model B.
    design, meta = base_components(df)
    result, metric = fit("Base Model B", design, meta, "Selected component model")
    outputs.append(result); metrics.append(metric)

    # 1: differentiation instead of grade (exact one-to-one representation).
    categorical = {k:v for k,v in COMMON.items() if k != "grade_ordinal"}
    categorical["differentiation"] = ["Well differentiated","Moderately differentiated","Poorly differentiated","Undifferentiated; anaplastic"]
    categorical.update({"n_stage":["N1","N2","N3"], "a_stage":["Regional","Distant"]})
    overrides = {
        ("differentiation","Moderately differentiated"): "grade_ordinal:2",
        ("differentiation","Poorly differentiated"): "grade_ordinal:3",
        ("differentiation","Undifferentiated; anaplastic"): "grade_ordinal:4",
    }
    design, meta = build_design(df, {"age":(5,"per 5"),"tumor_size":(10,"per 10"),"regional_nodes_examined":(5,"per 5")}, categorical, overrides)
    r,m=fit("Differentiation coding",design,meta,"Differentiation replaces grade"); outputs.append(r); metrics.append(m)

    # 2a: overall-stage model; 2b: explicit T/N model.
    design, meta = build_design(df, {"age":(5,"per 5")}, {**COMMON,"overall_stage":["IIA","IIB","IIIA","IIIB","IIIC"]})
    r,m=fit("Overall-stage model",design,meta,"Overall stage represents disease stage"); outputs.append(r); metrics.append(m)
    design, meta = build_design(df, {"age":(5,"per 5")}, {**COMMON,"t_stage":["T1","T2","T3","T4"],"n_stage":["N1","N2","N3"]})
    r,m=fit("T/N-stage model",design,meta,"T and N entered without overall stage or tumour size"); outputs.append(r); metrics.append(m)

    # 3: node count and ratio alternatives replace N stage.
    categorical_no_n = {**COMMON,"a_stage":["Regional","Distant"]}
    design, meta = build_design(df, {"age":(5,"per 5"),"tumor_size":(10,"per 10"),"regional_nodes_examined":(5,"per 5"),"regional_nodes_positive":(5,"per 5")}, categorical_no_n)
    r,m=fit("Positive-node-count model",design,meta,"Positive-node count replaces N stage"); outputs.append(r); metrics.append(m)
    design, meta = build_design(df, {"age":(5,"per 5"),"tumor_size":(10,"per 10"),"regional_nodes_examined":(5,"per 5"),"node_positive_ratio":(.1,"per 0.10")}, categorical_no_n)
    r,m=fit("Node-ratio model",design,meta,"Node-positive ratio replaces N stage"); outputs.append(r); metrics.append(m)

    # 4: pre-existing age groups and quartile-based tumour-size categories.
    categorized = df.copy()
    categorized["tumor_size_group"] = pd.cut(categorized.tumor_size, [-np.inf,16,25,38,np.inf], labels=["Q1 <=16","Q2 17-25","Q3 26-38","Q4 >38"])
    categorical = {**COMMON,"age_group":["<40","40-49","50-59","60-69","70+"],"tumor_size_group":["Q1 <=16","Q2 17-25","Q3 26-38","Q4 >38"],"n_stage":["N1","N2","N3"],"a_stage":["Regional","Distant"]}
    categorical.pop("grade_ordinal"); categorical["grade_ordinal"]=[1,2,3,4]
    design, meta = build_design(categorized, {"regional_nodes_examined":(5,"per 5")}, categorical)
    zero_variance=[c for c in design.columns if c not in ['survival_months','event'] and design[c].nunique()<2]
    design=design.drop(columns=zero_variance); meta={k:v for k,v in meta.items() if k not in zero_variance}
    r,m=fit("Categorized-continuous model",design,meta,"Age groups and tumour-size quartiles replace linear terms"); outputs.append(r); metrics.append(m)

    # 5a: merge grade 4 into grade 3; 5b: exclude grade 4.
    merged=df.copy(); merged["grade_collapsed"]=merged.grade_ordinal.replace({4:3})
    categorical={k:v for k,v in COMMON.items() if k!="grade_ordinal"}; categorical.update({"grade_collapsed":[1,2,3],"n_stage":["N1","N2","N3"],"a_stage":["Regional","Distant"]})
    overrides={("grade_collapsed",2):"grade_ordinal:2",("grade_collapsed",3):"grade_ordinal:3_or_4"}
    design,meta=build_design(merged,{"age":(5,"per 5"),"tumor_size":(10,"per 10"),"regional_nodes_examined":(5,"per 5")},categorical,overrides)
    r,m=fit("Grade 3+4 merged",design,meta,"Sparse Grade 4 merged with Grade 3"); outputs.append(r);metrics.append(m)
    excluded=df[df.grade_ordinal!=4].copy(); design,meta=base_components(excluded)
    # Remove zero all grade-4 dummy after subset.
    zero=[c for c in design if c not in ['survival_months','event'] and design[c].nunique()<2]
    design=design.drop(columns=zero);meta={k:v for k,v in meta.items() if k not in zero}
    r,m=fit("Grade 4 excluded",design,meta,"19 Grade-4 records excluded");outputs.append(r);metrics.append(m)

    # 6a: remove IQR-fence extremes in the two Model-B continuous disease measures.
    mask=pd.Series(True,index=df.index)
    for variable in ["tumor_size","regional_nodes_examined"]:
        q1,q3=df[variable].quantile([.25,.75]);iqr=q3-q1
        mask &= df[variable].between(q1-1.5*iqr,q3+1.5*iqr)
    trimmed=df[mask].copy();design,meta=base_components(trimmed)
    r,m=fit("IQR-extremes excluded",design,meta,"IQR-fence extremes removed from tumour size/examined nodes");outputs.append(r);metrics.append(m)

    # 6b: remove large deviance-residual rows found under the base model.
    base_design,base_meta=base_components(df); base_fit=CoxPHFitter().fit(base_design,"survival_months","event")
    dev=base_fit.compute_residuals(base_design,kind="deviance")["deviance"]
    keep=~dev.abs().gt(3).reindex(df.index,fill_value=False); reduced=df[keep].copy();design,meta=base_components(reduced)
    r,m=fit("Large-deviance rows excluded",design,meta,"Absolute deviance residual >3 excluded");outputs.append(r);metrics.append(m)

    # 7: stratify on ER and PR to address their PH violations; their HRs are not estimated.
    categorical={k:v for k,v in COMMON.items() if k not in ["estrogen_status","progesterone_status"]}
    categorical.update({"n_stage":["N1","N2","N3"],"a_stage":["Regional","Distant"]})
    design,meta=build_design(df,{"age":(5,"per 5"),"tumor_size":(10,"per 10"),"regional_nodes_examined":(5,"per 5")},categorical)
    design["estrogen_status"]=df.estrogen_status;design["progesterone_status"]=df.progesterone_status
    r,m=fit("ER/PR-stratified model",design,meta,"Stratified baseline hazards address ER/PR PH violations",strata=["estrogen_status","progesterone_status"]);outputs.append(r);metrics.append(m)

    results=pd.concat(outputs,ignore_index=True); metric_df=pd.DataFrame(metrics)
    base_hr=results[results.model=="Base Model B"].set_index("semantic_term").hazard_ratio
    results["base_hazard_ratio"]=results.semantic_term.map(base_hr)
    results["hr_relative_change_pct"]=(results.hazard_ratio/results.base_hazard_ratio-1)*100
    results["direction_flip_vs_base"]=(results.hazard_ratio-1)*(results.base_hazard_ratio-1)<0
    base_n=int(metric_df.loc[metric_df.model=="Base Model B","n"].iloc[0])
    metric_df["aic_comparable_to_base"] = metric_df.aic_comparable_to_base & metric_df.n.eq(base_n)
    metric_df["delta_aic_vs_base"]=np.where(
        metric_df.aic_comparable_to_base,
        metric_df.partial_aic-metric_df.loc[metric_df.model=="Base Model B","partial_aic"].iloc[0],
        np.nan,
    )
    metric_df["delta_c_index_vs_base"]=metric_df.concordance_index-metric_df.loc[metric_df.model=="Base Model B","concordance_index"].iloc[0]

    TABLE_DIR.mkdir(parents=True,exist_ok=True)
    results.to_csv(TABLE_DIR/"sensitivity_hr_comparison.csv",index=False,encoding="utf-8-sig")
    metric_df.to_csv(TABLE_DIR/"sensitivity_model_comparison.csv",index=False,encoding="utf-8-sig")
    key_rows=[]
    for model in metric_df.model:
        if model=="Base Model B":
            continue
        shared=results[(results.model==model)&results.base_hazard_ratio.notna()]
        key_rows.append({
            "model":model,"shared_terms":len(shared),
            "max_absolute_hr_change_pct":float(shared.hr_relative_change_pct.abs().max()) if len(shared) else np.nan,
            "direction_flips":int(shared.direction_flip_vs_base.sum()) if len(shared) else 0,
            "partial_aic":float(metric_df.loc[metric_df.model==model,"partial_aic"].iloc[0]),
            "aic_comparable_to_base":bool(metric_df.loc[metric_df.model==model,"aic_comparable_to_base"].iloc[0]),
            "concordance_index":float(metric_df.loc[metric_df.model==model,"concordance_index"].iloc[0]),
        })
    pd.DataFrame(key_rows).to_csv(TABLE_DIR/"sensitivity_key_summary.csv",index=False,encoding="utf-8-sig")
    analysis_columns=[c for c in df.columns if c!="unnamed_3"]
    return {
        "results":results,"metrics":metric_df,
        "analysis_variable_missing_values":int(df[analysis_columns].isna().sum().sum()),
        "structural_empty_column_missing_values":int(df["unnamed_3"].isna().sum()),
        "iqr_rows_removed":int((~mask).sum()),"deviance_rows_removed":int((~keep).sum()),
    }


if __name__=="__main__":
    out=run_sensitivity_analysis()
    print(out["metrics"].to_string(index=False))
    print({k:out[k] for k in ["analysis_variable_missing_values","structural_empty_column_missing_values","iqr_rows_removed","deviance_rows_removed"]})
