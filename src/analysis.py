from __future__ import annotations

import json
import os
import re
import textwrap
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", str(Path(__file__).resolve().parents[1] / ".matplotlib"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test, proportional_hazard_test
from scipy.stats import chi2_contingency, mannwhitneyu

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/seer_breast_cancer.csv"
PROCESSED = ROOT / "data/processed/seer_breast_cancer_clean.csv"
TABLES = ROOT / "reports/tables"
FIGURES = ROOT / "reports/figures"
REPORT = ROOT / "reports/analysis_report.md"

NUMERIC = ["age", "tumor_size", "nodes_examined", "nodes_positive", "survival_months"]
CATEGORICAL = ["race", "marital_status", "t_stage", "n_stage", "overall_stage",
               "differentiation", "a_stage", "er_status", "pr_status", "status"]


def slug(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", value.strip().lower()).strip("_")


def load_and_clean() -> tuple[pd.DataFrame, dict]:
    raw = pd.read_csv(RAW)
    raw.columns = [c.strip() for c in raw.columns]
    unnamed = [c for c in raw.columns if c == "" or c.lower().startswith("unnamed")]
    rename = {
        "Age": "age", "Race": "race", "Marital Status": "marital_status",
        "T Stage": "t_stage", "N Stage": "n_stage", "6th Stage": "overall_stage",
        "Grade": "differentiation", "A Stage": "a_stage", "Tumor Size": "tumor_size",
        "Estrogen Status": "er_status", "Progesterone Status": "pr_status",
        "Regional Node Examined": "nodes_examined", "Reginol Node Positive": "nodes_positive",
        "Survival Months": "survival_months", "Status": "status",
    }
    df = raw.drop(columns=unnamed).rename(columns=rename)
    for col in NUMERIC:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    for col in CATEGORICAL:
        df[col] = df[col].astype("string").str.strip()
    df["event"] = df["status"].map({"Dead": 1, "Alive": 0}).astype("Int64")
    df["node_ratio"] = df["nodes_positive"] / df["nodes_examined"]
    df["differentiation"] = df["differentiation"].str.replace("; Grade ", " (Grade ", regex=False) + ")"

    quality = {
        "raw_shape": list(raw.shape), "clean_shape": list(df.shape),
        "dropped_empty_columns": unnamed,
        "duplicate_rows": int(df.duplicated().sum()),
        "missing_by_column": {k: int(v) for k, v in df.isna().sum().items()},
        "invalid_survival_months_le_0": int((df.survival_months <= 0).sum()),
        "invalid_node_positive_gt_examined": int((df.nodes_positive > df.nodes_examined).sum()),
        "invalid_event": int(df.event.isna().sum()),
    }
    if quality["invalid_event"] or quality["invalid_survival_months_le_0"]:
        raise ValueError("핵심 생존 변수에 유효하지 않은 값이 있습니다.")
    PROCESSED.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(PROCESSED, index=False)
    return df, quality


def descriptive_tables(df: pd.DataFrame) -> None:
    numeric = df[NUMERIC + ["node_ratio"]].describe().T
    numeric.to_csv(TABLES / "descriptive_numeric.csv", encoding="utf-8-sig")
    rows = []
    for col in CATEGORICAL:
        for level, n in df[col].value_counts(dropna=False).items():
            rows.append({"variable": col, "level": level, "n": n, "percent": 100*n/len(df)})
    pd.DataFrame(rows).to_csv(TABLES / "descriptive_categorical.csv", index=False, encoding="utf-8-sig")


def status_tests(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    alive, dead = df[df.event == 0], df[df.event == 1]
    for col in ["age", "tumor_size", "nodes_examined", "nodes_positive", "node_ratio"]:
        u, p = mannwhitneyu(alive[col], dead[col], alternative="two-sided")
        n1, n2 = len(alive), len(dead)
        rank_biserial = 2*u/(n1*n2)-1
        rows.append({"variable": col, "test": "Mann-Whitney U", "statistic": u, "p_value": p,
                     "effect": "rank-biserial", "effect_size": rank_biserial,
                     "alive_summary": f"{alive[col].median():.2f} [{alive[col].quantile(.25):.2f}, {alive[col].quantile(.75):.2f}]",
                     "dead_summary": f"{dead[col].median():.2f} [{dead[col].quantile(.25):.2f}, {dead[col].quantile(.75):.2f}]"})
    for col in ["race", "marital_status", "t_stage", "n_stage", "overall_stage", "differentiation", "a_stage", "er_status", "pr_status"]:
        tab = pd.crosstab(df[col], df.event)
        chi2, p, _, _ = chi2_contingency(tab)
        n, k = tab.values.sum(), min(tab.shape)-1
        v = np.sqrt(chi2/(n*k)) if k else np.nan
        rows.append({"variable": col, "test": "Chi-square", "statistic": chi2, "p_value": p,
                     "effect": "Cramer's V", "effect_size": v,
                     "alive_summary": "", "dead_summary": ""})
    out = pd.DataFrame(rows).sort_values("p_value")
    out["p_fdr"] = np.minimum(1, out.p_value * len(out) / out.p_value.rank(method="min"))
    out.to_csv(TABLES / "group_comparison_tests.csv", index=False, encoding="utf-8-sig")
    return out


def km_analyses(df: pd.DataFrame) -> pd.DataFrame:
    variables = ["t_stage", "n_stage", "overall_stage", "er_status", "pr_status", "differentiation"]
    results = []
    palette = sns.color_palette("colorblind", 8)
    for var in variables:
        fig, ax = plt.subplots(figsize=(8, 5.5))
        for i, (level, group) in enumerate(df.groupby(var, observed=True)):
            km = KaplanMeierFitter(label=str(level)).fit(group.survival_months, group.event)
            km.plot_survival_function(ax=ax, ci_show=True, color=palette[i % len(palette)], linewidth=2)
        lr = multivariate_logrank_test(df.survival_months, df[var], df.event)
        results.append({"variable": var, "chi_square": lr.test_statistic, "df": df[var].nunique()-1, "p_value": lr.p_value})
        ax.set(title=f"Kaplan–Meier survival by {var}\nlog-rank p={lr.p_value:.3g}", xlabel="Months", ylabel="Survival probability", ylim=(0, 1.02))
        ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(FIGURES / f"km_{var}.png", dpi=180); plt.close(fig)
    out = pd.DataFrame(results).sort_values("p_value")
    out.to_csv(TABLES / "logrank_tests.csv", index=False, encoding="utf-8-sig")
    return out


def fit_cox(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, float]:
    # Avoid deterministic/clinical redundancy: overall stage and T stage are omitted because
    # they overlap strongly with tumor size, N stage and A stage; differentiation already embeds Grade.
    features = ["age", "tumor_size", "nodes_examined", "nodes_positive", "race", "marital_status",
                "n_stage", "differentiation", "a_stage", "er_status", "pr_status"]
    model = pd.get_dummies(df[["survival_months", "event"] + features], columns=[c for c in features if c not in NUMERIC], drop_first=True, dtype=float)
    model["event"] = model["event"].astype(int)
    cph = CoxPHFitter(penalizer=0.01)
    cph.fit(model, duration_col="survival_months", event_col="event")
    out = cph.summary.reset_index().rename(columns={"covariate": "term"})
    keep = ["term", "coef", "exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]
    out[keep].to_csv(TABLES / "cox_multivariable.csv", index=False, encoding="utf-8-sig")
    ph = proportional_hazard_test(cph, model, time_transform="rank").summary.reset_index().rename(columns={"index": "term"})
    ph.to_csv(TABLES / "cox_ph_assumption.csv", index=False, encoding="utf-8-sig")

    plot = out.sort_values("exp(coef)")
    y = np.arange(len(plot))
    fig, ax = plt.subplots(figsize=(11, max(6, .38*len(plot))))
    hr, lo, hi = plot["exp(coef)"], plot["exp(coef) lower 95%"], plot["exp(coef) upper 95%"]
    ax.errorbar(hr, y, xerr=[hr-lo, hi-hr], fmt="o", color="#176B87", ecolor="#8AA6B0", capsize=2)
    ax.axvline(1, color="#B33A3A", linestyle="--"); ax.set_xscale("log")
    labels = ["\n".join(textwrap.wrap(t.replace("differentiation_", "Grade: ").replace("marital_status_", "Marital: ").replace("race_", "Race: "), 42)) for t in plot["term"]]
    ax.set_yticks(y, labels); ax.set_xlabel("Adjusted hazard ratio (log scale)")
    ax.set_xlim(.3, 7); ax.set_xticks([.5, 1, 2, 4], labels=["0.5", "1", "2", "4"])
    ax.set_title("Multivariable Cox proportional hazards model"); ax.grid(axis="x", alpha=.2)
    fig.tight_layout(); fig.savefig(FIGURES / "cox_forest_plot.png", dpi=180); plt.close(fig)
    return out[keep], ph, cph.concordance_index_


def overview_figures(df: pd.DataFrame) -> None:
    sns.set_theme(style="whitegrid", context="notebook")
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    sns.histplot(df, x="age", hue="status", stat="density", common_norm=False, element="step", ax=axes[0])
    sns.boxplot(df, x="status", y="tumor_size", hue="status", legend=False, ax=axes[1])
    sns.boxplot(df, x="status", y="nodes_positive", hue="status", legend=False, ax=axes[2])
    axes[0].set_title("Age distribution"); axes[1].set_title("Tumor size by status"); axes[2].set_title("Positive nodes by status")
    fig.tight_layout(); fig.savefig(FIGURES / "clinical_overview.png", dpi=180); plt.close(fig)


def write_report(df: pd.DataFrame, quality: dict, tests: pd.DataFrame, logrank: pd.DataFrame, cox: pd.DataFrame, ph: pd.DataFrame, cindex: float) -> None:
    deaths = int(df.event.sum()); alive = len(df)-deaths
    top = cox[cox.p < .05].copy().sort_values("p").head(10)
    top_lines = "\n".join(f"- `{r.term}`: HR {r['exp(coef)']:.2f} (95% CI {r['exp(coef) lower 95%']:.2f}–{r['exp(coef) upper 95%']:.2f}), p={r.p:.3g}" for _, r in top.iterrows()) or "- 유의한 항목 없음"
    ph_bad = int((ph.p < .05).sum())
    REPORT.write_text(f"""# 유방암 환자의 임상 특성에 따른 생존 요인 분석 결과

## 코호트 및 데이터 품질

- 분석 대상: {len(df):,}명, 사망 {deaths:,}명 ({deaths/len(df):.1%}), 관찰 종료 시 생존 {alive:,}명 ({alive/len(df):.1%})
- 생존기간: 중앙값 {df.survival_months.median():.0f}개월 (IQR {df.survival_months.quantile(.25):.0f}–{df.survival_months.quantile(.75):.0f})
- 결측값: {sum(quality['missing_by_column'].values()):,}개, 완전 중복 행: {quality['duplicate_rows']:,}개
- 논리 오류: 양성 림프절 수가 검사 수보다 큰 행 {quality['invalid_node_positive_gt_examined']}개, 생존기간 0 이하 {quality['invalid_survival_months_le_0']}개
- 원본의 이름 없는 완전 공란 열을 제거했고, `Reginol Node Positive` 철자를 표준 변수명으로 교정했다.

## 주요 통계 결과

집단 비교는 연속형 변수에 Mann–Whitney U와 rank-biserial 효과크기, 범주형 변수에 카이제곱 검정과 Cramér's V를 사용했다. 다중비교 참고용 FDR 보정값도 함께 제공한다. 병기·수용체·분화도별 Kaplan–Meier 곡선의 전체 차이는 log-rank 검정으로 평가했다.

다변량 Cox 모형(C-index {cindex:.3f})에서 p<0.05인 주요 항목:

{top_lines}

비례위험 가정의 변수별 검정에서 p<0.05인 항목은 {ph_bad}개다. 해당 항목이 있으면 시간가변 효과 또는 층화 모형을 후속 민감도 분석으로 검토해야 한다. 전체 결과는 `reports/tables`와 `reports/figures`에 저장되어 있다.

## 해석 원칙과 한계

이 결과는 관찰자료에서의 통계적 연관성이다. 치료, 동반질환, 진단일, 재발, 사회경제적 요인과 사망원인이 없어 인과효과 또는 유방암 특이 생존으로 해석할 수 없다. `Status=Alive`는 관찰 종료 시점의 우측 검열로 처리했다. 원자료는 이미 제외기준이 적용된 2006–2010 진단 여성 코호트이므로 일반 유방암 환자 전체로의 외삽에도 주의가 필요하다.

Cox 모형은 파생·중복 임상 정보를 동시에 넣어 불안정해지는 것을 줄이기 위해 전체병기와 T 병기를 제외하고 종양크기, N 병기, A 병기를 사용했다. 원본의 `Grade` 열에는 실제로 분화도와 grade 정보가 한 문자열에 결합돼 있어 `differentiation`으로 보존했다. 림프절 양성률은 기술·단변량 분석에만 사용하고, 다변량 모형에서는 양성 수와 검사 수를 사용했다.
""", encoding="utf-8")


def main() -> None:
    TABLES.mkdir(parents=True, exist_ok=True); FIGURES.mkdir(parents=True, exist_ok=True)
    df, quality = load_and_clean()
    (TABLES / "data_quality.json").write_text(json.dumps(quality, ensure_ascii=False, indent=2), encoding="utf-8")
    descriptive_tables(df); overview_figures(df)
    tests = status_tests(df); logrank = km_analyses(df)
    cox, ph, cindex = fit_cox(df)
    write_report(df, quality, tests, logrank, cox, ph, cindex)
    print(json.dumps({"rows": len(df), "deaths": int(df.event.sum()), "c_index": cindex}, ensure_ascii=False))


if __name__ == "__main__":
    main()
