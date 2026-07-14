# 유방암 환자의 임상 특성에 따른 생존 요인 분석

## 1. 프로젝트 개요

SEER(Surveillance, Epidemiology, and End Results) 암등록자료를 기반으로 가공·공개된 유방암 환자 데이터에서 임상·병리학적 특성과 관찰된 생존 결과의 연관성을 분석한 프로젝트다. 데이터 품질 확인부터 재현 가능한 전처리, 탐색적 분석, 집단 비교, Kaplan–Meier 분석, Cox 비례위험 회귀, 민감도 분석과 선택적 생존 머신러닝까지 단계적으로 수행했다.

이 프로젝트의 목적은 생존 여부만 분류하는 것이 아니다. 검열을 고려한 생존시간 분석을 통해 집단별 생존 차이를 기술하고, 다른 변수들을 함께 고려한 상태에서 사망위험과 관련된 요인을 탐색한다. 모든 결과는 관찰자료에서 확인된 통계적 연관성으로 해석하며 임상적 인과관계를 주장하지 않는다.

## 2. 프로젝트를 시작한 이유

의료 데이터에서는 모델 성능만큼 데이터 정의, 품질, 검열 구조와 해석의 범위가 중요하다. 따라서 다음 질문에 답할 수 있는 분석 흐름을 만들고자 했다.

- 원본 데이터의 구조와 논리적 일관성은 분석에 적합한가?
- 생존자와 사망자의 특성 차이는 통계적 유의성뿐 아니라 효과크기 측면에서도 의미가 있는가?
- 병기, 림프절 상태, 분화도와 호르몬 수용체 상태에 따라 관찰된 생존곡선이 다른가?
- 변수 간 중복을 통제한 Cox 모형에서도 주요 연관성이 유지되는가?
- Penalized Cox나 Random Survival Forest가 일반 Cox보다 실제 예측 성능을 개선하는가?

## 3. 데이터 소개

이 데이터는 병원 EMR 원본이 아니라 **SEER 암등록자료를 기반으로 가공된 공개 데이터**다.

| 항목 | 값 |
|---|---:|
| 환자 기록 | 4,024행 |
| 원본 변수 | 16개 |
| 전처리 후 변수 | 22개 |
| 사망 사건 | 616건 (15.31%) |
| 생존·검열 | 3,408건 (84.69%) |
| 관찰기간 | 1–107개월 |
| 관찰기간 중앙값 | 73개월 |

주요 변수는 연령, 인종, 혼인 상태, 종양 크기, T/N/전체 병기, Grade, A Stage, ER/PR 상태, 검사 및 양성 림프절 수, 생존개월과 상태다. 원본 파일의 SHA-256은 `1D64363E87B306BDB241CB7E105271514F74564842C02E01DBCE2F4884266D09`이며 원본은 읽기 전용으로 보존했다.

데이터 재배포 권한을 명확히 확인할 수 없어 원본·가공 CSV는 이 공개 저장소에 포함하지 않는다. 재현 시 동일한 공개 데이터 파일을 별도로 확보해 `data/raw/Breast_Cancer.csv`에 배치해야 한다.

## 4. 분석 질문

1. 전체 환자의 임상 특성과 관찰된 생존 결과는 어떠한가?
2. 생존자와 사망자 사이에 연령, 종양 크기와 림프절 상태의 차이가 있는가?
3. T, N, 전체 병기와 A Stage에 따라 생존확률이 다른가?
4. ER/PR 상태와 그 조합에 따라 생존확률이 다른가?
5. Grade와 differentiation에 따라 생존확률과 사망위험이 다른가?
6. 다른 변수들을 함께 고려했을 때 독립적으로 관련된 요인은 무엇인가?
7. 분석 설정을 바꿔도 핵심 HR의 방향과 크기가 유지되는가?
8. 복잡한 생존 머신러닝이 Cox보다 예측 성능을 개선하는가?

## 5. 사용 기술

- Python, pandas, NumPy
- SciPy, statsmodels
- lifelines
- scikit-learn, scikit-survival
- Matplotlib, seaborn
- Jupyter Notebook, joblib
- Welch t-test, Mann–Whitney U, 카이제곱 및 Fisher–Freeman–Halton Monte Carlo 검정
- Kaplan–Meier, log-rank, Cox PH, Penalized Cox, Random Survival Forest

## 6. 프로젝트 구조

```text
Breast_Cancer/
├── data/
│   ├── raw/                 # 변경하지 않은 원본 CSV
│   └── processed/           # 재현 가능한 전처리 결과
├── docs/
│   ├── data_dictionary.md
│   ├── analysis_plan.md
│   ├── multivariable_candidate_models.md
│   ├── multivariable_cox_report.md
│   └── portfolio_summary.md
├── notebooks/
│   ├── 01_data_understanding.ipynb
│   ├── 02_data_cleaning.ipynb
│   ├── 03_eda.ipynb
│   ├── 04_statistical_analysis.ipynb
│   ├── 05_survival_analysis.ipynb
│   └── 06_optional_modeling.ipynb
├── outputs/
│   ├── figures/
│   ├── models/
│   ├── reports/
│   └── tables/
├── src/                     # 전처리·검증·분석 모듈
├── requirements.txt
└── README.md
```

## 7. 데이터 품질 검증

- 원본은 4,024행 × 16열이었다.
- `Unnamed: 3`은 4,024개가 모두 결측인 빈 열이었다. 나머지 분석 변수에는 결측값이 없었다.
- 완전 중복 행 1건을 확인했다. 환자 식별자가 없어 실제 중복 환자인지 판정할 수 없으므로 삭제하지 않고 기록·유지했다.
- 컬럼명 `Race `와 `T Stage `에서 후행 공백을 확인했다.
- `Reginol Node Positive`에서 철자 문제를 확인했다.
- 문자열 값 자체의 앞뒤 공백은 발견되지 않았다.
- 양성 림프절 수가 검사 림프절 수보다 큰 사례, 생존개월이 0 이하인 사례, 병기 조합 규칙과 불일치한 사례는 각각 0건이었다.
- T3 중 종양 크기가 50 이하인 기록 7건과 `A Stage=Distant` 92건이 IIIB/IIIC에 분포한 점은 원자료 정의를 추가 확인할 항목으로 남겼다.
- Grade 4는 19명, 사건 9건으로 희소하여 추정치 해석에 주의가 필요하다.

자세한 결과는 [데이터 품질 보고서](outputs/reports/data_quality_report.md)와 [데이터 사전](docs/data_dictionary.md)에 정리했다.

## 8. 전처리 과정

전처리는 [src/preprocessing.py](src/preprocessing.py), 검증은 [src/data_validation.py](src/data_validation.py)에 함수로 구현했다.

1. 원본 파일을 수정하지 않고 별도로 불러왔다.
2. 컬럼명 공백을 제거하고 `snake_case`로 통일했다.
3. `Reginol Node Positive`를 `regional_nodes_positive`로 교정했다.
4. 모든 문자열 값의 앞뒤 공백을 제거하고 범주 표기를 검증했다.
5. 원본 Grade 문자열에서 `differentiation`과 `grade_ordinal`을 생성했다.
6. `Dead=1`, `Alive=0`인 `event`를 생성했다.
7. `node_positive_ratio = regional_nodes_positive / regional_nodes_examined`를 생성했다. 분모가 0인 사례는 없었다.
8. `age_group`과 `hormone_receptor_group`을 생성했다.
9. 근거가 불충분한 완전 중복 1건은 유지했다.

전후 행 수는 4,024행으로 동일하고 열 수는 16개에서 22개로 증가했다. 삭제·수정된 행은 0건이며, 파생변수·범주·논리 검증을 모두 통과했다.

## 9. 탐색적 분석

- 평균 연령은 53.97세, 중앙값은 54세였다.
- 종양 크기 중앙값은 25, 검사 림프절 수 중앙값은 14, 양성 림프절 수 중앙값은 2였다. 원자료 단위는 별도 데이터 사전 확인이 필요하다.
- `node_positive_ratio` 중앙값은 0.214였다.
- 관찰기간 평균은 71.30개월, 중앙값은 73개월이었다. 이는 검열을 무시한 평균 생존기간을 의미하지 않는다.
- N1은 2,732명, N2는 820명, N3는 472명이었다. 전체 병기는 IIA 1,305명, IIB 1,130명, IIIA 1,050명, IIIB 67명, IIIC 472명이었다.
- ER 양성은 3,755명, PR 양성은 3,326명이었다.
- 사망자의 종양 크기 중앙값은 30으로 생존자의 23보다 7 높았다. 양성 림프절 중앙값은 각각 4와 2, 양성 림프절 비율 중앙값은 각각 0.429와 0.200이었다.

이 차이는 관찰된 기술적 비교이며 치료 효과나 임상적 원인을 의미하지 않는다.

## 10. 통계분석

연속형은 분포와 등분산성을 검토해 Welch t-test 또는 Mann–Whitney U 검정을 적용했고, 범주형은 카이제곱 또는 희소 셀을 고려한 Fisher–Freeman–Halton Monte Carlo 검정을 사용했다. 16개 비교에 Benjamini–Hochberg FDR 보정을 적용했으며 모두 보정 후 `p<0.05`였다. 다만 통계적 유의성과 효과의 크기는 구분해 해석했다.

| 비교 | 관찰된 차이 | 효과크기 | FDR 보정 p-value |
|---|---:|---:|---:|
| 사망자−생존자 연령 평균 | +1.39 | Hedges g=0.155 | 0.000993 |
| 종양 크기 중앙값 | +7 | rank-biserial=0.225 | 9.70×10⁻¹⁹ |
| 양성 림프절 수 중앙값 | +2 | rank-biserial=0.340 | 3.64×10⁻⁴³ |
| 양성 림프절 비율 중앙값 | +0.229 | rank-biserial=0.346 | 5.78×10⁻⁴² |
| 검사 림프절 수 평균 | +0.78 | Hedges g=0.097 | 0.0341 |
| 전체 병기 | 사건률 범위 30.99%p | Cramér's V=0.265 | 1.57×10⁻⁵⁸ |
| N 병기 | 사건률 범위 28.46%p | Cramér's V=0.259 | 1.94×10⁻⁵⁸ |

연령과 검사 림프절 수는 유의했지만 효과크기가 작았다. 범주형 중 인종(`V=0.083`), 혼인 상태(`V=0.084`), A Stage(`V=0.097`)도 상대적으로 작은 효과크기를 보였다. 전체 결과는 [group_comparison_results.csv](outputs/tables/group_comparison_results.csv)에 저장했다.

## 11. Kaplan–Meier 분석

전체 Kaplan–Meier 곡선에서 중앙 생존기간은 관찰기간 내 도달하지 않았다. 임의의 중앙 생존기간을 제시하지 않았으며, 60개월 시점에는 2,758명이 risk set에 남아 있어 해당 시점의 전체 생존확률 0.881을 제시했다.

| 그룹 | 60개월 생존확률 예시 | 전체 log-rank p-value |
|---|---|---:|
| T stage | T1 0.922, T4 0.720 | 3.27×10⁻²³ |
| N stage | N1 0.925, N3 0.689 | 1.27×10⁻⁶⁵ |
| Overall stage | IIA 0.939, IIIC 0.689 | 7.30×10⁻⁶⁶ |
| A Stage | Regional 0.886, Distant 0.663 | 5.16×10⁻¹² |
| Grade | Grade 1 0.950, Grade 4 0.627 | 3.54×10⁻²⁴ |
| ER | Positive 0.899, Negative 0.634 | 2.42×10⁻³⁹ |
| PR | Positive 0.911, Negative 0.740 | 4.54×10⁻³¹ |
| ER/PR 조합 | +/+ 0.911, −/− 0.611 | 1.29×10⁻⁴⁶ |

연령군의 전체 log-rank 검정도 유의했다(`p=6.89×10⁻⁷`). 세 범주 이상인 분석은 전체 검정 후 Holm 보정 pairwise 비교를 수행했다. 이 결과는 그룹 간 **관찰된 생존 차이**이며 인과효과가 아니다.

## 12. Cox 회귀분석

단변량 Cox에서 연령 5단위 증가 HR 1.08, 종양 크기 10단위 증가 HR 1.14, 양성 림프절 5개 증가 HR 1.48, 양성 림프절 비율 0.10 증가 HR 1.19였다. N1 대비 N3의 HR은 4.62였다.

중복 정보를 한 모형에 무조건 포함하지 않기 위해 두 사전 정의 모형을 비교했다.

- Model A: overall stage 중심 모형 — C-index 0.7363, partial AIC 9427.28
- Model B: 종양 크기, N stage, A stage 중심 모형 — C-index 0.7377, partial AIC 9411.19

적합도와 변수 구성의 해석 가능성을 근거로 Model B를 선택했다. 주요 조정 HR은 다음과 같다.

| 변수 | 조정 HR (95% CI) | p-value |
|---|---:|---:|
| 연령 5단위 증가 | 1.11 (1.06–1.17) | 1.38×10⁻⁵ |
| 종양 크기 10단위 증가 | 1.07 (1.03–1.11) | 6.65×10⁻⁵ |
| N2 vs N1 | 1.98 (1.62–2.42) | 3.39×10⁻¹¹ |
| N3 vs N1 | 3.68 (2.94–4.62) | 1.14×10⁻²⁹ |
| Grade 3 vs 1 | 2.27 (1.60–3.21) | 3.51×10⁻⁶ |
| Grade 4 vs 1 | 4.82 (2.31–10.08) | 2.90×10⁻⁵ |
| ER negative vs positive | 1.95 (1.50–2.54) | 6.69×10⁻⁷ |
| PR negative vs positive | 1.60 (1.30–1.97) | 1.11×10⁻⁵ |
| Black vs White | 1.40 (1.09–1.80) | 0.00863 |

유의하지 않은 결과도 확인했다. Model B에서 Married 대비 Single(`p=0.0855`), Divorced(`p=0.0625`), Widowed(`p=0.266`) 및 Regional 대비 Distant A Stage(`HR=1.36`, 95% CI 0.95–1.95, `p=0.0912`)는 유의하지 않았다.

Schoenfeld residual 검정에서 ER과 PR 항이 FDR 보정 후 비례위험 가정을 위반했다. 따라서 해당 HR은 추적기간 전체의 평균적 연관성으로 제한해 해석했고, ER/PR 층화 모형도 민감도 분석으로 확인했다. 층화 후 공통 계수의 방향 전환은 없고 최대 HR 변화는 6.6%였다.

민감도 분석에서 grade와 differentiation 교체 결과는 동일했고, overall stage와 T/N 표현 변경에서도 공통 HR 방향은 유지됐다. 반면 검사 림프절 수의 조정 HR은 `node_positive_ratio` 사용 시 방향이 바뀌었고, Grade 4는 희소 표본과 극단값 처리에 민감했다. 따라서 이 항목들은 안정적인 독립 효과로 단정하지 않았다.

## 13. 선택적 머신러닝 결과

동일한 환자 분할과 입력 변수로 Cox PH, Penalized Cox, Random Survival Forest를 비교했다. 학습 세트는 3,219명(사건 493건), 테스트 세트는 805명(사건 123건)이었다. 전처리와 하이퍼파라미터 선택은 학습 데이터 내부 5-fold 교차검증에서만 수행했고 테스트 데이터는 최종 평가에 한 번 사용했다.

| 모델 | CV C-index | Test C-index | 평균 time-dependent AUC | IBS |
|---|---:|---:|---:|---:|
| Cox PH | 0.7271 | 0.7457 | 0.7665 | **0.0811** |
| Penalized Cox | **0.7276** | **0.7484** | **0.7698** | 0.0812 |
| Random Survival Forest | 0.7235 | 0.7463 | 0.7639 | 0.0829 |

Penalized Cox의 Test C-index는 일반 Cox보다 0.0027 높았으나 개선 폭은 작았고 IBS는 개선되지 않았다. RSF도 Cox를 일관되게 앞서지 않았다. 따라서 현재 데이터에서는 복잡한 모형이 실질적으로 우월하다는 근거가 확인되지 않았다. 변수 중요도는 예측 기여도로만 해석했다.

## 14. 핵심 인사이트

- N stage, 전체 병기, 양성 림프절 부담은 생존상태와 생존곡선에서 비교적 큰 차이를 보였다.
- 높은 Grade, 큰 종양, ER/PR 음성 상태는 조정 모형에서도 더 높은 사망위험과 연관됐다.
- 연령은 통계적으로 유의했지만 생존자와 사망자 간 단순 차이의 효과크기는 작았다.
- 병기와 림프절 정보를 표현하는 방식에 따라 일부 계수는 달라졌으며, 특히 검사 림프절 수의 조정 계수는 안정적이지 않았다.
- Grade 4와 일부 혼인 상태 범주는 표본이 작아 불확실성이 크다.
- 생존 머신러닝은 일반 Cox 대비 뚜렷한 성능 개선을 제공하지 않았다.

이 결과들은 특정 특성과 생존 결과 사이의 연관성을 보여줄 뿐, 해당 특성이 사망을 유발했거나 개별 환자의 예후를 확정한다는 뜻이 아니다.

## 15. 데이터 누수 및 편향 방지

- 원본과 가공 데이터를 분리하고 원본 CSV를 수정하지 않았다.
- `survival_months`와 `event`는 머신러닝 입력 변수에서 제외하고 결과 변수로만 사용했다.
- 범주형 인코딩과 연속형 스케일링을 Pipeline에 포함해 각 학습 fold에서만 적합했다.
- 테스트 세트는 전처리 적합·변수 선택·하이퍼파라미터 탐색에 사용하지 않았다.
- 환자 ID가 없으므로 동일한 전체 기록의 fingerprint를 그룹으로 만들어 알려진 중복 기록이 train/test 또는 CV fold 사이에 분리되지 않도록 했다.
- Accuracy 대신 검열을 고려한 C-index, time-dependent AUC와 IBS를 사용했다.
- 다중검정에는 FDR 또는 Holm 보정을 적용했고 효과크기와 신뢰구간을 함께 보고했다.
- 변수 간 중복을 고려해 T, N, overall stage를 한 Cox 모형에 무조건 동시에 포함하지 않았다.

## 16. 프로젝트의 한계

- 병원 EMR 원본이 아니라 SEER 기반 가공 공개 데이터이므로 원자료의 모든 정의와 코딩 과정을 확인할 수 없다.
- 치료, 진단일, 재발, 동반질환, 사망원인과 시간에 따라 변하는 공변량이 없다.
- `Status=Dead`는 원인별 사망이 아닌 전체 사건으로 사용했다.
- 환자 식별자가 없어 완전 중복 1건의 실체를 판정할 수 없다.
- 분석 변수에는 결측이 없었지만, 이는 가공 단계에서의 선택 또는 제외 과정을 설명하지 않는다.
- Grade 4, ER−/PR+와 Separated 등 일부 범주는 희소하다.
- ER/PR 항은 Cox 비례위험 가정을 위반했다.
- 내부 train/test 평가만 수행했고 외부 코호트 검증과 성능 차이의 신뢰구간 평가는 수행하지 않았다.
- 관찰자료이므로 잔여 교란, 선택편향과 측정오차를 배제할 수 없다.

## 17. 재현 방법

Python 3.12 환경을 기준으로 한다.

먼저 동일한 원본 데이터를 `data/raw/Breast_Cancer.csv`에 배치하고 SHA-256을 확인한다. 데이터 파일 자체는 저장소에 포함되어 있지 않다.

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python src\preprocessing.py
python src\eda.py
python src\statistical_analysis.py
python src\survival_analysis.py
python src\univariable_cox.py
python src\multivariable_cox.py
python src\sensitivity_analysis.py
python src\survival_ml.py
```

각 단계의 설명과 결과는 `notebooks/01`부터 `06`까지 순서대로 확인할 수 있다. 전체 분석을 다시 실행하기 전 `data/raw/Breast_Cancer.csv`의 SHA-256이 위 기록과 일치하는지 확인한다. 생존 머신러닝 튜닝은 실행 환경에 따라 수분 이상 걸릴 수 있다.

## 18. 향후 개선 방향

- 공식 데이터 사전으로 변수 단위, A Stage 및 병기 코딩 정의를 재확인한다.
- 치료, 동반질환, 사망원인과 진단 시점 정보를 포함한 데이터에서 재검증한다.
- 독립 외부 코호트에서 판별력과 calibration을 평가한다.
- bootstrap으로 C-index·IBS와 모델 간 성능 차이의 신뢰구간을 산출한다.
- 연속형 변수는 제한적 3차 spline으로 비선형성을 평가한다.
- ER/PR의 시간가변 효과 또는 임상적으로 타당한 층화 모형을 추가 검토한다.
- 희소 범주의 사전 정의 통합과 penalized estimation을 검토한다.

## 해석 원칙

본 프로젝트는 교육·포트폴리오 목적의 통계 분석이며 임상 의사결정 도구가 아니다. 보고된 HR, 생존확률과 모델 중요도는 이 데이터에서 관찰된 연관성 또는 예측 기여도를 나타낸다.
