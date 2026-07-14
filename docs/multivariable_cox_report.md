# 다변량 Cox 비례위험 회귀분석 보고서

## 분석 원칙

두 모형은 결과를 확인한 뒤 stepwise 방식으로 선택하지 않고 변수의 역할과 중복성을 기준으로 사전 정의했다. 결과는 관찰자료에서 다른 포함 변수를 조정한 사망위험의 연관성으로 해석하며 인과효과로 해석하지 않는다.

## 변수 중복성 검토

| 변수 쌍 | 측정값 | 결정 |
|---|---:|---|
| tumor_size–t_stage | Spearman ρ=0.895 | 같은 모형에 포함하지 않음 |
| regional_nodes_positive–node_positive_ratio | ρ=0.657 | 분자와 비율을 함께 포함하지 않음 |
| regional_nodes_positive–n_stage | ρ=0.821 | Model B에서는 n_stage만 사용 |
| node_positive_ratio–n_stage | ρ=0.610 | Model B에서는 n_stage만 사용 |
| differentiation–grade | 완전한 일대일 대응 | grade만 사용 |
| a_stage–overall_stage | Cramér’s V=0.426 | 서로 다른 모형에 배치 |

두 모형 모두 `t_stage`, `n_stage`, `overall_stage`를 동시에 포함하지 않는다. Model A는 `overall_stage`, Model B는 `tumor_size`, `n_stage`, `a_stage`를 사용한다.

## 사전 정의 모형

### Model A: 전체병기 중심

```text
age + race + marital_status + overall_stage + grade
+ estrogen_status + progesterone_status
```

### Model B: 병기 구성요소 중심

```text
age + race + marital_status + tumor_size + regional_nodes_examined
+ n_stage + a_stage + grade + estrogen_status + progesterone_status
```

연령은 원자료 값 5 증가, 종양 크기는 원자료 값 10 증가, 검사 림프절 수는 5개 증가 단위로 재척도화했다. 연령과 종양 크기의 공식 단위는 원 데이터 사전 확인이 필요하다.

## 다중공선성

- Model A 최대 VIF: 2.38.
- Model B 최대 VIF: 2.37.
- 두 모형 모두 일반적으로 심각한 다중공선성을 의심하는 수준의 VIF는 관찰되지 않았다.
- 더미변수별 VIF만으로 범주형 변수 전체의 중복성을 완전히 평가할 수 없으므로 위의 원변수 연관성과 설계 근거를 함께 사용했다.

## 모형 적합도 비교

| 지표 | Model A | Model B |
|---|---:|---:|
| N / 사건 | 4,024 / 616 | 4,024 / 616 |
| 모수 수 | 16 | 17 |
| Partial log-likelihood | -4697.64 | -4688.59 |
| Partial AIC | 9427.28 | 9411.19 |
| 사건 수 기반 partial BIC | 9498.05 | 9486.38 |
| Concordance index | 0.7363 | 0.7377 |
| LR test p-value | 4.02e-84 | 3.42e-87 |

Model B는 Model A보다 partial AIC가 16.09, partial BIC가 11.67 낮고 C-index가 0.0014 높았다. 두 모형은 비중첩 모형이므로 두 모형 사이의 likelihood-ratio 검정은 수행하지 않고 정보기준과 판별력을 비교했다. C-index 차이는 매우 작으므로 Model B가 실질적으로 크게 우월하다고 과장하지 않는다.

## 주요 조정 연관성

### Model A

- age, 5단위 증가: HR 1.11 (95% CI 1.06–1.16).
- Black vs White: HR 1.45 (1.13–1.87).
- Grade 3 vs 1: HR 2.14 (1.51–3.02).
- Grade 4 vs 1: HR 5.08 (2.44–10.57); 희소 범주이므로 불확실성이 크다.
- ER Negative vs Positive: HR 1.90 (1.46–2.47).
- PR Negative vs Positive: HR 1.62 (1.32–1.99).
- IIIC vs IIA: HR 4.99 (3.88–6.43).

### Model B

- age, 5단위 증가: HR 1.11 (95% CI 1.06–1.17).
- tumor_size, 10단위 증가: HR 1.07 (1.03–1.11).
- regional_nodes_examined, 5개 증가: HR 0.91 (0.86–0.96).
- Black vs White: HR 1.40 (1.09–1.80).
- Grade 3 vs 1: HR 2.27 (1.60–3.21).
- Grade 4 vs 1: HR 4.82 (2.31–10.08); 희소 범주이므로 불확실성이 크다.
- ER Negative vs Positive: HR 1.95 (1.50–2.54).
- PR Negative vs Positive: HR 1.60 (1.30–1.97).
- N2 vs N1: HR 1.98 (1.62–2.42).
- N3 vs N1: HR 3.68 (2.94–4.62).
- Distant vs Regional: HR 1.36 (0.95–1.95), p=0.091.

검사 림프절 수의 HR<1을 검사 자체의 보호효과로 해석할 수 없다. 이는 병기, 검사 범위, 선택 과정 및 측정되지 않은 치료·진료 특성과 연관된 지표일 수 있다.

## 비례위험 가정

Scaled Schoenfeld 잔차의 rank 변환 검정에 각 모형 내 BH-FDR 보정을 적용했다.

- Model A 위반 항목: `estrogen_status=Negative`, `progesterone_status=Negative`.
- Model B 위반 항목: `estrogen_status=Negative`, `progesterone_status=Negative`.
- 그 밖의 항목은 FDR 0.05 기준에서 위반이 확인되지 않았다. 이는 가정이 참임을 증명하는 것은 아니다.

따라서 ER·PR의 단일 HR은 전체 관찰기간에 걸친 평균적 상대위험으로만 제한적으로 해석한다. 후속 대안은 다음과 같다.

1. ER·PR과 로그시간 또는 구간시간의 상호작용을 둔 extended Cox 모형.
2. `hormone_receptor_group`으로 층화한 Cox 모형. 이 경우 수용체 상태 자체의 HR은 추정하지 않는다.
3. 임상적으로 정당한 시간구간을 사전에 정의한 piecewise HR.
4. RMST 기반 조정 또는 유연모수 생존모형 검토.

## 영향점과 잔차

- dfbeta 기준 `2/sqrt(n)`을 초과한 행: 두 모형 모두 0건.
- 절대 deviance residual >3: Model A 17건, Model B 15건.
- 가장 큰 절대 dfbeta는 Model A 0.0143, Model B 0.0180으로 사전 경고 기준보다 작았다.
- 잔차가 큰 행은 자동 제거하지 않았다. 원자료 오류 여부를 확인하고 포함·제외 민감도 분석이 필요하다.
- deviance residual 계산 과정에서 극단적인 사건·검열 패턴에 대한 수치 경고가 발생했으나 잔차 파일은 생성됐고 적합 자체는 수렴했다.

## 최종 선택

현재 비교에서는 **Model B를 작업용 최종 후보 모형**으로 선택한다.

선택 근거:

1. 종양 크기, N stage와 검사 림프절 수를 직접 사용해 병기 구성요소를 분리한다.
2. 전체병기와 T/N 병기의 중복 투입을 피했다.
3. 모든 VIF가 2.37 이하로 다중공선성 우려가 낮았다.
4. Model A보다 partial AIC와 partial BIC가 낮았다.
5. C-index도 소폭 높았고 영향점 경고 수가 더 적었다.

다만 ER·PR의 PH 위반이 해결되지 않았으므로 Model B를 가정이 완전히 충족된 확정 모형으로 부르지 않는다. 다음 단계에서 시간가변 계수 또는 수용체 상태 층화 민감도 분석으로 결과의 강건성을 확인해야 한다.

## 최종 후보 모형의 장점

- 변수 중복을 사전에 줄였고 병기 구성요소의 조정 연관성을 개별적으로 볼 수 있다.
- 사건 616건에 대해 17개 모수로 과도한 자유도 사용을 피했다.
- VIF와 영향점 진단에서 뚜렷한 불안정성이 관찰되지 않았다.
- 적합도와 판별력이 Model A보다 소폭 개선됐다.

## 한계

- ER·PR의 비례위험 가정이 위배됐다.
- Grade 4는 사건 9건인 희소 범주여서 HR가 불안정할 수 있다.
- 연속형 변수의 로그위험 선형성을 spline과 비교하지 않은 상태다.
- 치료, 동반질환, 재발, 추적 과정과 사망원인이 없어 잔여 교란이 예상된다.
- 검사 림프절 수 및 A stage의 조정계수는 선택·측정 과정의 영향을 받을 수 있다.
- 같은 자료에서 모형을 비교·선택했으므로 외부 검증 없이 일반화 성능을 주장할 수 없다.
- C-index 차이는 작고 임상적 우월성을 의미하지 않는다.
