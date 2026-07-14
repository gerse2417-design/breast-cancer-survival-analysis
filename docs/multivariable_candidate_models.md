# 다변량 Cox 후보 모형 제안

## 목적과 제한

이 문서는 단변량 Cox 결과를 이용해 변수를 자동 선택하지 않고, 변수의 역할과 임상적·수학적 중복을 기준으로 후속 다변량 후보 모형을 사전에 제안한다. 이 단계에서는 어떤 다변량 Cox 모형도 적합하지 않았다.

## 단변량 분석의 기준범주와 연속형 단위

### 범주형 기준범주

| 변수 | 기준범주 |
|---|---|
| race | White |
| marital_status | Married (including common law) |
| t_stage | T1 |
| n_stage | N1 |
| overall_stage | IIA |
| differentiation | Well differentiated |
| grade | Grade 1 |
| a_stage | Regional |
| estrogen_status | Positive |
| progesterone_status | Positive |
| hormone_receptor_group | Positive/Positive |

### 연속형 HR 보고 단위

| 변수 | HR 단위 | 주의사항 |
|---|---|---|
| age | 원자료 연령값 5 증가 | 공식 단위는 원 데이터 사전 확인 필요 |
| tumor_size | 원자료 종양크기값 10 증가 | 공식 단위는 원 데이터 사전 확인 필요 |
| regional_nodes_examined | 검사 림프절 5개 증가 | 개수로 처리 |
| regional_nodes_positive | 양성 림프절 5개 증가 | 개수로 처리 |
| node_positive_ratio | 0.10 증가 | 0–1 범위 비율 |

## 희소 범주 경고

- Grade 4 및 `Undifferentiated; anaplastic`: n=19, 사건 9건.
- `hormone_receptor_group=Negative/Positive`: n=27, 사건 6건.
- 이 범주의 HR은 신뢰구간이 넓거나 모형에 따라 불안정할 수 있다. 데이터 의미를 훼손하는 임의 통합은 하지 않고, 범주형 모형과 대체 표현 모형을 비교한다.

## 중복·다중공선성 고려사항

1. `grade`와 `differentiation`은 같은 원문에서 일대일로 파생됐으므로 동시에 포함하지 않는다.
2. `estrogen_status`, `progesterone_status`와 `hormone_receptor_group`을 동시에 포함하지 않는다.
3. `regional_nodes_positive`, `regional_nodes_examined`, `node_positive_ratio`의 분자·분모·비율을 모두 한 모형에 넣지 않는다.
4. `n_stage`, `regional_nodes_positive`, `node_positive_ratio`는 림프절 부담 정보를 중복해 나타낼 수 있다.
5. `t_stage`, `tumor_size`, `overall_stage`는 종양 및 병기 정보를 중복해 나타낼 수 있다.
6. `t_stage`, `n_stage`, `overall_stage`를 모두 한 모형에 포함하지 않는다.
7. `a_stage`와 `overall_stage`는 서로 다른 체계로 보이지만 질병 범위 정보가 중복될 수 있다.

## 후보 모형

### 후보 A: 전체병기 중심 모형

```text
age + race + marital_status + overall_stage + grade + estrogen_status + progesterone_status
```

- 전체병기를 대표 병기 변수로 사용한다.
- `t_stage`, `n_stage`, `tumor_size`, 림프절 부담 변수와 `a_stage`는 주 모형에서 제외해 병기 정보의 중복을 줄인다.
- `grade` 대신 `differentiation`을 넣은 모형은 동일 정보의 코딩 민감도 분석으로만 사용한다.

### 후보 B1: 병기 구성요소 중심 모형

```text
age + race + marital_status + tumor_size + n_stage + grade + estrogen_status + progesterone_status + regional_nodes_examined
```

- `overall_stage` 대신 종양 크기와 N stage를 사용한다.
- N stage와 중복될 수 있는 양성 림프절 수·비율은 제외한다.
- `t_stage`는 `tumor_size`와의 중복 가능성 때문에 제외한다.

### 후보 B2: 측정값 중심 모형

```text
age + race + marital_status + tumor_size + regional_nodes_positive + regional_nodes_examined + grade + estrogen_status + progesterone_status
```

- 범주형 N stage 대신 양성 및 검사 림프절 수를 사용한다.
- `node_positive_ratio`, `n_stage`, `overall_stage`는 제외한다.
- 연속형 변수의 로그위험 선형성을 확인하고 필요하면 spline을 사용한다.

### 후보 B3: 림프절 비율 중심 민감도 모형

```text
age + race + marital_status + tumor_size + node_positive_ratio + regional_nodes_examined + grade + estrogen_status + progesterone_status
```

- B2의 양성 림프절 수를 비율로 대체한다.
- 비율과 검사 수를 함께 사용해 분모 정보의 손실을 줄이되 상관과 VIF를 확인한다.

### 후보 C: 간결한 조합변수 모형

```text
age + race + overall_stage + grade + hormone_receptor_group
```

- 사건 수에 비해 모형 자유도를 줄인 간결한 대안이다.
- 희소한 `Negative/Positive` 수용체 조합의 불안정성을 확인해야 한다.
- ER/PR 개별 변수 모형과 결과를 비교한다.

### 후보 D: A stage 민감도 모형

```text
age + race + marital_status + tumor_size + n_stage + grade + a_stage + estrogen_status + progesterone_status
```

- `A Stage`의 추가 정보가 있는지 평가하는 민감도 후보다.
- `a_stage`와 병기 구성요소 사이의 중복 및 희소 Distant 범주를 확인한다.

## 다음 단계에서 필요한 진단

- 연속형 변수의 로그위험 선형성: 제한적 3차 spline과 선형항 비교.
- 비례위험 가정: scaled Schoenfeld 잔차와 시간 상호작용.
- 다중공선성: 설계행렬, 범주 교차표, 상관계수, VIF 및 조건수.
- 희소 범주와 영향점: dfbeta, deviance residual 및 범주별 사건 수.
- 모형 안정성: bootstrap 내부검증과 optimism 보정 C-index.
- 단변량 PH 점검에서 `a_stage`, ER, PR 및 일부 수용체 조합 항목은 p<0.05였으므로 후속 모형에서 층화 또는 시간가변 효과를 검토한다.

최종 변수 선택은 단변량 p-value의 유의 여부가 아니라 연구 질문, 중복성, 모형 가정, 사건 수와 추정 안정성을 함께 고려해 결정한다.
