# Breast Cancer 데이터 품질 점검 보고서

## 점검 범위

- 요청 파일명: `Breast_Cancer.csv`
- 실제 점검 파일: `data/raw/seer_breast_cancer.csv`
- 주의: 정확한 이름의 `Breast_Cancer.csv`는 작업공간과 상위 문서 폴더에서 발견되지 않아 기존 원본 후보를 읽기 전용으로 점검했다.
- 원본 수정, 결측 대체, 중복 제거, 컬럼명 변경 및 모델링은 수행하지 않았다.

## 핵심 요약

| 항목 | 결과 |
|---|---:|
| 행 × 열 | 4,024 × 16 |
| 전체 결측 | 4,024개(모두 `Unnamed: 3`) |
| 완전 중복 행 | 1행(0-based index 1010이 1009와 동일) |
| `Status=Alive` | 3,408명(84.69%) |
| `Status=Dead` | 616명(15.31%) |
| 생존기간 | 1–107개월, 중앙값 73개월 |
| 양성 림프절 > 검사 림프절 | 0건 |
| 관찰값 문자열 앞뒤 공백 | 0건 |
| 컬럼명 후행 공백 | 2개(`Race `, `T Stage `) |
| 표준 병기 조합 불일치 | 0건 |

## 1. 구조와 컬럼

전체 컬럼은 다음과 같다.

1. `Age` — `int64`
2. `Race ` — `object` (컬럼명 끝 공백 1개)
3. `Marital Status` — `object`
4. `Unnamed: 3` — `float64` (전체 결측)
5. `T Stage ` — `object` (컬럼명 끝 공백 1개)
6. `N Stage` — `object`
7. `6th Stage` — `object`
8. `Grade` — `object`
9. `A Stage` — `object`
10. `Tumor Size` — `int64`
11. `Estrogen Status` — `object`
12. `Progesterone Status` — `object`
13. `Regional Node Examined` — `int64`
14. `Reginol Node Positive` — `int64` (`Regional`의 철자 오류 추정)
15. `Survival Months` — `int64`
16. `Status` — `object`

앞부분과 뒷부분 5행은 재현 가능한 노트북에 표 형태로 포함했다. 첫 행의 생존기간은 1개월, 마지막 행들은 107개월이며 파일이 생존기간 기준으로 정렬됐을 가능성이 높다. 분석 분할 시 현재 행 순서를 무작위 표본으로 간주하지 않는 것이 좋다.

## 2. 결측치와 중복

| 컬럼 | 결측 수 | 결측률 |
|---|---:|---:|
| `Unnamed: 3` | 4,024 | 100.00% |
| 나머지 15개 컬럼 | 각 0 | 0.00% |

완전히 동일한 행은 1개다. 0-based index 1009와 1010이 동일하며, 환자 식별자가 없어 실제 중복 환자인지 서로 다른 동일 특성 환자인지 확정할 수 없다. 따라서 현 단계에서는 제거하지 않았다.

## 3. 고유값 개수

| 변수 | 고유값 수 |
|---|---:|
| Age | 40 |
| Race | 3 |
| Marital Status | 5 |
| Unnamed: 3 | 0 |
| T Stage | 4 |
| N Stage | 3 |
| 6th Stage | 5 |
| Grade | 4 |
| A Stage | 2 |
| Tumor Size | 110 |
| Estrogen Status | 2 |
| Progesterone Status | 2 |
| Regional Node Examined | 54 |
| Reginol Node Positive | 38 |
| Survival Months | 107 |
| Status | 2 |

## 4. 범주형 변수 실제 값과 빈도

| 변수 | 값: 빈도 |
|---|---|
| Race | White: 3,413; Other: 320; Black: 291 |
| Marital Status | Married: 2,643; Single: 615; Divorced: 486; Widowed: 235; Separated: 45 |
| T Stage | T1: 1,603; T2: 1,786; T3: 533; T4: 102 |
| N Stage | N1: 2,732; N2: 820; N3: 472 |
| 6th Stage | IIA: 1,305; IIB: 1,130; IIIA: 1,050; IIIB: 67; IIIC: 472 |
| Grade | Moderately differentiated; Grade II: 2,351; Poorly differentiated; Grade III: 1,111; Well differentiated; Grade I: 543; Undifferentiated; anaplastic; Grade IV: 19 |
| A Stage | Regional: 3,932; Distant: 92 |
| Estrogen Status | Positive: 3,755; Negative: 269 |
| Progesterone Status | Positive: 3,326; Negative: 698 |
| Status | Alive: 3,408; Dead: 616 |

`Other`의 실제 원문은 `Other (American Indian/AK Native, Asian/Pacific Islander)`이고, `Married`와 `Single`의 실제 원문에는 각각 부연 설명이 포함돼 있다. 위 표의 축약은 가독성을 위한 것이며 노트북 출력에는 원문이 그대로 표시된다.

## 5. 연속형 변수 기술통계

| 변수 | 평균 | 표준편차 | 최소 | Q1 | 중앙값 | Q3 | 최대 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Age | 53.97 | 8.96 | 30 | 47 | 54 | 61 | 69 |
| Tumor Size | 30.47 | 21.12 | 1 | 16 | 25 | 38 | 140 |
| Regional Node Examined | 14.36 | 8.10 | 1 | 9 | 14 | 19 | 61 |
| Reginol Node Positive | 4.16 | 5.11 | 1 | 1 | 2 | 5 | 46 |
| Survival Months | 71.30 | 22.92 | 1 | 56 | 73 | 90 | 107 |

수치 범위 점검에서 연령 0–120세 밖, 종양 크기 0 이하, 검사 림프절 0 이하, 양성 림프절 음수, 생존기간 0 이하인 사례는 모두 0건이었다.

## 6. 생존기간과 클래스 분포

`Survival Months`는 1–107개월이고 평균 71.30개월, 중앙값 73개월, IQR 56–90개월이다.

| 생존기간 구간 | 빈도 |
|---|---:|
| 1–12개월 | 71 |
| 13–24개월 | 114 |
| 25–36개월 | 117 |
| 37–60개월 | 964 |
| 61–84개월 | 1,456 |
| 85–108개월 | 1,302 |

사망은 616명(15.31%)으로 사건 비율이 낮다. 향후 분석에서는 단순 정확도보다 검열을 반영한 생존분석을 사용하고 사건 수를 기준으로 모형 복잡도를 제한할 필요가 있다.

## 7. 문자열·컬럼명 품질

- 문자열 관찰값에서 앞 또는 뒤 공백은 발견되지 않았다.
- `Race `와 `T Stage ` 컬럼명에는 후행 공백이 1개씩 있다.
- `Reginol Node Positive`는 `Regional Node Positive`의 철자 오류로 보인다.
- `Unnamed: 3`은 100% 결측인 이름 없는 열이다.
- 공백, 대문자 및 숫자로 시작하는 컬럼명이 혼재해 코드 작성 시 따옴표 접근이 필요하다.

## 8. 림프절 논리 점검

`Reginol Node Positive > Regional Node Examined`인 사례는 0건이다. 양성 림프절 최솟값이 1이므로 N1–N3만 포함된 코호트의 선정 기준과는 일관되지만, N0 환자가 제외된 이유는 데이터 설명서에서 확인할 필요가 있다.

## 9. Grade와 differentiation 대응관계

별도의 `Differentiation` 컬럼은 없다. 대신 `Grade`의 네 값이 분화도와 등급을 일대일로 함께 담고 있다.

| 분화도 | Grade | 빈도 |
|---|---|---:|
| Well differentiated | I | 543 |
| Moderately differentiated | II | 2,351 |
| Poorly differentiated | III | 1,111 |
| Undifferentiated; anaplastic | IV | 19 |

원본 헤더에는 `Marital Status` 다음에 빈 컬럼이 하나 있어, 내보내기 과정에서 원래의 `Differentiate` 컬럼명이 유실되고 값이 `Grade`에 결합됐을 가능성도 있다. 데이터 사전 또는 원 배포본과 대조하기 전에는 임의 분리하지 않는 것이 안전하다.

## 10. T, N, overall stage 일관성

관찰된 12개 조합은 다음과 같다.

| T | N | Overall stage | n |
|---|---|---|---:|
| T1 | N1 | IIA | 1,305 |
| T1 | N2 | IIIA | 211 |
| T1 | N3 | IIIC | 87 |
| T2 | N1 | IIB | 1,130 |
| T2 | N2 | IIIA | 428 |
| T2 | N3 | IIIC | 228 |
| T3 | N1 | IIIA | 262 |
| T3 | N2 | IIIA | 149 |
| T3 | N3 | IIIC | 122 |
| T4 | N1 | IIIB | 35 |
| T4 | N2 | IIIB | 32 |
| T4 | N3 | IIIC | 35 |

이 데이터에 적용되는 AJCC 6판 병기 조합 규칙과 대조했을 때 불일치 조합은 0건이다. 다만 다음은 추가 확인이 필요하다.

- `A Stage=Distant` 92건이 모두 IIIB(24건) 또는 IIIC(68건)이다. `A Stage`가 SEER summary stage라면 AJCC overall stage와 직접 일치하지 않을 수 있으므로 오류로 단정하지 않고 정의 확인 대상으로 분류한다.
- T1은 모두 20mm 이하, T2는 모두 21–50mm로 크기 기준과 일치했다. T3 중 7건은 종양 크기가 50mm 이하로 기록됐다. T 병기는 크기 외 침범 정보의 영향을 받을 수 있으나, 원 변수 정의 및 코딩 근거 확인이 권장된다.

## 발견 문제와 수정 권장안

아래는 권장안일 뿐이며 이번 점검에서는 적용하지 않았다.

1. 원 배포본·데이터 사전으로 파일명, 빈 열, Grade/Differentiation 구조를 먼저 확인한다.
2. 확인 후 컬럼명 후행 공백을 제거하고 일관된 `snake_case`로 정규화한다.
3. 철자 오류가 맞다면 `Reginol Node Positive`를 `regional_node_positive`로 명시적으로 매핑한다.
4. `Unnamed: 3`이 실제로 불필요한 빈 열인지 확인한 뒤 제거한다.
5. 완전 중복 1행은 환자 ID 부재를 고려해 제거 전 원자료와 대조하고, 처리 결정을 기록한다.
6. Grade 문자열을 분화도와 등급으로 분리할 경우 원문 컬럼을 보존하고 검증 규칙을 함께 둔다.
7. `A Stage=Distant`와 IIIB/IIIC의 의미, T3이면서 크기 50mm 이하인 7건을 데이터 사전과 대조한다.
8. 원본은 계속 읽기 전용으로 보존하고 모든 정제는 별도 processed 파일에서 수행한다.

