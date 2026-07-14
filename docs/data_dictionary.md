# 유방암 생존분석 데이터 사전

## 작성 기준

- 대상 파일: `data/raw/seer_breast_cancer.csv`
- 이 문서는 데이터 품질 점검에서 **실제로 확인된 컬럼명과 값**을 기준으로 작성했다.
- 정확한 이름의 `Breast_Cancer.csv`는 작업공간에서 발견되지 않았다.
- 아래의 “정리 후 변수명”과 “전처리 방법”은 향후 적용을 위한 권장안이며, 현재 원본 데이터에는 적용하지 않았다.
- 병기 및 임상 변수의 상세한 의학적 정의는 데이터만으로 확정하지 않았다. 원 배포본의 데이터 사전과 해당 코딩 기준을 별도로 확인해야 한다.

## 변수별 데이터 사전

| 원본 변수명 | 정리 후 변수명 | 데이터 유형 | 값 또는 단위 | 분석에서의 역할 | 전처리 방법 | 주의사항 |
|---|---|---|---|---|---|---|
| `Age` | `age` | 정수형 | 30–69; 단위는 데이터만으로 확정할 수 없으나 변수명상 연령으로 추정 | 인구학적 설명변수 | 수치형으로 유지하고 범위·이상치를 재검증 | 진단 시점 연령인지 등 기준 시점은 원 데이터 사전 확인 필요 |
| `Race ` | `race` | 범주형 문자열 | `White`, `Black`, `Other (American Indian/AK Native, Asian/Pacific Islander)` | 인구학적 설명변수 및 층화 후보 | 컬럼명의 후행 공백 제거; 값은 원문 보존; 분석 시 범주형 처리 | `Other`가 여러 집단을 통합한다. 세부 인종·민족 구분은 이 데이터로 복원할 수 없음 |
| `Marital Status` | `marital_status` | 범주형 문자열 | `Married (including common law)`, `Single (never married)`, `Divorced`, `Widowed`, `Separated` | 인구학적·사회적 설명변수 | `snake_case` 컬럼명으로 변경; 범주형 처리 | 혼인 상태의 측정 시점과 사회적 의미는 데이터만으로 확정할 수 없음 |
| `Unnamed: 3` | 미정 | 실수형으로 읽히나 실제 값 없음 | 4,024건 모두 결측 | 분석 역할 없음; 스키마 점검 대상 | 원 배포본과 대조해 의미가 없는 빈 열인지 확인한 뒤 제거 여부 결정 | `differentiate` 컬럼명이 유실된 자리일 가능성을 배제할 수 없으나 데이터만으로 확정할 수 없음 |
| `T Stage ` | `t_stage` | 순서가 있는 범주형 문자열 | `T1`, `T2`, `T3`, `T4` | 종양 관련 병기 설명변수; Kaplan–Meier 층화 및 회귀 후보 | 컬럼명의 후행 공백 제거; 범주형으로 명시; 임의 숫자 변환 금지 | 상세 의학적 의미와 코딩 기준은 별도 확인 필요. `Tumor Size` 및 `6th Stage`와 정보가 중복될 수 있음 |
| `N Stage` | `n_stage` | 순서가 있는 범주형 문자열 | `N1`, `N2`, `N3` | 림프절 관련 병기 설명변수; Kaplan–Meier 층화 및 회귀 후보 | 범주형으로 명시; 필요 시 순서 정보를 별도로 정의 | N0가 존재하지 않는다. 코호트 선정 기준인지 확인 필요. `Reginol Node Positive` 및 `6th Stage`와 정보 중복 가능 |
| `6th Stage` | `overall_stage` | 순서가 있는 범주형 문자열 | `IIA`, `IIB`, `IIIA`, `IIIB`, `IIIC` | 전체 병기 설명변수; 주요 생존곡선 층화 변수 | 의미가 명확하도록 `overall_stage`로 변경; 범주 순서를 명시 | 데이터에서 관찰된 T/N 조합과는 일관적이었다. 어떤 병기 체계의 어떤 판인지에 대한 공식 정의는 원 데이터 사전 확인 필요. T/N 병기와 동시 투입 시 중복·다중공선성 검토 필요 |
| `Grade` | `grade_raw` | 범주형 문자열 | `Well differentiated; Grade I`, `Moderately differentiated; Grade II`, `Poorly differentiated; Grade III`, `Undifferentiated; anaplastic; Grade IV` | 병리학적 특성 설명변수 | 원문은 `grade_raw`로 보존; 공식 정의 확인 후에만 분화도와 등급을 별도 변수로 파싱 | 현재 열은 분화도 표현과 Grade가 한 문자열에 결합돼 있다. 분화도와 Grade가 독립적으로 측정된 두 변수인지 데이터만으로 알 수 없음 |
| `A Stage` | `a_stage` | 범주형 문자열 | `Regional`, `Distant` | 질병 범위 관련 설명변수 또는 층화 후보 | 범주형으로 유지하고 원문 보존 | `6th Stage`와 다른 체계일 가능성이 있다. `Distant` 92건이 모두 IIIB 또는 IIIC로 기록돼 있으므로 두 변수를 같은 병기 체계로 간주하면 안 됨. 정확한 정의는 별도 확인 필요 |
| `Tumor Size` | `tumor_size` | 정수형 | 1–140; 단위는 데이터만으로 확정 불가 | 종양 관련 연속형 설명변수 | 수치형 유지; 단위 확인; 분포와 극단값 검토 | T1·T2는 관찰된 크기 범위와 일정한 패턴을 보였으나 T3 중 7건은 50 이하이다. 병기 기준을 크기만으로 재구성하지 말 것 |
| `Estrogen Status` | `estrogen_status` | 이진 범주형 문자열 | `Positive`, `Negative` | 수용체 상태 설명변수 및 생존곡선 층화 후보 | 이진 범주형으로 명시; 원문을 보존 | 검사 방법, 판정 기준 및 측정 시점은 데이터에 없음 |
| `Progesterone Status` | `progesterone_status` | 이진 범주형 문자열 | `Positive`, `Negative` | 수용체 상태 설명변수 및 생존곡선 층화 후보 | 이진 범주형으로 명시; 원문을 보존 | 검사 방법, 판정 기준 및 측정 시점은 데이터에 없음 |
| `Regional Node Examined` | `regional_nodes_examined` | 정수형 | 1–61; 개수로 해석 가능하나 공식 정의 확인 필요 | 림프절 평가 범위를 나타내는 연속형 설명변수 | 정수형 유지; 0 이하 및 극단값 점검 | 어떤 림프절과 검사 방법을 포함하는지는 데이터만으로 알 수 없음. 양성 림프절 수와 함께 사용할 때 강한 상관·비율 구조를 검토해야 함 |
| `Reginol Node Positive` | `regional_nodes_positive` | 정수형 | 1–46; 개수로 해석 가능하나 공식 정의 확인 필요 | 림프절 양성 부담을 나타내는 연속형 설명변수 | 원본 철자를 수정한 표준 변수명으로 명시적 매핑; 정수형 유지; 검사 수보다 큰지 검증 | `Reginol`은 `Regional`의 철자 오류로 추정된다. 현재 데이터에서 검사 림프절 수보다 큰 사례는 0건. N Stage와 정보 중복 가능 |
| `Survival Months` | `survival_months` | 정수형 | 1–107; 변수명상 개월 | 생존분석의 시간 변수 | 양의 수인지 검증하고 수치형으로 유지 | 시간의 시작점과 관찰 종료 기준은 데이터만으로 확정할 수 없음. `Status`와 함께 사용해야 하며 단순 평균 비교만으로 생존을 평가하지 않음 |
| `Status` | `status` / `event` | 이진 범주형 문자열 | `Alive` 3,408건, `Dead` 616건 | 생존분석의 사건·검열 지표 | 원문 `status` 보존; 분석용 `event`는 `Dead=1`, `Alive=0`으로 별도 생성하는 방안 권장 | `Alive`를 우측 검열로 처리하려면 마지막 추적 시점의 상태라는 전제가 필요하다. 사망원인이 없어 전체 사망인지 질병 특이 사망인지 데이터만으로 확정할 수 없음 |

## 중요 변수 구분

### T Stage, N Stage, 6th Stage

- `T Stage `, `N Stage`, `6th Stage`는 서로 다른 원본 컬럼이다.
- 관찰된 `T Stage `는 T1–T4, `N Stage`는 N1–N3, `6th Stage`는 IIA–IIIC이다.
- 데이터에서 관찰된 12개 T/N/전체병기 조합은 품질 점검에 사용한 조합 규칙과 일치했다.
- 세 변수의 상세 의학적 정의나 공식 변환 규칙은 원 배포본의 코딩 문서 확인 전까지 확정하지 않는다.
- 세 변수를 동일한 회귀모형에 함께 투입하면 중복 정보가 생길 수 있으므로 모델링 단계에서 변수 선택과 다중공선성을 검토해야 한다.

### A Stage와 6th Stage

- `A Stage`는 `Regional`과 `Distant` 두 값이고, `6th Stage`는 IIA–IIIC의 다섯 값이다.
- 두 변수의 값 체계가 다르므로 동일한 “전체 병기” 변수로 합치지 않는다.
- `A Stage=Distant` 92건은 `6th Stage=IIIB` 24건과 `IIIC` 68건으로 구성된다.
- 이 조합은 두 컬럼이 서로 다른 분류 체계를 사용할 가능성을 시사하지만, 데이터만으로 의미를 확정할 수 없다.

### differentiate와 Grade

- 현재 CSV에는 이름이 `differentiate` 또는 `Differentiate`인 독립 컬럼이 없다.
- `Grade`의 각 문자열에는 분화도 표현과 Grade I–IV가 함께 들어 있다.
- 향후 분리가 필요하다면 다음처럼 원문 보존을 전제로 별도 파생변수를 두는 방안을 검토할 수 있다.
  - `grade_raw`: 원본 문자열
  - `differentiation`: `Well differentiated`, `Moderately differentiated`, `Poorly differentiated`, `Undifferentiated; anaplastic`
  - `grade`: `I`, `II`, `III`, `IV`
- 다만 이 분리가 원래 데이터 설계와 일치하는지는 원 데이터 사전 확인 전까지 보장할 수 없으므로 아직 적용하지 않는다.

### Regional Node Examined와 Reginol Node Positive

- 두 변수는 별개의 정수형 컬럼이다.
- 관찰 범위는 각각 1–61과 1–46이다.
- 현재 데이터에서 `Reginol Node Positive > Regional Node Examined`인 사례는 없다.
- 향후 양성 비율을 만들 수는 있지만, 검사 수가 분모가 되므로 0 여부와 측정 의미를 먼저 확인해야 한다. 현재 검사 수 최솟값은 1이다.

### Survival Months와 Status

- `Survival Months`는 시간 변수이고 `Status`는 관찰 종료 상태를 나타내는 범주형 변수다.
- 생존분석에서는 두 변수를 반드시 함께 사용한다.
- `Dead`를 사건으로, `Alive`를 검열로 코딩하는 방안은 가능하지만, 상태의 기준 시점과 추적 정의를 공식 문서에서 확인해야 한다.
- `Status`만 목표로 하는 일반 분류는 관찰기간 차이와 검열을 반영하지 못한다.

## 전처리 전 확인이 필요한 사항

1. `Unnamed: 3`이 단순 빈 열인지, 유실된 변수의 자리인지 확인한다.
2. 원 배포본에서 `differentiate`와 `Grade`가 별도 변수였는지 확인한다.
3. `6th Stage`와 `A Stage`의 공식 코딩 체계와 관계를 확인한다.
4. `Tumor Size`, `Regional Node Examined`, `Reginol Node Positive`, `Survival Months`의 공식 단위와 산출 기준을 확인한다.
5. `Status`의 사건 정의, 사망원인 포함 여부 및 검열 기준을 확인한다.
6. N0가 없는 이유와 코호트 선정 기준을 확인한다.

현재 단계에서는 위 권장 전처리를 데이터에 적용하지 않았다.
