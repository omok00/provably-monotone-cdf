# 기존 구현 분석표

아직 소스 코드를 분석하거나 실험하지 않았다. 아래 API 진입점은 공식 문서와 제공 기록을 바탕으로 정했으며, 내부 호출 경로와 경계는 사용할 버전의 소스에서 확인해야 한다.

| 대상 | 진입점 | 버전/커밋 | 내부 경로·분기점 | 상태 |
| --- | --- | --- | --- | --- |
| GSL, 표준정규 CDF | `gsl_cdf_ugaussian_P(x)` | 미정 | 미조사 | API 문서 확인 |
| SciPy, 표준정규 핵심 함수 | `scipy.special.ndtr(x)` | 미정 | 미조사 | API 문서 확인 |
| SciPy, 기존 stats API | `scipy.stats.norm.cdf(x)` | 미정 | ndtr로 이어지는지 해당 버전에서 확인 | 미조사 |
| SciPy, 새 stats API | `scipy.stats.Normal(mu=0, sigma=1).cdf(x)` | 미정 | 기본 method와 formula 경로를 구분해 확인 | API 문서 확인 |

SciPy의 `Normal.cdf` 문서는 여러 계산 전략을 설명한다. 문서에 열거된 전략이 모두 Normal에 구현돼 있다고 가정하지 않으며, 실행한 method도 결과에 남긴다. [공식 문서](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.Normal.cdf.html)

GSL의 P와 Q는 각각 하위·상위 누적확률 API다. 최초 비교 대상은 P이며, Q는 꼬리 계산을 이해하기 위해 조사한다. [GSL 문서](https://www.gnu.org/software/gsl/doc/html/randist.html#the-gaussian-distribution)

`ndtr`는 표준정규분포 누적확률 함수다. 내부 구현은 배포 버전에 따라 확인한다. [SciPy 문서](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ndtr.html)

## 버전별 조사 양식

각 구현마다 아래 표를 복사해 채운다.

| 항목 | 기록할 내용 |
| --- | --- |
| 소스 | 저장소 URL, release tag, commit SHA, 파일·함수·행 링크 |
| 빌드 | OS, CPU, 컴파일러, 옵션, FMA, libm, subnormal 처리 |
| 호출 경로 | 공개 API → 표준화/dispatch → 실제 수치 함수 |
| 내부 함수 | erf/erfc/exp 및 polynomial/rational evaluation 여부 |
| 분기 | 정확한 조건식, 상수의 값과 형식, 경계가 속하는 쪽 |
| 변환 | 대칭성, 스케일링, `1 - q`, 인수 축소 |
| 극단 영역 | 0/1 포화, underflow, NaN, ±∞, ±0 |
| 위반 | 탐색 설정, 발견 입력 비트, 경계/내부 위치 |
| 오차 | 기준값 방식, 표본 최대오차, 인증한 상한 여부 |

“비슷한 erf/erfc 식을 쓴다”는 이유만으로 두 라이브러리가 같은 구현을 사용한다고 결론 내리지 않는다. 호출 함수와 실제 소스, 빌드 환경을 확인한다.
