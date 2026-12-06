# 합성으로 증명되는 단조 CDF — 분산 계산법과 인증 검사기

2026-12-02. 지도교수의 두 질문 가운데 첫째, **“correctly rounded libm으로 어떤 CDF를 단조롭게 구현할 수 있는가?”** 에 대한 구현·증명·측정 결과다. 둘째 질문(그렇게 안 되는 CDF)에 대해서는 경계가 어디인지와 correct rounding으로 넘어가는 경로를 정리했다.

보장의 종류를 먼저 구분한다.

| 산출물 | 보장 | 근거 |
| --- | --- | --- |
| `monocdf` 검사기가 인증한 식 | NaN이 아닌 모든 binary64 입력에서 단조 비감소, 출력이 NaN이 아님 | 아래 계산법의 유도. 표본 검사가 아니다 |
| 계산법 자체 | 규칙이 건전함 | 손 증명(§2)과 Lean 4 기계 검증([Variance.lean](../formal/Variance.lean), 정리 64개) |
| Ziv 평가기 7종 | 반환값이 correctly rounded, 따라서 단조. 입력마다 유한 종료 | 방향 반올림 포함 구간과 초월수 정리(§5) |
| 정확도(ULP) 수치 | **측정값**이며 상한 증명이 아니다 | 320비트 이상 참조값과의 표본 비교 |

전제는 기존 문서와 같다: 최근접 짝수 반올림, 점진적 언더플로, FMA 수축 금지(`-ffp-contract=off`), 그리고 CORE-MATH 커널의 correct rounding 계약.

## 1. 핵심 아이디어

최근접 반올림 `RN`은 단조 비감소다. 그러므로 실수 연산 `g`가 한 인수에 대해 단조이면 실제 연산 `RN(g(·))`도 같은 방향으로 단조다. 방향은 **계산된** 피연산자의 부호에만 의존한다(예: `a*b`는 `b≥0`이면 `a`에 대해 증가, `b≤0`이면 감소).

부호 조건은 어떻게 확인하는가? 이미 단조로 인증된 부분식은 구간의 **양 끝점에서 최솟값·최댓값**을 가진다. 따라서 부분식의 값 범위는 프로그램을 끝점 두 곳에서 실제로 실행해 **정확히**(과대근사가 아니라) 얻는다. 모든 부가 조건이 유한 번의 실제 실행으로 결정된다.

분기도 같은 방식이다. 두 분기가 각각 단조이면, 전체 단조성은 **경계 양옆 두 입력에서의 한 번의 비교** `left(pred(b)) ≤ right(b)`와 동치다. 이 비교가 실패하면 그것이 곧 인접한 두 입력의 실제 역전, 즉 반례다.

## 2. 계산법

식은 입력 `x` 하나에 대한 부동소수점 프로그램이다. 산술 노드 하나가 IEEE 연산 한 번, 커널 호출 하나가 correctly rounded 함수 호출 한 번이다. 분산은 `up`(비감소), `down`(비증가), `const` 세 가지다.

| 노드 | 분산 규칙 | NaN을 배제하는 조건 |
| --- | --- | --- |
| `x`, 상수 | `up`, `const` | — |
| `-a` | 뒤집힘 | — |
| `a + b` | 두 분산이 같은 방향이어야 함(`const`는 중립) | `inf-inf`가 불가능 |
| `a * b` | 각 인수의 기여 = 상대 인수가 `≥0`이면 그대로, `≤0`이면 뒤집힘; 두 기여가 일치 | `0*inf`가 불가능 |
| `t * t` (같은 값) | `t≥0`이면 그대로, `t≤0`이면 뒤집힘 | 없음 |
| `a / b` | 분모의 부호가 엄격히 일정. 분자 기여는 분모 부호를 따르고, 분모 기여는 분자가 `≥0`이면 뒤집힘 | `inf/inf` 불가능, 분모≠0 |
| `fma(a,b,c)` | 곱과 합의 규칙을 반올림 한 번으로 | 위와 같음 |
| `exp, expm1, log, log1p, erf, atanpi, asinpi, sqrt, floor` | 유지 | 정의역(`log`는 `≥0` 등) |
| `erfc` | 뒤집힘 | — |
| `pow(t, k)`, 상수 `k>0` | 유지 | `t≥0` |
| `min, max` | 합과 같음 | — |
| `key < b₁ ? e₁ : … : eₙ` | `key`가 비감소, 각 분기가 같은 방향, 인접 분기의 접합 비교 통과 | — |

**정리(건전성).** 식 `e`가 구간 `I`에서 `up`으로 유도되면, `I`의 binary64 입력 `x≤y`에 대해 `ê(x) ≤ ê(y)`이고 두 값은 NaN이 아니다.

*증명 개요.* 유도에 대한 귀납. 각 규칙에서 실수 연산의 인수별 단조성과 `RN`의 단조성을 합성한다. 부호 조건은 귀납 가정(부분식이 단조)과 끝점 값에서 얻는다. 분기는 `key`가 비감소이므로 각 분기의 입력 집합이 구간이 되고, 접합 비교가 분기 사이의 순서를 준다. ±0은 허용된 모든 연산에서 `==`로 같은 결과를 내므로 한 점으로 취급한다(0으로 나누기와 `pow`의 음수 지수는 규칙이 배제한다). 무한대 입력은 `F(-inf) ≤ F(-MAX)`, `F(MAX) ≤ F(+inf)`를 직접 계산해 확인한다. ∎

**기계 검증.** [formal/Variance.lean](../formal/Variance.lean)은 식의 구문·평가·유도 관계를 Lean에 정의하고 `soundness`, 끝점 범위 보조정리, `piecewise_monotoneOn`, 한 번의 비교로 접합이 따라온다는 `junction_of_single_comparison`을 증명한다. 지수·로지스틱·Gumbel·Rayleigh·Student-t(2) 프로그램의 단조성을 임의의 단조 반올림에 대한 따름정리로 얻는다. `python scripts/check_variance_lean.py`로 재현한다([기록](../results/2026-12-02/variance-lean.json)).

Lean 모델의 범위는 좁다. **실수 위의 추상적인 단조 반올림**에 대한 정리이며 binary64 형식, 무한대·NaN·부호 있는 0, 파이썬 검사기와 생성된 C++는 모델 밖이다. 검사기가 규칙을 올바르게 구현했는지는 Lean이 보장하지 않는다.

## 3. 구현

- [monocdf/expr.py](../monocdf/expr.py): 식 언어, 검사기, C++ 생성기. 검사기와 생성 코드가 같은 연산을 쓰도록 끝점 계산은 동일 플래그로 빌드한 커널 DLL을 호출한다.
- [monocdf/catalog.py](../monocdf/catalog.py): 분포 정의. 예: 지수분포는 `Piecewise([(0.0, 0.0)], -expm1(-(lam * X)))`.
- [src/compositional/monocdf_generated.hpp](../src/compositional/monocdf_generated.hpp): 생성된 C++. MPFR·표 없이 CORE-MATH 커널만 링크한다.
- [scripts/run_monocdf.py](../scripts/run_monocdf.py): 인증 → 생성 → 스트레스 → 정확도 측정을 한 번에 실행(약 2분).

커널은 CORE-MATH의 `exp, expm1, log, log1p, erf, erfc, atanpi, asinpi, pow`다. 새로 가져온 8개는 고정 커밋에서 받았다. 9개 모두 이 Windows 빌드에서 upstream worst-case 목록 519만 개와 무작위 입력 약 900만 개를 MPFR과 대조해 불일치 0건이었다([기록](../results/2026-12-02/kernel-check.jsonl), [출처·패치](../vendor/core-math/PROVENANCE.md)). 이는 빌드 진단이며 커널 계약의 증명이 아니다.

## 4. 결과

### 4.1 인증된 분포

29개 분포군, 76개 설정값 인스턴스가 인증됐다. 설정값이 있는 26개 분포군은 무작위 설정값 1,000개씩도 전부 인증됐다.

| 정확도 | 분포군 | 관측 최대 오차 |
| --- | --- | --- |
| 전 범위에서 수 ULP | uniform, exponential, cauchy, half-Cauchy, half-normal, Rayleigh, Weibull, Pareto, Lomax, power-function(=Beta(a,1)), arcsine, Student-t(2), triangular, geometric, Burr XII, Gompertz, Kumaraswamy | 0.5–3.6 ULP |
| 수 ULP, 조금 큼 | log-logistic, Dagum, generalized logistic | 4.6–7.1 ULP |
| 꼬리에서 조건수만큼 커짐 | logistic·Laplace(위치·척도가 있을 때), Gumbel, Gumbel-min, hyperbolic secant, normal, lognormal, Fréchet, Lévy | 49–3,390 ULP |

셋째 묶음의 오차는 합성 방식의 구조적 한계다. 인수 `z`를 한 번 반올림하면 상대오차가 조건수 `κ(z)=|z F'(z)/F(z)|`배로 커진다. 로지스틱·라플라스 꼬리에서 `κ≈|z|`, 정규에서 `κ≈z²`, Gumbel에서 `κ≈|z|e^{-z}`다. 단조성은 그대로 성립한다. 표준형(위치 0, 척도 1)의 로지스틱·라플라스는 인수 반올림이 없어 1.7·0.75 ULP다.

속도는 대부분 2–60 ns/호출이다. `erfc` 기반 정규는 꼬리 입력이 많은 표본에서 약 330–380 ns였다(한 대의 PC에서 잰 값).

스트레스 검사: 인증된 76개 함수에서 인접 입력 쌍 23.3억 개와 임의 순서쌍 3.04억 개를 검사해 역전 0건, NaN 0건이었다. 검사기가 파이썬에서 계산한 3,132개 값은 컴파일된 C++와 비트 단위로 일치했다. 이 검사는 진단이고 보장의 근거는 유도다. [전체 표](../results/2026-12-02/monocdf-summary.md)

### 4.2 거부된 식에는 실제 역전이 있다

검사기가 거부한 교과서식 7개 모두에서, 같은 correctly rounded 커널을 쓰고도 실제 역전을 찾았다(각 2.4억 쌍 탐색).

| 식 | 거부 이유 | 역전 | NaN |
| --- | --- | ---: | ---: |
| 감마 shape 2: `1-(1+x)e^-x` | 증가 × 감소 | 88,496 | 2 |
| 감마 shape 3: `1-e^-x(1+x+x²/2)` | 증가 × 감소 | 1,928,285 | 4,010,155 |
| 로지스틱: `e^x/(1+e^x)` | 증가 / 증가 | 803,197 | 7,933,753 |
| Student-t(2): `1/2+x/(2√(2+x²))` | 0을 가로지르는 `x*x` | 16,519,361 | 4 |
| Maxwell | 증가 × 감소의 차 | 6,775,794 | 2 |
| 반원 분포 | 0을 가로지르는 `x*x` | 1,355,642 | 0 |
| 삼각분포 두 분기 | 접합 비교 실패 | 1 | 0 |

NaN도 검사기가 예고한 것이다(`inf/inf`, `0*inf`). 로지스틱과 Student-t(2)는 대수적으로 다시 쓰면 인증된다. 예: `x<0`에서 `1/(w(w+u))`, `u=-x`, `w=√(u²+2)`. 규칙이 유도하지 못한다는 것 자체는 반례가 아니며, 위 표는 이 7개에 대한 탐색 결과다.

### 4.3 분기 접합은 실제 버그의 위치다

두 분기가 모두 인증되는데 전환점에서만 깨지는 경우가 흔하다.

- 교과서식 삼각분포: 무작위 설정값 1,000개 중 **40개**에서 최빈값 양옆이 역전된다. 예: `(a,c,b)=(-4.6269…, 80.930…, 601.88…)`에서 `x=0x1.43b8c10d7ad23p+6`의 값이 다음 입력의 값보다 1단계 크다. 검사기가 이 반례를 자동으로 찾는다.
- 정규 CDF의 `erfc`(왼쪽)/`erf`(오른쪽) 전환: 전환점 1,000개 중 **116개**에서 역전된다. `erf`·`erfc`가 모두 correctly rounded여도 그렇다.

해법은 접합 값에서 양쪽을 잘라내는 것이다. 왼쪽 분기에 `min(·, v)`, 오른쪽 분기에 `max(·, v)`를 씌우면 접합이 구성상 성립하고 `min`/`max` 규칙으로 인증된다. 이렇게 고친 삼각분포는 무작위 설정값 2,000개에서 전부 인증됐다.

### 4.4 SciPy와의 대조

고정 환경(Windows, SciPy 1.18.1)에서 48개 분포·설정값 사례의 인접 입력 8,606만 쌍을 스캔했다. **32개 사례에서 역전이 관측**됐다([표](../results/2026-12-02/scipy-scan.md), 재현: [scan_scipy_monotonicity.py](../scripts/scan_scipy_monotonicity.py)). 가장 단순한 `expon.cdf`에서도 200만 쌍 중 4,296건(최대 3 ULP)이 나왔다.

역전이 관측된 사례 중 norm, expon, gumbel_l, weibull_min, rayleigh, lognorm, halfnorm, lomax, gompertz, levy, burr12, t(df=1, 2)는 위 카탈로그에 인증된 대응 구현이 있다. gamma 5개, beta 3개, chi2 3개 설정값은 같은 날 만든 [로그–2차 표](MONOTONE_LOGQUAD_TABLES.md)로 모두 인증했다. maxwell, invgauss, f, t(df=3, 10)에는 아직 없다. 이 스캔은 해당 환경·표본의 관측이며 다른 버전·플랫폼에 대한 결론이 아니다.

## 5. Correct rounding으로 가는 길과 그 경계

Correct rounding은 단조성의 충분조건이다. 포함 구간 `[L,U]`의 양 끝이 같은 값으로 반올림될 때만 반환하는 Ziv 방식은 반환값의 정확성을 보장하지만, **언제나 값이 나오는가**는 별도의 문제다. 참값이 반올림 중점(이진 유리수)이 아니면 정밀도를 올려 언젠가 판정된다.

| 부류 | 종료의 근거 | 분포 |
| --- | --- | --- |
| A. 초월수 정리 | 0이 아닌 대수적 수 `a`에서 `e^a`가 초월수(Hermite–Lindemann), 유리수 `z`에서 `atan(z)/π`가 유리수 또는 초월수(Gelfond–Schneider) | exponential, Laplace, logistic, Weibull·Rayleigh·Fréchet, generalized logistic, Cauchy, arcsine, **Erlang(정수 shape 감마), 짝수 자유도 chi-square, Poisson** |
| B. 대수적 값 | 참값이 정확히 중점일 수 있어 정확한 산술이 필요 | uniform, triangular, Pareto, Lomax, power-function, log-logistic, Burr, Dagum, Kumaraswamy, Student-t(2), geometric |
| C. 적용할 정리를 찾지 못함 | 전수 탐색 또는 미해결 | 정규 계열(표준정규는 SLZ 전수 탐색으로 완료), Gumbel, Gompertz |

A에서 shape·지수 설정값은 binary64, 곧 유리수이므로 `(x/λ)^k`가 대수적 수가 된다. B의 예: Pareto(`xm=1, α=1`)에서 `x=2^54`이면 `F=1-2^-54`로 정확히 중점이다. 포함 구간만으로는 판정이 끝나지 않는다.

C가 표준정규 CDF에 3주의 전수 탐색이 필요했던 이유다. `Φ(x)`에는 `1/√π`와 `e`의 거듭제곱이 함께 나타나고, Gumbel은 초월수를 지수로 가진다. 두 경우 모두 A의 정리가 직접 적용되지 않으며, 이번 조사에서는 대신 쓸 정리를 찾지 못했다. 일반 `(μ,σ)` 정규는 입력이 사실상 3변수라 전수 탐색도 할 수 없다. 이 분류는 문헌 전체를 조사한 결과가 아니라 현재까지의 판단이다.

A에 속하는 7개 평가기를 [cr_ziv.cpp](../src/compositional/cr_ziv.cpp)에 구현했다: exponential, logistic, Laplace, Weibull, Cauchy, Erlang, Poisson. `python scripts/check_cr_ziv.py`가 독립적인 gmpy2 계산(2,600·5,200비트)과 14만 건을 비교해 전부 일치했고, 모든 입력이 첫 정밀도 128비트에서 판정됐다([기록](../results/2026-12-02/cr-ziv-check.json)). 종료 정리는 필요한 정밀도의 상한을 주지 않으므로 정밀도 예산은 자원 한계로 남는다.

**감마 shape 2는 세 방식의 차이를 한 번에 보여 준다.**

| 구현 | 단조성 | 정확도 | 비용 |
| --- | --- | --- | --- |
| 닫힌 식 `1-(1+x)e^-x` | 깨짐(88,496건) | 0 근처에서 상쇄로 큰 오차 | 약 5 ns |
| 인증된 표 + 단조 보간(10월) | 증명됨 | 상대오차 `≤1e-9`, `x≥0.01` | 수십 ns, 표 2.01 MiB |
| Erlang Ziv 평가기 | correct rounding에서 따라옴 | correctly rounded | 약 5 µs, 표 없음 |

합성과 correct rounding의 차이: 지수분포(rate=1)는 호출 한 번이라 합성 결과가 곧 correctly rounded다. 일반 rate에서는 합성 결과가 약 9%의 입력에서 1단계 다르고, 표준 로지스틱은 17%(최대 2단계)다. 합성은 6–30 ns, Ziv는 3–13 µs였다.

## 6. 두 질문에 대한 현재의 답

1. **Correctly rounded libm으로 단조롭게 구현할 수 있는 CDF**: 각 변수가 한 방향으로만 흐르도록 쓸 수 있는 닫힌 식. 29개 분포군을 확인했고, 그중 20개는 전 범위에서 수 ULP다. 분기는 접합 비교나 잘라내기로 처리한다. 판정은 자동이며 1초 안에 끝난다.
2. **그렇게 안 되는 CDF**: 같은 변수가 증가 인수와 감소 인수에 함께 들어가는 식(감마, 베타, Maxwell, 일반 Student-t, 역가우스). 실제로 역전한다. 현재 확보한 경로는 셋이다. (a) 정수 shape 감마·Poisson처럼 초월수 정리가 있으면 Ziv로 correct rounding. (b) **일반 shape 감마와 베타는 로그–2차 표**([문서](MONOTONE_LOGQUAD_TABLES.md)). 평가식 `cr_exp(λ_b − v(c1+c2v))`가 이 계산법으로 타입이 맞도록 만들고, 정확도는 조각별로 인증한다. (c) 10월의 인증된 선형 보간 표. 이것도 `v₀ + d·t`를 양 끝값으로 자르는 구조라 이 계산법의 한 사례다.

## 7. 아직 하지 않은 것

- 일반 shape 감마와 베타는 설정값별로 생성하는 로그–2차 표로 해결했다([문서](MONOTONE_LOGQUAD_TABLES.md)). 설정값의 연속 범위 전체를 한 번에 인증하는 문제는 남는다.
- 정확도의 **증명된** 상한: §4.1은 측정값이다.
- 설정값 전체에 대한 인증: 인증은 설정값 인스턴스별로 수행한다. 부호 규칙은 설정값의 부호에만 의존하지만 접합 비교는 구체적인 값으로 확인한다.
- B 부류의 correct rounding(정확한 산술로 중점 판정).
- 파이썬 검사기와 Lean 유도 관계의 연결.

## 재현

```powershell
python scripts/run_monocdf.py --stress-scale 2     # 인증·생성·스트레스·정확도
python scripts/check_cr_ziv.py                      # Ziv 평가기 7종
python scripts/check_variance_lean.py               # Lean 건전성 증명
uv run --no-project --python 3.12 --with scipy==1.18.1 --with numpy==2.4.2 python scripts/scan_scipy_monotonicity.py
```
