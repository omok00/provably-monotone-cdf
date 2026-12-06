# 관련 논문과 적용 가능한 방법론

조사일: 2026-09-27. 목표는 실제 floating-point 실행의 단조 비감소와 작은 ε다. 아래에서 논문의 결과, 확인한 자료의 범위, 이 프로젝트에 적용한 제안을 구분한다.

추가 조사: 2026-10-02. SciPy CDF의 기존 단조성 위반 사례와 후속 수정 이력을 아래에 추가했다.

단조성 보존을 직접 다루는 연구, 정규 CDF/erf의 오차를 분석하는 연구, correct rounding을 달성하는 연구가 모두 있다. 이번 검색에서 **binary64 정규 CDF 전체에 대한 단조성과 최적 ε를 한 번에 해결한 직접 논문**은 확인하지 못했다. 이는 관련 연구가 없다는 주장이나 완전한 문헌조사 결과는 아니다.

## 우선 읽을 자료

| 우선순위 | 연구 | 제시한 방법 | 이 프로젝트에서의 역할 |
| --- | --- | --- | --- |
| 1 | Ferguson–Brightman, 1991 | 인접 입력의 함수값 간격보다 계산 오차를 작게 만드는 충분조건 | 단조성 증명 원리 |
| 2 | Chevillard, 2012 | erf/erfc의 절단오차·반올림오차·작업 정밀도를 함께 분석 | 기준값과 ε의 인증 |
| 3 | Ziv, 1991; CORE-MATH, 2022 | 오차 구간의 반올림 검사와 정밀도 증가 | 높은 정확도를 가진 구현 설계 |
| 4 | RLIBM, POPL/PLDI 2021 | 올바른 반올림 구간을 제약으로 하는 다항식 합성 | 새 근사식 생성 후보 |
| 비교 | Cody, 1969; Marsaglia, 2004 | erf/erfc 유리근사, 정규 CDF 급수 계산 | CDF 수치 알고리즘과 비교 기준 |
| 분석 | 제공된 TOSEM 논문 | glitch 정보를 사용하는 구간 축소 | 기존 구현의 위반 분석 |

## 1. Ferguson–Brightman: 정확도 조건으로 단조성 증명

Warren E. Ferguson, Jr. and Tom Brightman, **Accurate and Monotone Approximations of Some Transcendental Functions**, IEEE Symposium on Computer Arithmetic, 1991, pp. 237–244. [논문 PDF](https://web.stanford.edu/class/ee486/doc/ferguson1991.pdf)

§6, 특히 p.240의 정리는 다음 충분조건을 준다. 함수 f의 근사 A에 상대오차 상한 R<1이 있고, 모든 인접 machine number m<m⁺에 대해

$$
R < \frac{|f(m^+)-f(m)|}{|f(m^+)|+|f(m)|}
$$

이면 근사는 해당 기계수 집합에서 f의 단조성을 보존한다. 추가 정밀도로 계산한 단조 근사를 고정된 반올림 사상으로 줄여도 비감소 성질이 유지된다.

**CDF에 대한 적용 판단:** Φ의 중앙 근처에서는 입력 간격이 매우 작고, 오른쪽 꼬리에서는 도함수가 매우 작다. 따라서 전역에 같은 오차 상한을 적용하는 이 충분조건은 지나치게 강할 수 있다. 조건이 실패해도 단조성이 깨졌다는 뜻은 아니다. 출력 plateau와 포화 구간을 별도로 증명하고 나머지를 나누어 분석할 후보로 본다.

논문의 예시는 제한된 영역의 초등함수다. 특정 sine 예제의 “추가 2비트”를 정규 CDF 전체에 적용할 수 있다고 해석하지 않는다. 원문 pp.237–241의 본문과 정리를 확인했다.

## 2. Chevillard: erf/erfc의 명시적 오차 보장

Sylvain Chevillard, **The functions erf and erfc computed with arbitrary precision and explicit error bounds**, Information and Computation 216, 2012, pp. 72–95. [출판사 초록](https://www.sciencedirect.com/science/article/pii/S0890540112000697), [DOI](https://doi.org/10.1016/j.ic.2011.09.001), [확장 원고](https://inria.hal.science/ensl-00356709v3)

목표 정밀도 t′를 입력받아 상대오차가 2⁻ᵗ′ 이하인 근삿값을 계산하는 알고리즘을 다룬다. 세 평가 알고리즘에 대해 급수 등의 절단 차수, 반올림오차, 필요한 작업 정밀도를 결정하고 입력과 정밀도에 따른 비용을 비교한다.

**적용:** “충분히 높은 정밀도에서 계산했다”는 관찰을 넘어, 오차 상한이 붙은 erf/erfc 계산을 마련하는 데 직접 관련된다. 이를 Φ에 사용하려면 −x/√2 변환과 최종 스케일링까지 오차 예산에 넣어야 한다. 상대오차 보장만으로 단조성이나 올바른 반올림이 자동으로 따라오지는 않는다.

확인 범위: 출판사의 검색 색인에 제공된 초록과 저자 서지 목록. 출판사 전문과 HAL 확장 원고는 이번 접근에서 열리지 않아 세 알고리즘의 세부 증명은 아직 검토하지 않았다. [저자 목록](https://www-sop.inria.fr/members/Sylvain.Chevillard/recherche_publi_en.php)

## 3. Ziv와 CORE-MATH: 필요한 입력에만 추가 정밀도 사용

Abraham Ziv, **Fast Evaluation of Elementary Mathematical Functions with Correctly Rounded Last Bit**, ACM TOMS 17(3), 1991, pp. 410–423. [IBM Research](https://research.ibm.com/publications/fast-evaluation-of-elementary-mathematical-functions-with-correctly-rounded-last-bit), [DOI](https://doi.org/10.1145/114697.116813)

Alexei Sibidanov, Paul Zimmermann and Stéphane Glondu, **The CORE-MATH Project**, ARITH 2022, pp. 26–34. [DOI](https://doi.org/10.1109/ARITH54963.2022.00014), [저자 발표자료](https://members.loria.fr/PZimmermann/talks/core-math-arith2022.pdf)

저자 발표자료의 슬라이드 10과 17에서 확인한 절차:

1. 빠른 계산으로 근삿값 y와 인증된 오차 e를 얻는다.
2. f(x)∈[y−e,y+e]이고 양 끝이 같은 목표 형식 값으로 반올림되면 그 값을 반환한다.
3. 결정되지 않으면 더 높은 정밀도로 계산한다.
4. 정확히 표현되는 값, 반올림 경계와 일치하는 값, 반올림이 특히 어려운 입력을 다룬다.

**적용:** Φ 전체의 correctly rounded 결과를 얻으면 단조성이 따라온다. round-to-nearest에서는 표현 가능한 출력 중 입력별 절대오차도 최소다. 하지만 erf/erfc의 difficult case 목록을 Φ에 그대로 재사용할 수는 없으며, 최종 단계가 항상 종료·성공한다는 근거가 필요하다.

확인 범위: Ziv의 저자 기관 초록, CORE-MATH의 저자 발표자료와 연구계획서 §A.2.2. 연구계획서를 2022년 논문 본문으로 취급하지 않았다. [방법 설명](https://members.loria.fr/PZimmermann/papers/coremath.pdf)

## 4. RLIBM: 반올림 구간에 맞는 다항식 합성

Jay P. Lim, Mridul Aanjaneya, John Gustafson and Santosh Nagarakatte, **An Approach to Generate Correctly Rounded Math Libraries for New Floating Point Variants**, POPL 2021. [저자 PDF](https://people.cs.rutgers.edu/~sn349/papers/rlibm-popl-2021.pdf), [DOI](https://doi.org/10.1145/3434310)

Jay P. Lim and Santosh Nagarakatte, **High Performance Correctly Rounded Math Libraries for 32-bit Floating Point Representations**, PLDI 2021. [저자 PDF](https://www.cs.rutgers.edu/~santosh.nagarakatte/papers/rlibm32-pldi-2021-preprint.pdf), [DOI](https://doi.org/10.1145/3453483.3454049)

각 입력의 정확한 함수값을 근사하는 문제를, **올바른 반올림 결과를 내는 구간 안에 계산값을 넣는 문제**로 바꾼다. 구간 축소와 출력 복원까지 고려한 제약을 만들고, 다항식 계수에 대한 선형계획법으로 푼다. 반례를 추가하며 제약을 보강하고, 필요하면 입력의 비트 패턴으로 영역을 나눈다.

중요한 점은 실수 계수의 다항식만 검사하지 않는다는 것이다. 계수를 반올림하고 실제 부동소수점으로 평가한 결과도 확인한다. PLDI 논문의 §3, 특히 §3.4에서 합성과 검증 과정을 확인했다.

**적용:** 새로운 CDF 다항식을 생성할 때 유력한 방향이다. 다만 이 연구의 32비트 결과를 binary64 전체 입력으로 바로 확장할 수는 없다. 입력 공간, 기준값 생성 비용, 제약 수와 검증 비용을 먼저 추산해야 한다. 이 논문들이 이미 binary64 정규 CDF를 제공한다는 뜻은 아니다.

## 5. CDF 계산 자체의 비교 기준: Cody와 Marsaglia

W. J. Cody, **Rational Chebyshev Approximations for the Error Function**, Mathematics of Computation 23(107), 1969, pp. 631–637. [출판사 PDF](https://www.ams.org/mcom/1969-23-107/S0025-5718-1969-0247736-4/S0025-5718-1969-0247736-4.pdf), [DOI](https://doi.org/10.1090/S0025-5718-1969-0247736-4)

erf/erfc를 구간별 유리식으로 근사하는 방법이다. 중앙부와 꼬리에 서로 다른 형태를 사용한다. 기존 라이브러리의 근사식을 이해하고 후보 식을 마련하는 데 유용하지만, 근사식의 작은 실수 오차가 실제 평가의 단조성 증명은 아니다. 이번에는 출판사 PDF의 검색 색인과 [NIST DLMF의 근사식 목록](https://dlmf.nist.gov/7.24)을 확인했으며 전문은 직접 열리지 않았다.

George Marsaglia, **Evaluating the Normal Distribution**, Journal of Statistical Software 11(4), 2004. [출판사](https://www.jstatsoft.org/article/view/v011i04), [논문 사본](https://cs-web.bu.edu/fac/snyder/cs237/Handouts%20and%20Web%20Documents/Handouts/EvaluatingTheNormalDistribution.pdf), [DOI](https://doi.org/10.18637/jss.v011.i04)

정규 CDF의 급수 계산과, 상보 확률 Q를 밀도 φ로 나눈 Mills ratio를 표의 기준점 주변에서 전개하는 방법을 제시한다. 원문 §3–4를 확인했다. 보고된 수치 정확도는 재현 실험의 비교 기준으로 유용하지만, 모든 binary64 입력에 대한 단조성 증명으로 취급하지 않는다. 예제의 `long double` 중간 계산도 플랫폼에 따라 정밀도가 달라진다.

## 6. 제공된 TOSEM 논문의 역할

**A Practical Approach to Verification of Floating-Point C/C++ Programs with math.h/cmath Functions**. [DOI](https://doi.org/10.1145/3410875), [대학 저장소 원고](https://air.unipr.it/retrieve/e177fbc6-d9b4-50b0-e053-d805fe0adaee/main_full.pdf)

함수가 거의 단조지만 일부 glitch가 있는 상황에서, glitch의 폭·깊이·위치 정보를 이용해 구간을 안전하게 줄이며 프로그램을 검증한다. 기존 구현의 역전이 분석에 미치는 영향을 다루는 방법이다. 함수를 수정하여 전체 단조성을 확보하는 알고리즘으로 읽으면 안 된다. 이 프로젝트에서는 위반 보고 형식과 기존 구현 분석에 활용한다.

## 7. SciPy 분포 함수의 단조성 위반 사례와 수정 이력

Paul van Mulbregt, **Computing the Cumulative Distribution Function and Quantiles of the limit of the Two-sided Kolmogorov-Smirnov Statistic**, arXiv:1803.00426, 2018. [저자 원고](https://arxiv.org/html/1803.00426), [PDF](https://arxiv.org/pdf/1803.00426)

§1은 분석 대상을 **SciPy 0.19.1의 `stats.kstwobign`과 관련 특수함수**로 명시한다. §3.5(PDF 8쪽)는 작은 입력에서 급수 절단 항수가 바뀔 때 생존함수(SF)의 출력이 오르내려 단조성이 깨지는 현상을 분석한다. CDF를 SF의 상보값으로 계산하는 경로와 역함수의 수치 문제도 다룬다. 표준정규분포 CDF를 분석한 원고는 아니다.

관련 알고리즘을 다시 작성한 [SciPy PR #8737](https://github.com/scipy/scipy/pull/8737)은 2018-10-30에 병합되었고, [SciPy 1.2.0 릴리스 노트](https://docs.scipy.org/doc/scipy/release/1.2.0-notes.html)에 포함된다. 이 개선 이력 자체를 후속 구현 전체의 단조성 증명으로 해석하지 않는다.

**문헌에서 확인한 결론:** 기존 SciPy의 특정 분포 구현에서 단조성 위반이 보고되었으며, 이는 실제 계산의 단조성을 별도로 검증할 필요가 있음을 보여준다. 이 원고의 결과를 현재 SciPy·GSL의 모든 CDF에 대한 결과로 일반화하지 않는다.

**현행 구현의 예비 실험:** 문헌 조사와 별도로, 2026-10-02에 Windows의 SciPy 1.18.1·NumPy 2.4.2에서 정규·감마·베타분포 CDF의 단조성 위반을 재현했다. 분포 설정값을 고정하고 인접한 binary64 입력을 비교했으며, 출력이 각각 2·3·1 ULP 감소했다. 정규분포는 `stats.norm.cdf`와 `stats.Normal.cdf`에서 모두 확인했다. 이 결과는 기존 논문의 결과가 아니라 **본 연구의 예비 실험**이다. [정확한 입력·출력과 재현 방법](SCIPY_MONOTONICITY.md)

## 프로젝트에 적용할 첫 후보: 단조 erfc와의 합성

아래는 위 자료에서 도출한 **프로젝트 설계 제안**이다. 위 논문 중 하나가 이 CDF 구현의 증명을 이미 완성했다는 주장이 아니다.

현재 CORE-MATH에는 binary64 `erfc` 구현이 있고, 소스는 correctly rounded 구현임을 명시한다. 이것은 2022년 논문 당시 제공 범위와 구별한다. 조사 시점의 [공식 프로젝트](https://core-math.gitlabpages.inria.fr/)와 [고정된 소스](https://github.com/Cactus-proj/core-math/blob/91d2102cefc484aacfccc9acd737c4f4410813af/src/binary64/erfc/erfc.c)를 참고한다. 빌드·실행·독립 검증은 아직 하지 않았다.

고정된 양의 binary64 상수 c≈1/√2와 고정 반올림 RN을 사용해 다음처럼 계산한다.

```text
t = RN(c * x)
q = E(-t)       // E: 이 실행 환경에서 단조 비증가가 보장된 erfc
y = RN(0.5 * q)
```

`x`가 증가하면 `t`는 비감소하고 `-t`는 비증가한다. E가 비증가하므로 `q`는 비감소한다. 마지막 양수 곱셈과 반올림도 비감소여서 전체 결과가 비감소한다. correctly rounded erfc는 E의 충분한 후보다. 부호 있는 0, 무한대, NaN은 명세대로 별도 확인한다.

**단조성 보장과 CDF 전체의 correct rounding은 다른 주장이다.** 상수 c와 입력 곱셈이 반올림되므로, 위 합성만으로 `y=RN(Φ(x))`라고 할 수 없다. 유한 입력에 대해서는 다음 세 오차를 따로 인증해야 한다.

$$
|y-\Phi(x)| \le
|y-\tfrac12 E(-t)|
+\tfrac12|E(-t)-\operatorname{erfc}(-t)|
+\tfrac12|\operatorname{erfc}(-t)-\operatorname{erfc}(-x/\sqrt2)|.
$$

각 항은 최종 스케일링, erfc 계산, 인수 변환의 오차다. 마지막 항에는 c의 근사와 곱셈 반올림을 모두 포함한다. 꼬리에서 유용한 상한을 얻으려면 해당 구간의 도함수와 underflow도 고려한다. 이 증명의 가정은 함수 구현의 정확도 보장과 컴파일 옵션까지 이어져야 한다.

## 다음 작업

1. Ferguson–Brightman의 충분조건과 위 합성 증명을 비교해 첫 구현의 보장 범위를 정한다.
2. SPEC의 형식·반올림·ε를 고정하고 CORE-MATH `erfc`의 지원 환경과 의존성을 조사한다.
3. 기준값 계산에 인증된 오차 구간을 붙이고, 합성의 세 오차 항을 평가한다.
4. 목표 ε를 만족하지 못하면 Ziv 방식의 CDF 전체 반올림 또는 RLIBM 계열 합성을 검토한다.

문헌 조사는 구현 검증을 대신하지 않는다. 아직 새 CDF 코드, 전역 ε 수치, 실행 성능, 전체 입력에 대한 완료된 증명은 없다.
