# binary64 연산만 쓰는 표준정규 CDF correct rounding

2026-12-04 작성, 2026-12-05 갱신(termination proof, 4절). 11월 22일에 완료한 전 입력 평가기 `normal_cdf_rn`은 꼬리 표 밖의 입력에서 256비트 MPFR `erfc`를 부른다. 새 평가기 `normal_cdf_cr64`([헤더](../src/normal_cr64.hpp), [구현](../src/normal_cr64.cpp), [볼 연산](../src/multiword_ball.hpp))는 같은 값 `RN(Φ(x))`를 **binary64 연산만으로** 계산한다.

- MPFR, GMP, `long double`, 128비트 정수 연산을 쓰지 않는다.
- 쓰는 연산은 binary64의 `+ − × ÷`와 지수 조작(`ldexp`, `frexp`, `nextafter`)이다. 하드웨어 FMA는 선택 사항이다.
- `sqrt`(Newton 초기값)와 `nearbyint`(range reduction의 정수 `k`)도 쓴다. 이 값들이 틀려도 soundness는 깨지지 않는다. Termination proof는 이 함수들이 C Annex F대로 동작한다고 가정한다. `log2`는 진단 출력에만 쓴다.
- 상수 `ln 2`와 `1/√(2π)`도 실행 중에 같은 연산으로 계산한다. 미리 계산한 다중 정밀도 상수 표가 없다.

## 1. 왜 여러 워드가 필요한가

binary64 한 개(53비트)의 중간 계산으로는 correct rounding이 불가능하다. 참값과 가장 가까운 반올림 중점 사이의 거리보다 오차가 작아야 하기 때문이다.

- **관측된 거리.** 브루트포스에서 저장된 가장 가까운 경우는 `x=0x1.910f7e7f3b0c7p-51`이다. 중점까지의 거리가 국소 간격의 5.6×10⁻¹⁸배(≈2^-57.3 ulp)이다. 이 입력 하나를 판정하는 데에도 상대 정밀도 약 2^-111이 필요하다.
- **보장된 거리.** [완료 인증서](NORMAL_TOTALITY_COMPLETE.pdf)는 꼬리 표 밖의 모든 활성 입력에서 이 거리가 2^-180 ulp보다 크다는 것만 보장한다. 모든 입력을 보장하려면 마지막 단계의 상대 폭이 약 2^-234 이하여야 한다. 6워드 단계가 모든 입력에서 이 조건을 만족한다는 것은 [termination proof](NORMAL_CR64_TERMINATION_KO.pdf)가 증명한다(4절).

그래서 "64비트만"의 뜻은 **연산 단위가 binary64**라는 것이다. 정밀도는 binary64 여러 개의 비평가 합(expansion)으로 만든다. 오차 없는 변환 TwoSum과 TwoProd가 이 합을 정확하게 유지한다. CORE-MATH의 double-double·triple-double 경로와 같은 계열의 방법이다.

## 2. 볼 연산 (`multiword_ball.hpp`)

`Ball<N>`은 중심 `M = c₀+…+c_{N−1}`(binary64 N개의 정확한 합)과 반지름 `r ≥ 0`(binary64 하나)이다. 이 볼은 `|v−M| ≤ r`인 모든 실수 `v`를 나타낸다.

**보조정리 1 (포함).** `add, sub, mul, mul_d, lin2, div_d, scale2, inv, inv_sqrt, hull`은 모두 같은 성질을 가진다. 인수 볼의 임의 원소에 연산을 정확히 적용한 값이 결과 볼에 들어간다.

증명의 재료는 다음과 같다. 각각 연산 하나에 대한 국소적인 사실이다.

1. **TwoSum.** `a+b = s+e`가 정확하다(Knuth). 넘침만 없으면 subnormal에서도 성립한다.
2. **TwoProd.** `a·b = p+e`가 정확하다.
   - 컴파일러가 하드웨어 FMA를 보장하면(`__FMA__`) `e = fma(a,b,−p)`를 쓴다. 아니면 Veltkamp 분할을 쓰는 Dekker 알고리즘을 쓴다.
   - 두 경우 모두 `|a|,|b| < 2^995`이고 `2^-960 ≤ |fl(ab)| ≤ 2^1000`이면 정확하다. 상한이 없으면 Dekker 판은 틀릴 수 있다. 예를 들어 `a = b = 2^512 − 2^485`이면 `fl(ab) = 2^1024 − 2^998`은 유한하지만 high part의 곱 `2^512·2^512 = 2^1024`가 overflow한다. `normal_cdf_cr64`가 `two_prod`를 부르는 곳에서는 인수와 `fl(ab)`가 모두 `2^400` 미만이므로 상한은 항상 성립한다(phase와 상수 계산은 [NORMAL_CR64_PROOF_KO.pdf](NORMAL_CR64_PROOF_KO.pdf)의 range lemma, environment check의 test vector는 `|fl(ab)| < 3`).
   - 더 작은 곱은 나누지 않고 그 크기의 상계 `up(|p|)`를 반지름에 넣는다.
   - **라이브러리 `fma`는 쓰지 않는다.** 이 PC의 MinGW-w64 소프트웨어 `fma`는 `-mfma` 없이 빌드하면 일부 입력에서 틀린 잔차를 낸다. 예: `fma(0x1.123456789abcdp0, 0x1.fedcba9876543p0, −p)`의 정답은 `0x1.476595fab5e9cp-54`인데 `0x1.476593fab5e9cp-54`를 낸다.
   - 기존 중앙 빠른 경로는 `-mfma`로 빌드했으므로 이 문제가 없다.
   - `normal_cr64_check_environment()`는 이 벡터로 `two_prod`를 검사한다.
3. **재정규화와 잘라내기.**
   - 누산기는 모든 부분 곱과 합의 항을 TwoSum sweep(최대 16 passes)으로 renormalization하므로 정확한 합이 변하지 않는다.
   - Sweep이 ulp-nonoverlapping 목록에 도달하지 못하면 `exact_renorm`으로 넘어간다. 각 항을 26비트 integer limb로 나눠 정확한 합을 구한 뒤 leading bit부터 53비트씩 다시 쓴다. 출력은 길이 40 이하의 ulp-nonoverlapping 목록이다. 이 fallback이 없으면 renormalization의 postcondition을 증명할 수 없었다(2026-12-05 추가).
   - 정렬은 "절댓값이 크면 앞, 같으면 +가 앞"이라는 total order를 쓴다. 그래서 결과가 정렬 알고리즘에 의존하지 않는다.
   - 상위 N개만 남기고, 버린 항 절댓값 합의 상계를 반지름에 더한다.
4. **반지름 계산.** 반지름은 최근접 반올림 뒤에 `up(v) = v + v·2^-48 + 2^-1070`을 적용한다.
   - 한 번 반올림된 음이 아닌 양의 상계가 된다. subnormal 범위는 덧셈 항이 덮는다.
   - 하계 `down`도 대칭으로 정의한다.
5. **곱의 반지름.** `|ab−AB| ≤ |A|r_b+|B|r_a+r_ar_b`이고, 중심의 절댓값 `|A|`는 `Σ|c_i|`로 덮는다.
6. **작은 양수 `d`로 나누기.** 몫 자리 `q_i = fl(rem₀/d)`를 정하고 `rem ← rem − q_i·d`를 TwoProd로 정확히 갱신한다. 따라서 `a = d·Σq_i + rem`이 정확히 성립하고, 오차는 `|rem|/d + r_a/d`이다.
7. **역수와 역제곱근.** 중심에서 Newton 반복을 하고, 잔차 `e`를 볼로 계산한다. 다음 식이 반지름을 준다.
   - 역수: `1/B − Y = Y·e/(1−e)`.
   - 역제곱근: `|(1−e)^{-1/2}−1| ≤ |e|/(1−|e|)`.
   - 입력 볼의 반지름은 역수에서는 `r_b/(|B|·min|b|)`로, 역제곱근에서는 `e` 자체에 들어간다.

정확한 합의 부호(`sign_of_sum`)는 다음 순서로 구한다.

1. TwoSum 재정규화를 한다.
2. 선두 항이 나머지 항 절댓값 합의 상계보다 큰지 확인한다.
3. 확인되면 선두 항의 부호를 반환한다. 확인되지 않으면 `exact_renorm`으로 모든 항이 합과 같은 sign인 목록을 만들고 그 선두 항의 sign을 반환한다. 따라서 결과는 항상 정확한 sign이고 "모름"은 없다(2026-12-05 변경; 전에는 "모름"(0)을 반환했다).

## 3. Φ의 포함 구간

입력 `a=|x|`의 제곱 `a² = h+ℓ`는 TwoProd로 정확하다(`|x|>2^-55`). 따라서 `y=x²/2`도 두 워드로 정확하다.

**지수 `e^{-y}`.**

1. `k = nearbyint(y/ln2)`로 잡는다. 어떤 정수여도 건전하다. 그러면 `e^{-y} = 2^{-k}e^{-r}`, `r = y − k·ln2`이다.
2. `u = −r/2⁸`에서 Taylor 합 `Σ_{n≤M} uⁿ/n!`을 Horner로 계산한다. 나머지는 `|u| ≤ 1/4`이면 `2|u|^{M+1}/(M+1)!` 이하이다.
3. 그 결과를 8번 제곱한다.
4. `2^{-k}`는 정수로 따로 들고 다닌다. 그래서 `Φ(−38) ≈ 2^-1060`처럼 subnormal이 되는 값도 중간에 언더플로가 없다.

**급수 (`|x|` < 5, 3·6워드에서는 < 6).**

`Φ(x) = 1/2 + sign(x)·φ(a)·S(a)`, `S(a) = Σ_{n≥0} a^{2n+1}/(2n+1)!!`.

- 항이 모두 양수이고 비 `a²/(2n+3)`가 감소한다.
- `a²/(2n+5) ≤ 1/2`인 시점부터는 꼬리가 다음 항의 2배 이하이다.
- `x<0`에서 1/2과 빼면서 상쇄가 생긴다. 상대 오차 증폭은 `0.5/Φ(x)`이고, `x=−6`에서 약 2^28.92(= 506,797,345.9)이다. 이 증폭이 6워드 단계의 여유를 가장 많이 줄인다.

**연분수 (그 밖, `−38.25 < x < 7.5`).**

Mills 비 `R(t) = (1−Φ(t))/φ(t) = 1/(t+ 1/(t+ 2/(t+ 3/(t+ …))))`(Laplace; DLMF 7.9.2를 `t = √2 z`로 동치 변환한 꼴)를 쓴다.

- 부분 분자 `1, 1, 2, 3, …`와 분모 `t`가 모두 양수이다.
- 따라서 연속한 두 수렴값 `P_i/Q_i`, `P_{i−1}/Q_{i−1}`이 극한을 감싼다. 기존 `normal_rn_fast`가 이미 쓰는 사실과 같다.
- 점화식 `P_i = t P_{i−1} + a_i P_{i−2}`는 볼로 계산한다. `Q_i`가 2^200을 넘으면 네 값을 함께 2^-200배로 줄인다(정확).
- 두 수렴값 볼의 합집합(`hull`)을 `R(t)`의 포함 구간으로 쓴다.
- 결과는 `Φ(−t) = 2^{-k}·(1/√(2π))·E·R`와 `Φ(t) = 1 − 2^{-k}·(…)`이다.
- 멈춤 규칙은 `|f_i − f_{i−1}| = a_1⋯a_i/(Q_iQ_{i−1})`의 rigorous upper bound를 `frexp` exponent와 up/down rounding으로 구해 목표 `2^{-(53N+12)-e_t}`(`2^{e_t−1} ≤ t < 2^{e_t}`)와 비교한다(2026-12-05 변경; 전에는 라이브러리 `log2`로 추정했다). 이 규칙은 폭에만 영향을 주고 soundness와는 무관하다.

**상수.** 둘 다 교대·양항 급수의 꼬리 상계를 반지름에 넣는다.

- `ln 2 = 2·atanh(1/3)`.
- `π = 16·atan(1/5) − 4·atan(1/239)`(Machin). 그다음 `1/√(2π)`는 `inv_sqrt`로 얻는다.

## 4. 판정

포함 구간이 `2^{-K}·[M−r, M+r]`이라 하자.

1. 후보 `y = ldexp(c₀, −K)`를 잡는다.
2. 이웃 `y⁻ = nextafter(y,0)`, `y⁺ = nextafter(y,2)`와의 중점 `μ^± = (y + y^±)/2`를 구한다.
   - `2^K μ^±`는 `ldexp(y,K)/2 + ldexp(y^±,K)/2`, 즉 binary64 두 개의 정확한 합이다. 정확성은 실행 중에 확인한다. 6워드 단계에서 이 확인이 항상 통과한다는 것은 termination proof의 Lemma 6.3이 보인다.
3. 다음 두 부호를 정확히 계산한다.
   - `sign(M − r − 2^Kμ⁻)`: 볼의 N워드, `−r`, 중점의 두 워드, 모두 N+3개 binary64의 합.
   - `sign(2^Kμ⁺ − M − r)`.
4. 둘 다 양수이면 `y`를 반환한다.
5. 구간 전체가 `μ⁻` 아래 또는 `μ⁺` 위에 있으면 후보를 한 칸 옮긴다. 중점이 구간과 겹치면 판정하지 않는다.

**정리 1 (건전성).** `normal_cdf_cr64(x)`가 값을 반환하면 그 값은 `RN(Φ(x))`이다(ties-to-even 포함).

*증명.* 경우를 나눈다.

- **상수 꼬리 표와 해석적 단축.** 기존 평가기와 같은 코드와 같은 인증서이다(`x ≥ 7.5`, `x ≤ −38.25`, `|x| ≤ 2^-55`, NaN).
- **나머지 입력.** 보조정리 1에 따라 `Φ(x) ∈ 2^{-K}[M−r, M+r]`이다. 4.의 정확한 비교는 이 닫힌 구간이 열린 구간 `(μ⁻, μ⁺)` 안에 있음을 보인다. 그 구간의 모든 실수는 `y`로 반올림되므로 동률 규칙과 무관하다.

∎

이 정리는 어떤 탐색 결과에도 의존하지 않는다. 2^-180 인증서가 틀렸더라도 반환값은 맞다. 그때는 판정을 못 하고 예외가 날 뿐이다.

**정리 2 (종료).** 마지막(6워드) 단계에서 `r ≤ r_max`이면 그 단계는 반드시 판정한다. 여기서 `r_max = max(2^{K−1255}, 2^{e−234})`이고, `2^{e−1} ≤` (구간 절댓값의 하계) `< 2^e`이다.

*증명.*

1. `g(F) = max(2^-1074, 2^{⌊log₂F⌋−52})`는 증가 함수이고, `F ≥ 2^{e−1−K}`이다. 따라서 `r ≤ r_max`이면 구간 폭 `2^{-K}·2r`이 `2^-180·g(F)` 이하이다.
2. 구간 안에 중점 `μ`가 있다면 `|F−μ| ≤ 2^-180 g(F)`, 즉 `x ∈ H₁₈₀`이다.
3. 인증서는 `H₁₈₀ \ D`가 공집합이라고 말한다. `D`는 꼬리 표 구간이고, 이 단계의 정의역 `−38.25 < x < 7.5`, `|x| > 2^-55`는 `A \ D` 안에 있다. 따라서 구간 안에 중점이 없다.
4. 부호 계산은 항상 정확한 sign을 낸다(2절의 `sign_of_sum`, exact fallback). 후보는 참값 쪽으로만 움직이므로 판정은 유한 번에 끝난다.

∎

**정리 3 (termination, 2026-12-05).** 꼬리 표 밖의 모든 활성 입력(`2^-55 < |x|`, `−38.25 < x < 7.5`)에서 6워드 단계의 마지막 ball은 relative radius가 2^-271.58 이하이다. 따라서 `r ≤ r_max`가 항상 성립하고, 6워드 단계는 exception 없이 `RN(Φ(x))`를 반환한다. 앞 단계(2·3워드)의 exception은 "판정 못 함"으로 처리되므로, `normal_cdf_cr64`는 NaN이 아닌 모든 binary64 입력에서 값을 반환한다.

*증명.* [termination proof](NORMAL_CR64_TERMINATION_KO.pdf)(26쪽, [소스](NORMAL_CR64_TERMINATION_KO.tex))에 있다. Soundness와 termination을 합친 전체 증명은 [NORMAL_CR64_PROOF_KO.pdf](NORMAL_CR64_PROOF_KO.pdf)(44쪽, [소스](NORMAL_CR64_PROOF_KO.tex))에 있다. 구조는 다음과 같다.

- **한 번의 accumulation.** 연산 하나가 더하는 relative error는 θ ≈ 2^-312이다. 연산별 규칙(add, mul, div_d, lin2, scale2, Newton reciprocal, hull)을 relative radius로 정리한다.
- **반복 횟수의 상한.** Taylor 차수 ≤ 25, series 항 ≤ 176, continued fraction step ≤ 435(binade별 435/271/108/61).
- **상수.** `ln 2`와 `1/√(2π)`의 radius는 deterministic computation이므로 한 번 읽은 값을 쓴다. 정상 build와 exact fallback 강제 build 중 큰 값을 쓴다.
- **최종 bound.** 필요한 값은 2^-235이다.

| kernel | sign | bound | 여유 |
| --- | --- | --- | --- |
| series | x<0 | 2^-271.583 | 36.58비트 |
| series | x>0 | 2^-300.499 | 65.49비트 |
| continued fraction | x<0 | 2^-300.433 | 65.43비트 |
| continued fraction | x>0 | 2^-311.999 | 76.99비트 |

최악은 `x → −6⁺`의 series cancellation(증폭 0.5/Φ(−6) ≈ 2^28.92)이다. 반복 상한과 최종 bound의 값은 [`scripts/check_cr64_termination.py`](../scripts/check_cr64_termination.py)가 정확한 유리수로 계산한다([기록](../results/2026-12-05/cr64-termination.json)). 예외는 평가기의 출력을 정확한 유리수로 읽은 상수의 radius이다. κ에 쓰는 Φ(−6)은 mpmath 300비트 값이지만, [`scripts/check_cr64_range.py`](../scripts/check_cr64_range.py)가 continued fraction의 convergent와 유리수 bound로 같은 κ를 다시 얻는다.

가정은 IEEE binary64와 C Annex F의 라이브러리 동작, TwoSum/TwoProd의 정확성, 2^-180 인증서와 꼬리 표, 해석적 항등식, C++ 소스와 모델의 대응, 실행 자원(memory 등)이 부족하지 않다는 것이다. 이 증명은 종이 증명이고 Lean으로 검사하지 않았다. ∎

`r ≤ r_max`는 지금도 매 호출 마지막 단계에서 다시 확인한다(방어용). 판정에 실패하면 두 가지 예외 중 하나를 던진다. 정리 3은 둘 다 일어나지 않음을 보인다.

- 이 부등식이 성립하는데도 실패했다면 "인증서 모순"이다.
- 성립하지 않으면 "폭 조건 위반"이다.

어느 쪽도 관측되지 않았다(5절).

## 5. 측정 (이 PC, 진단)

**단계 구성.** 2워드(≈106비트) → 3워드(≈159비트) → 6워드(≈318비트) 순서이다.

- 앞 단계가 판정하지 못할 때만 다음 단계로 간다.
- 급수/연분수 경계는 비용만 보고 골랐다: 2워드 `|x|<5`, 3·6워드 `|x|<6`.

**무작위 표본.** 절반은 `|x| ∈ (2^-55, 38.25)`에서 로그 균일, 절반은 `(−38.25, 7.5)`에서 균일이다.

**검사 1: 비트 단위 비교.** 기준은 256비트 MPFR 평가기 `normal_cdf_rn`이다.

| 검사 | 결과 |
| --- | --- |
| 전체 평가기 | 무작위 200,000, 격자 20,000, 중점 근처 25,765, 경계 560, 최근접 129: 불일치 0, 예외 0 |
| 단계를 하나씩 강제 | 위 집합들에서 2·3·6워드 단계(최근접 집합은 2–6워드) 모두 불일치 0 |
| 단계 강제 시 미판정 | 6워드 0. 2워드 1개(`0x1.910f7e7f3b0c7p-51`, 저장된 최근접 경우)이고, 3워드가 판정한다 |
| 무작위·격자에서 판정한 단계 | 220,000개 모두 2워드 |
| `-mfma` 빌드 | 무작위 25,000, 중점 근처 24,170(6워드 강제): 불일치 0 |
| exact fallback 강제 빌드(`-DMW_FORCE_EXACT_RENORM`) | 무작위 20,000, 6워드 강제 무작위 5,000, 중점 근처·경계·최근접(6워드 강제) 24,772: 불일치 0 |
| 정상 빌드의 exact fallback 사용 | 0회 |
| 비교 합계 | 499,796 (2026-12-05) |

**검사 2: 6워드 단계의 여유.**

| 항목 | 결과 |
| --- | --- |
| 최대 상대 반지름 | 2^-286.9 (`x≈−6`, 급수 상쇄). 필요한 값은 약 2^-234. 증명된 bound는 2^-271.58(정리 3) |
| 최소 여유 `log₂(r_max/r)` | 53.4비트 |
| exact fallback 강제 빌드 | 최대 상대 반지름 2^-281.9, 최소 여유 48.5비트 |

**검사 3: 실행 중 계산한 상수.** 기준은 2000비트 MPFR이다.

| 상수 | 결과 |
| --- | --- |
| `ln 2`, `1/√(2π)` | 2–6워드 모두 오차 ≤ 반지름. 6워드 오차는 2^-325 |

**검사 4: 호출당 시간.** 무작위 2만 개를 순서대로 잰 값이다.

| 평가기 | 시간 |
| --- | --- |
| `normal_cdf_cr64` | 12.5 µs (`-mfma`: 11.8 µs) |
| 기존 256비트 MPFR | 928 µs (실행마다 흔들린다. 12-04 기록은 781 µs) |

**검사 5: 영역별 평균 시간.** 4,600점 격자와 작은 `|x|` 로그 격자로 쟀다.

| 단계 | 시간 |
| --- | --- |
| 2워드 | `|x|<1`: 6–20 µs, 그 밖: 20–54 µs |
| 6워드 | 0.07–0.84 ms. 가장 비싼 곳은 연분수의 시작점 `|x|≈6`(432단계) |

재현: `python scripts/check_normal_cr64.py`를 실행한다(12스레드에서 약 2분). 결과는 [기록](../results/2026-12-05/normal-cr64.json)에 남고(이전 기록: [12-04](../results/2026-12-04/normal-cr64.json)), 입력 파일은 `results/raw/normal-cr64/`에 생긴다. Termination proof의 finite computation은 `python scripts/check_cr64_termination.py`(약 20초, [기록](../results/2026-12-05/cr64-termination.json))이다. Range lemma의 상수, Φ 값의 비교, κ의 재계산은 그 다음에 `python scripts/check_cr64_range.py`(1초 미만, [기록](../results/2026-12-05/cr64-range.json))로 확인한다. 이 script는 termination 기록의 κ와 비교하므로 termination script 뒤에 실행한다. 일치 검사는 표본에 대한 진단이다. 모든 입력에서의 정확성은 정리 1이 보장하고, termination은 정리 2와 정리 3이 보장한다.

## 6. Lean 형식화

[`formal/CdfProof/Cr64.lean`](../formal/CdfProof/Cr64.lean)(이름 공간 `CdfProof.Cr64`, 정리 52개)이 위 논증의 실수 모델을 검사한다. 2026-12-04에 `python scripts/check_lean_proof.py --results-dir results/2026-12-04`로 `CdfProof` 전체(141개)를 다시 감사했다. 52개 모두 공리 의존성이 `propext`, `Classical.choice`, `Quot.sound`뿐이다([기록](../results/2026-12-04/lean-proof-audit.json)).

| 단계 | Lean 정리 |
| --- | --- |
| 볼(`InBall M r v := abs (v - M) ≤ r`)의 기본 성질 | `InBall.radius_nonneg`, `InBall.mono`, `InBall.bounds`, `inBall_of_bounds`, `inBall_exact` |
| 볼 연산 (보조정리 1) | `inBall_add`, `inBall_neg`, `inBall_sub`, `inBall_mul`, `inBall_const_mul`, `inBall_recentre`, `inBall_div_const`, `inBall_inv`, `inBall_inv_sqrt`, `inBall_hull` |
| 반지름 `up`/`down` (표준 모델 `abs (fl q − q) ≤ 2^-53·abs q + 2^-1075`) | `up_sound`, `up_sound_binary64`, `down_sound`, `down_sound_binary64`, `abs_upper_sound`, `abs_lower_sound` |
| 재정규화, 잘라내기, 긴 나눗셈, 부호 | `sweep_sum`, `sum_filter_ne_zero`, `renorm_pass_sum`, `abs_list_sum_le`, `truncate_sound`, `divRem_invariant`, `sign_of_leading` |
| 급수 (3절) | `tail_le_two`, `phiTerm_nonneg`, `phiTerm_geometric`, `phiTerm_summable`, `series_enclosure` |
| 연분수 (3절) | `millsNum_pos`, `cfQ_pos`, `cfTail_eq`, `mediant_between`, `MillsTails.eq_cfTail`, `mills_bracket`, `ratio_rescale`, `cf_enclosure` |
| 지수와 상수 (3절) | `hornerExp_eq`, `hornerExp_taylor`, `exp_taylor_two`, `exp_range_reduction`, `log_two_hasSum`, `log_two_tail`, `pi_machin`, `arctan_tail` |
| 판정과 종료 (정리 1, 2) | `decide_sound`, `final_width`, `final_phase_meets_no_midpoint` |

연분수의 괄호(`mills_bracket`)는 수렴을 쓰지 않는다. 잘린 연분수의 Möbius 꼴(`cfTail_eq`)과 매개 분수 보조정리(`mediant_between`)에서 바로 나온다.

증명하지 않은 사실은 모두 정리의 전제로 드러나고, 새 전역 공리는 없다.

1. **오차 없는 변환.** `two_sum`·`two_prod`의 두 성분 합이 정확한 합·곱과 같다(`renorm_pass_sum`, `divRem_invariant`의 전제).
2. **표준 반올림 모델.** binary64 연산 하나가 `StdRound`를 만족한다. 실제 binary64 비트와의 연결은 없다.
3. **해석적 항등식.** `Φ(x) = 1/2 + sign(x)·φ(a)·S(a)`(종이 증명: [보고서](RESEARCH_REPORT_KO.pdf)의 보조정리 4.13)와 Mills 비의 양수 연분수 꼬리(구조체 `MillsTails`).
4. **인증서.** `x ∉ H₁₈₀`(`final_phase_meets_no_midpoint`의 전제 `hcert`).
5. **C++와 모델의 대응.** 각 C++ 함수가 해당 정리의 전제를 만족하는 값을 만든다는 것은 소스 검토로 확인했다.
6. **Lean 밖의 종이 증명.** `exact_renorm`(exact fallback)의 합 보존과 출력 sign, 그리고 정리 3의 폭 bound는 Lean 모델에 없다. Lean의 `renorm_pass_sum`은 TwoSum sweep만 다룬다. `final_phase_meets_no_midpoint`의 폭 전제 `hr`는 정리 3이 종이 위에서 채운다.

## 7. 한계

- **Termination proof의 수준.** 정리 3은 종이 증명이다(2026-12-05). Lean은 폭 부등식을 전제로 둔 논증(`final_phase_meets_no_midpoint`)만 검사하고, 정리 3은 그 전제를 종이 위에서 채운다. C++ 소스와 증명의 모델이 대응한다는 것은 소스를 읽고 확인했다. 상수의 radius는 build마다 한 번 읽은 값이므로, `N`이나 series 경계, renormalization 구현을 바꾸면 script를 다시 돌려야 한다. Soundness(정리 1)는 이 증명과 무관하다.
- **환경.** IEEE binary64, 최근접 짝수 반올림, 점진적 언더플로, `-ffp-contract=off`, fast-math 금지가 필요하다. 하드웨어 FMA 없이 빌드하면 Dekker 곱을 쓴다. 라이브러리 `fma`에는 의존하지 않는다.
- **속도.** 2워드 단계는 범용 누산기(정렬 포함)를 써서 전용 double-double 코드보다 느리다. 6워드 단계는 호출당 0.2–1 ms로 256비트 MPFR와 비슷하다. 실제로는 거의 쓰이지 않는다.
- **두 평가기의 관계.** `normal_cdf_cr64`와 `normal_cdf_rn`은 둘 다 `RN(Φ(x))`를 반환한다고 증명된 독립 구현이다. 두 구현이 공유하는 것은 꼬리 표와 2^-180 인증서뿐이다. 그 인증서는 종료에만 쓰인다.
