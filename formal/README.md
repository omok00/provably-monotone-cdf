# 정규 CDF 증명의 Lean 검토

Lean 4.19.0과 mathlib v4.19.0으로 핵심 수학적 판정을 검증한다. 읽는 증명과 비판적 검토는 [LaTeX](../docs/NORMAL_CORRECT_ROUNDING.tex)·[PDF](../docs/NORMAL_CORRECT_ROUNDING.pdf)에 있다.

2026-11-03 추가 검사는 [별도 기록](../results/2026-11-03/lean-proof-audit.json)에 보존했다. `integer_combination_preserves_divisibility`, `checked_integer_combination_zero`와 SLZ의 원래 행에 대한 정수 항등식·정규화한 단항식·계수 norm 상계를 포함한 전체 65개 정리가 통과했다. 실제로 사용하는 행만 검증하는 검색의 핵심이며, unimodularity나 LLL 감소 품질을 전제로 하지 않는다. 전체 C++ 및 모든 binary64 입력에 대한 수치 반환 완료를 Lean이 검증했다는 뜻은 아니다.

처음 공부한다면 [English background and proof](../docs/NORMAL_CORRECT_ROUNDING_EN.pdf)를 먼저 읽는다. 기초 개념부터 설명하고, Lean의 정리 문장을 읽는 법과 검증 범위를 연결한다.

**C++ 프로그램 전체의 검증은 아니다.** 이 프로젝트는 반올림·포함 구간·정수 범위·탐색의 수학적 모델을 다룬다. CORE-MATH와 MPFR 바이너리의 정확성, binary64 비트 모델과의 전체 대응, 모든 정규 CDF 입력에서 수치 반환에 성공한다는 명제는 아직 증명하지 않았다.

| 파일 | 검증 범위 |
| --- | --- |
| [Slz.lean](CdfProof/Slz.lean) | 참 후보에 대입한 원래 SLZ 행의 정수 항등식과 배수 관계, 단항식과 다항식의 계수 norm 상계, 짧은 정수 배수의 소거를 검증한다. 실제 소스의 Taylor 포함 구간과 행렬 대응은 별도 의무다. |
| [HardCases.lean](CdfProof/HardCases.lean) | SLZ의 작은 정수 배수 소거, 모듈러 좌표의 유일성, 어려운 입력 집합의 포함 관계, 구간 분할의 포함 관계·개수, 단조 함수의 상수 반올림 구간을 증명한다. 실제 SLZ 행렬·Hensel 소스 전체나 MPFR 호출의 검증은 아니다. |
| [Rounding.lean](CdfProof/Rounding.lean) | 최근접 선택의 단조성을 증명한다. 단조성을 가정하고 같은 결론을 주장하는 구조가 아니다. 포함 구간 판정과 반올림 영역 내부의 유일성도 증명한다. |
| [Cdf.lean](CdfProof/Cdf.lean) | 실제 확률측도의 CDF 정의 `mu.real (Set.Iic x)`에서 반올림 결과의 단조성을 증명한다. CDF의 단조성을 새 가정으로 선언하지 않는다. |
| [Sqrt2.lean](CdfProof/Sqrt2.lean) | 실수 √2의 제곱 비교, 유리수 입력의 무리성과 중점 동점 부재를 증명한다. |
| [IntegerBounds.lean](CdfProof/IntegerBounds.lean) | 디코딩 필드, 106·108비트 제곱, 128비트 용량과 정렬 시프트의 범위를 증명한다. C++ 비트 연산의 전체 대응을 증명한 것은 아니다. |
| [Search.lean](CdfProof/Search.lean) | 자연수 인덱스의 실제 재귀 탐색 모델을 정의하고 종료·불변식·인접 인덱스 반환을 증명한다. 비교기의 정확성과 동점 부재는 명시적 전제다. 63회라는 구체적 상한은 현재 LaTeX의 수학적 증명에 남는다. |
| [Intervals.lean](CdfProof/Intervals.lean) | 부호별 곱셈 끝점, 감소 함수 끝점의 반올림 판정, 방향 반올림의 합성을 증명한다. erfc 감소성과 외부 연산의 정확성은 정리의 전제다. |
| [Halving.lean](CdfProof/Halving.lean) | `q=2*DBL_MIN`의 별도 구간 포함과 짝수 subnormal의 오차 축소를 증명한다. binary64 이웃과 중점의 짝수 선택은 명시적 전제다. |
| [Budget.lean](CdfProof/Budget.lean) | C++ 정밀도 갱신과 `min(2*p,P)`의 일치, 남은 예산의 감소를 증명한다. |
| [Midpoint.lean](CdfProof/Midpoint.lean) | 참값이 중점이면 폭을 줄여도 끝점 판정이 성공하지 않을 수 있다는 반올림 모델을 증명한다. 정규 CDF 입력의 반례는 아니다. |
| [ConsistentRounding.lean](CdfProof/ConsistentRounding.lean) | 2026-12-04 추가. 정준 문턱값 반올림의 추상 모델(24개 정리)이다. 문턱값을 어떻게 얻었든 출력이 단조임을 증명하고(`out_mono`), 문턱값 계약 아래에서 다음을 증명한다. 포함 구간으로 판정하는 분류의 건전성, 충실성, 허용폭 밖에서 최근접 값과 일치함, 오차 상계, C++ 선택 루프 결과의 유일성을 다룬다. 이분 탐색이 비단조 술어에서도 계약을 만족하는 문턱값을 내고, 포함 구간 기반 술어가 그 계약을 만족한다는 것도 증명한다. MPFR 포함 구간의 정확성과 C++ 코드 자체는 전제로 남는다. [설명](../docs/CONSISTENT_ROUNDING.md) |
| [Cr64.lean](CdfProof/Cr64.lean) | 2026-12-04 추가. binary64 연산만 쓰는 정규 CDF 평가기 `normal_cdf_cr64`의 실수 모델(52개 정리)이다. 볼 연산(덧셈, 곱셈, 잘라내기, 양수 상수 나눗셈, Newton 역수·역제곱근, 합집합)의 포함 관계, 표준 반올림 모델에서 반지름 `up`/`down`의 건전성, 재정규화와 긴 나눗셈의 정확성, 급수 꼬리, Laplace 연분수의 괄호(수렴을 쓰지 않음), 지수의 범위 축소·Horner·Taylor 나머지, `ln 2`와 Machin `π` 급수의 꼬리, 중점 비교 판정, `2^-180` 인증서 아래의 마지막 단계 종료를 증명한다. 오차 없는 변환의 정확성, 표준 반올림 모델, `Φ`의 급수 항등식, Mills 비의 양수 꼬리, 인증서, C++와 모델의 대응은 전제로 남는다. [설명](../docs/NORMAL_CR64.md) |
| [CrFamilies.lean](CdfProof/CrFamilies.lean) | 2026-12-04 추가. 문서의 분포 39개를 다루는 평가기 `crf::cdf`의 결정 층과 수론 보조정리(19개 정리)이다. 폭이 0으로 가는 포함 구간이 중점이 아닌 참값의 반올림 칸에 결국 들어간다는 것(Ziv 종료)과 그 판정의 건전성을 증명한다. 중점에서는 어떤 구간도 판정하지 못한다는 것, 정확한 유리수 값의 반올림도 다룬다. 수론 쪽으로는 binary64 중점의 기약 분모가 `2^e`(`e ≤ 1075`)라는 것, `r^(P/2^k)`의 유리성 판정(Bézout와 완전 거듭제곱), 비율 `ρ < 1` 양항 급수의 꼬리 상한, Burr XII·Dagum 동률 크기를 묶는 `u^C+v^C=2^E` 보조정리를 증명한다. 포함 구간 열(`Enclosures`), 초월수 정리와 Schanuel 추측, 근호 보조정리, 커널 오차 한계는 전제나 인용으로 남는다. [설명](../docs/CR_FAMILIES.md) |

`NearestRounding F`는 유한 값의 최근접 선택이라는 계약을 담는다. 실제 binary64를 구현한 타입은 아니며, ties-to-even, signed zero, NaN, overflow를 모두 모델링하지 않는다. 따라서 이 타입의 정리를 그대로 C++ 전체의 검증 결과라고 해석하면 안 된다.

`DirectedOps`는 이상적인 실수 방향 반올림 모델이다. 유한 지수 범위의 MPFR과 이를 모든 실수에서 동일시하지 않는다. `local_normal_interval_rounding_sound`는 실제 한 번의 평가에서 필요한 개별 부등식만 전제로 하므로 이러한 전역 동일시가 필요 없다. 실제 MPFR 호출이 그 부등식을 만족한다는 계약은 외부 가정으로 남는다.

모든 계약은 구조체 필드와 정리 매개변수로 드러난다. 새 전역 공리로 숨기지 않는다. `sorry`, `admit`, `native_decide`를 사용하지 않는다. 수학적 토대인 `propext`, `Classical.choice`, `Quot.sound`의 의존성은 검증 로그에 기록한다.

Lean을 설치한 환경에서는 다음과 같이 실행한다.

```text
cd formal
lake update
lake build
```

프로젝트의 `lean-toolchain`과 `lake-manifest.json`이 버전을 고정한다. 로컬 Lean은 `build/tools/lean/`에 두었으며 사용자 전역 설정을 변경하지 않았다. 프로젝트 루트에서 `python scripts/check_lean_proof.py`를 실행하면 전체 빌드와 모든 프로젝트 정리의 공리 감사를 재현한다. [검증 기록](../results/2026-10-15/lean-proof-audit.json)에 정리 목록, 가정의 범위, 소스·로그 해시를 보존한다.

초기 설치는 [Lean 공식 안내](https://lean-lang.org/install/manual/)를 따른다.

2026-12-04에는 `python scripts/check_lean_proof.py --results-dir results/2026-12-04`로 `ConsistentRounding`, `Cr64`, `CrFamilies`를 포함한 160개 정리를 검사했다([기록](../results/2026-12-04/lean-proof-audit.json)). 감사 스크립트는 이제 이름 공간과 섹션의 중첩을 따라 정리의 전체 이름을 만든다(예: `CdfProof.Cr64.InBall.mono`). 모든 정리의 공리 의존성은 `propext`, `Classical.choice`, `Quot.sound` 안에 있다.

2026-11-02에는 `python scripts/check_lean_proof.py --results-dir results/2026-11-02`로 58개 정리를 검사하고 [새 감사 기록](../results/2026-11-02/lean-proof-audit.json)을 남겼다. 기존 날짜의 기록은 보존한다. `constant_rounded_monotone_interval`은 끝점에서 인증한 반올림값이 같으면 그 사이 전체가 같은 값으로 반올림됨을 증명한다. CDF의 단조성과 실제 끝점의 정확성은 이 정리의 명시적 전제다.
