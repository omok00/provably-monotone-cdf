# Provably Monotone CDF

다양한 확률분포의 누적분포함수(CDF)를 **실제 부동소수점 계산에서도 단조 비감소하도록 구현하고 그 보장을 증명**하는 연구 프로젝트다. 표준정규분포는 첫 사례이며, 감마분포와 포아송분포로 연속·이산 CDF에 공통인 조건을 시험한다.

첫 구현은 IEEE 754 binary64에서 분포와 설정값을 고정한다. 모든 유한 입력에 대해 단조성을 보장하고, **명시한 입력 영역에서 CDF 상대오차 `10^-9` 이하**를 인증한다. 확률이 binary64의 최소 양수보다 작은 하측 꼬리에서는 이 상대오차를 일률적으로 보장할 수 없으므로, 단조성 보장과 상대오차 인증 영역을 구분한다.

## 현재 상태

2026-12-05: **binary64 전용 평가기 `normal_cdf_cr64`의 termination을 증명했다.** 꼬리 표 밖의 모든 활성 입력에서 6워드 단계 마지막 볼의 relative radius가 2^-271.58 이하임을 보였다. 필요한 값은 2^-235이고 여유는 36.58비트이다. 2^-180 인증서와 합치면 이 평가기는 NaN이 아닌 모든 binary64 입력에서 예외 없이 `RN(Φ(x))`를 반환한다.
- 증명의 재료는 누산 한 번의 오차(θ ≈ 2^-312), 연산별 relative radius 규칙, 반복 상한(Taylor 차수 ≤ 25, 급수 ≤ 176항, 연분수 ≤ 435단계), 상수의 radius이다. 수치는 정확한 유리수로 계산했다([script](scripts/check_cr64_termination.py), [기록](results/2026-12-05/cr64-termination.json)). 예외는 평가기 출력을 정확한 유리수로 읽은 상수의 radius이다. κ에 쓰는 Φ(−6)은 mpmath 300비트 값이지만, [range script](scripts/check_cr64_range.py)가 연분수 수렴값과 유리수 bound로 같은 κ를 다시 얻는다.
- 증명을 위해 코드를 네 군데 고쳤다. Renormalization과 `sign_of_sum`의 exact fallback(정수 limb), 정렬의 total order, `log2`를 쓰지 않는 연분수 멈춤 규칙, 2·3워드 단계의 예외 처리이다. 고친 코드는 499,796개 비교에서 불일치 0이었다([기록](results/2026-12-05/normal-cr64.json)).
- 종이 증명이고 Lean으로 검사하지 않았다. C++ 소스와 증명 모델의 대응은 소스를 읽어 확인했다.
- [Termination proof](docs/NORMAL_CR64_TERMINATION_KO.pdf)(26쪽), [증명을 읽기 위한 study guide](docs/NORMAL_CR64_STUDY_GUIDE_KO.pdf)(26쪽). 종합 보고서 7장에도 반영했다.
- [Correct rounding 전체 증명](docs/NORMAL_CR64_PROOF_KO.pdf)(44쪽, [소스](docs/NORMAL_CR64_PROOF_KO.tex)): soundness, range와 유한성(overflow 없음), 특수 경우와 tail table, certificate, termination을 한 문서에 모았다. Range lemma의 상수, Φ 값의 비교, termination script의 입력 상수는 [script](scripts/check_cr64_range.py)가 정확한 유리수로 검사한다([기록](results/2026-12-05/cr64-range.json)).

2026-12-04: **문서에 나오는 분포 39개 전부의 binary64 correct rounding 평가기** `crf::cdf`를 추가했다. 카탈로그 29개와 감마·Erlang·카이제곱·포아송·베타·Maxwell·반원·Student-t·F·역가우스이다. binary64 연산과 64비트 정수만 쓰고, 지수 범위와 정밀도에 상한이 없는 볼 연산으로 포함 구간을 만든다. 구간이 두 반올림 중점 사이에 들어오면 정확한 비교로 확인한 뒤 답한다(Ziv 방식). 참값이 중점일 수 있는 대수적 분포에는 정확한 유리수 동률 검사를 붙였다.
- **정확성(39개 전부)**: 반환값은 항상 `RN(F(x))`이다. 판정하지 못하면 예외를 던진다.
- **종료**: 분포마다 다르다.
  - 13개(지수·로지스틱·코시·포아송 등)는 Lindemann·Niven·Gelfond–Schneider 정리로 참값이 중점일 수 없다.
  - 11개(균등·Pareto·Burr XII·Dagum·기하 등)는 중점이 될 수 있는 모든 경우를 정확 검사가 계산함을 증명했다.
  - Gumbel 두 가지와 Gompertz는 Schanuel 추측 아래에서만, Kumaraswamy는 크기 상한 안에서만 증명된다.
  - erf·불완전 감마·베타 계열 11개(일반 정규, 감마, 베타, t 등)는 수학의 미해결 문제에 걸려 있다. 정수 shape 감마, 홀수 자유도 t 같은 부분 사례는 증명된다.
- **시험**: 무작위·지지 끝·먼 꼬리 입력 90,981개, 정확한 중점 14개, 그 이웃 28개가 mpmath·정확한 분수 참조와 모두 일치했다. 시험 중 `exp` 커널의 정수 변환 결함 하나를 찾아 고쳤다. 결함은 예외만 냈고 틀린 값은 내지 않았다.
- **Lean**: 결정 층과 수론 보조정리를 형식화했다([CrFamilies.lean](formal/CdfProof/CrFamilies.lean), 정리 19개). Ziv 종료, 중점의 이진 분모, 유리수 거듭제곱 판정, 급수 꼬리, `u^C+v^C=2^E` 보조정리가 들어 있다. `CdfProof`는 160개, 전체 234개다.
- **한계**: 구현은 160워드에서 멈춘다. 설정값이 크면(약 10^7 이상) 급수 상한에 걸린다. 호출당 수십 µs–수 ms로 느리다.

종합 보고서에는 10장으로 넣었다. [공식·증명·결과·한계](docs/CR_FAMILIES.md), 실행: `python scripts/check_cr_families.py --per-family 2000`.

2026-12-04: **표준정규 correct rounding을 binary64 연산만으로 하는 평가기** `normal_cdf_cr64`를 추가했다. 기존 `normal_cdf_rn`은 꼬리 표 밖에서 256비트 MPFR `erfc`를 불렀다. 새 평가기는 MPFR·GMP·`long double` 없이 binary64 여러 개의 정확한 합과 binary64 반지름으로 볼 연산을 한다. 오차 없는 TwoSum·TwoProd(Dekker, 또는 하드웨어 FMA)를 쓰고, 상수 `ln 2`, `1/√(2π)`도 실행 중에 계산한다. 2워드(약 106비트)부터 시작해 판정되지 않으면 3워드, 6워드로 넘어간다. 반환값은 포함 구간이 두 반올림 중점 사이에 있음을 정확한 부호 계산으로 확인한 뒤에만 나오므로 항상 `RN(Φ(x))`이다. 6워드 단계가 반드시 판정한다는 것은 2^-180 ulp 인증서와 폭 조건의 증명(2026-12-05, 위 항목)에서 나온다.
- 기존 평가기와 비트 단위로 비교했고, 각 단계를 따로 강제한 실행을 포함해 45만 비교에서 불일치는 0건이었다. 중점 근처 입력 25,765개와 저장된 최근접 입력(중점까지 5.6×10⁻¹⁸ ulp)이 포함된다.
- 6워드 단계의 최소 여유는 53비트였다.
- 호출당 시간은 약 13 µs로, 기존 평가기(약 0.78 ms)보다 약 60배 빠르다.
- 볼 연산, 반지름 반올림, 급수·연분수·지수의 포함 구간, 판정과 종료 논증을 Lean으로 형식화했다([Cr64.lean](formal/CdfProof/Cr64.lean), 정리 52개). `CdfProof` 141개 전체를 다시 감사했다([기록](results/2026-12-04/lean-proof-audit.json)). 오차 없는 변환의 정확성, 표준 반올림 모델, `Φ`의 급수 항등식, Mills 비의 연분수, 인증서는 정리의 전제이다.
- (12-04 당시) 6워드 단계의 폭 조건이 모든 입력에서 성립한다는 증명은 없었다. 2026-12-05에 증명했다(위 항목).
- 종합 보고서에서 이 평가기가 256비트 MPFR 런타임을 대체한다(7장). MPFR는 오프라인 인증과 시험 기준값에만 쓴다.

MinGW-w64의 소프트웨어 `fma`가 일부 입력에서 틀린 잔차를 낸다는 것도 찾았다. 기존 빠른 경로는 `-mfma`로 빌드해 영향이 없다. [방법·증명·측정·한계](docs/NORMAL_CR64.md), 실행: `python scripts/check_normal_cr64.py`.

2026-12-04: **정준 문턱값 반올림**을 추가했다. 정확한 반올림 없이 단조성을 주는 일반 방법이다. 반올림 중점마다 입력과 무관한 문턱값을 엄밀한 포함 구간으로 한 번 정하고(이분 탐색), 출력은 입력이 지난 문턱값의 개수로 정한다. 따라서 출력은 문턱값과 무관하게 단조다. 또 항상 충실하고, 참값이 중점에서 `ulp·2^-R`보다 멀면 정확한 반올림과 같다. 필요한 정밀도는 어려운 입력 탐색 없이 미리 정해지며, 설정값마다 표를 만들 필요도 없다. 이 정리들은 Lean으로 검증했다(추상 모델, 정리 24개). 정규·감마·베타 오라클로 실험했다(측정).
- SciPy 역전 지점 주변의 연속 입력 20만 개에서, SciPy의 역전은 각각 5,377·42,177·36,206건이었고 이 방법은 0건이었다. 문턱값 458,274개는 mpmath로 독립 확인했다.
- 표준정규에서는 중점 근처 입력 25,765개를 포함한 모든 비교에서 인증된 correct rounding과 같았다.
- 평평한 감마 꼬리에서는 출력 간격의 1/128 정확도로 계산한 값을 그대로 반올림하면 역전이 2,793건 생겼고, 이 방법은 0건이었다.

호출당 수십–수백 µs로 아직 느리다. [이론·증명·결과·한계](docs/CONSISTENT_ROUNDING.md), 실행: `python scripts/check_consistent_rounding.py`.

2026-12-02: **합성만으로 단조성이 증명되는 CDF 29개 분포군(76개 인스턴스)을 구현·인증했다.** 식의 각 연산이 입력 순서를 어떻게 바꾸는지 추적하는 분산 계산법을 검사기로 구현했고, 규칙의 건전성은 Lean으로 검증했다(정리 64개, 실수 위의 추상 단조 반올림 모델). 인증된 함수는 인접 입력 23.3억 쌍에서 역전 0건이었고, 검사기가 거부한 교과서식 7개에서는 모두 실제 역전을 찾았다. 20개 분포군은 관측 오차가 전 범위에서 수 ULP이고, 9개는 꼬리에서 조건수만큼 커진다(측정값이며 상한 증명이 아니다). 초월수 정리로 종료가 보장되는 **correctly rounded 평가기 7종**(지수, 로지스틱, 라플라스, 와이블, 코시, 정수 shape 감마, 포아송)도 추가했다. SciPy 1.18.1의 48개 사례를 스캔해 32개에서 역전을 관측했다. [방법·결과·한계](docs/COMPOSITIONAL_MONOTONE_CDF.md), [측정 표](results/2026-12-02/monocdf-summary.md). 일반 shape의 감마와 베타는 아직 인증된 구현이 없다.

같은 날 **일반 shape 감마와 베타 CDF**의 인증된 단조 구현도 추가했다. `log F`를 `log x`에 대해 부호가 고정된 2차식으로 보간하므로, 평가식이 위 계산법으로 타입이 맞고 단조성이 구조에서 나온다. 정확도는 조각마다 `F≥2^-1000`인 모든 x에서 상대오차 `≤1e-9`로 인증한다. 감마 14개, 베타 11개 설정값이 모두 인증됐다. SciPy에서 역전이 관측된 감마·베타·카이제곱 설정값이 전부 포함된다. 표 크기는 0.2–413 KB, 호출당 시간은 약 15–40 ns다. 감마 shape 2는 1,757조각(70 KB)으로, 같은 범위·정확도의 x-선형 표(8.4 MiB)보다 125배 작고, shape 50에서는 960배 작다. [방법·증명·결과](docs/MONOTONE_LOGQUAD_TABLES.md). 표준정규 correct rounding 평가기에는 연분수 포함 구간을 쓰는 빠른 앞단을 붙였다. 50만 입력에서 기존 평가기와 비트 단위로 같았고, 호출당 시간은 약 32 µs로 기존(0.6–1.6 ms)보다 20–50배 빠르다. [빠른 앞단](docs/NORMAL_RN_FAST.md).

```powershell
python scripts/run_monocdf.py --stress-scale 2
python scripts/check_cr_ziv.py
python scripts/check_variance_lean.py
python scripts/run_gamma_tables.py
python scripts/run_beta_tables.py
python scripts/check_normal_rn_fast.py
```

2026-11-22: **표준정규 CDF의 전 입력 correct rounding 인증이 완료됐다.** 120/120개 영역, 활성 binary64 입력 533,113,605,889,982,462개를 모두 덮었고 `H180` 후보는 0개였다. 문서화한 계약(IEEE 환경, MPFR의 방향 반올림, 검색 소스와 SLZ 모델의 대응) 아래의 인증이며 C++ 전체의 형식 검증은 아니다. 런타임은 [`normal_cdf_rn`](src/normal_total_certificate.hpp), 닫는 인증서는 [NORMAL_TOTALITY_COMPLETE](docs/NORMAL_TOTALITY_COMPLETE.pdf), 상태 기록은 [normal-totality-status.json](results/2026-11-03/normal-totality-status.json)이다. 아래 11월 11일 이전 항목의 “미완료” 표현은 당시 기록이다.

2026-11-11 최신 [독립 감사](results/2026-11-11/normal-certifying-economized.json)는 새 빌드의 완료 조각 133개를 포함해 **118/120개 영역, 활성 binary64 입력 99.6627%**를 덮는다. 음수 입력의 두 영역 일부가 남아 있다. 완료 요구 검사는 예상대로 미완료를 반환했고 전 입력용 헤더는 생성하지 않았다. [이번 단계의 검사·측정·실행 기록](results/2026-11-11/research-update-economized.json)을 보존한다.

2026-11-11: Chebyshev economization을 실제 검색기에 연결하고 세 검색을 새 빌드로 전환했다. 최종 격자 차수 9를 유지하면서 11차 Taylor 다항식에서 두 Chebyshev 항을 제거하고, 제거·계수 반올림 오차를 포함 상한에 더한다. Hermite·스케일 인자의 공통 계산도 재사용한다. 원래 검사 14개와 추가 안전 검사 21개, 독립 잔차 포함 검사 459개, 원본과의 계수 생성 동등성 324개를 통과했다. [Lean 보조정리 3개](formal/Economization.lean)와 [3페이지 증명 PDF](docs/NORMAL_ECONOMIZED_SEARCH.pdf)를 추가했고 폰트를 모두 내장했다. 같은 구간을 5회씩 비교한 측정에서는 기존 주·꼬리 빌드보다 중앙값 시간이 **17.0–32.6% 감소**했다. 이는 로컬 측정이며 전역 성능 보장이 아니다. 이전 완료 조각은 보존했고 새 증명 자료를 최종 인증 검사에도 연결했다. **전 입력 보장은 아직 미완료**이며, 최신 범위는 [독립 감사](results/2026-11-11/normal-certifying-economized.json), 실행 중인 프로세스는 `python scripts/normal_campaign_status.py`로 확인한다. [구현·검증·재현 방법](research/bacsel_normal/README.md#2026-11-11-economization의-실제-검색-적용)을 참고한다.

2026-11-10 어려운 영역 조사: 현재 로그로 진행 중 비용의 지수적 증가를 확정할 수는 없었다. 남은 영역에만 적용할 후보로 Chebyshev economization을 시험했다. 다섯 셀에서 최종 차수 9를 유지하면서 인증 오차 상한이 약 512배 줄었고, 반지름을 1.75배 키워도 기존 상한보다 작았다. **실제 SLZ 처리율 개선은 아직 시험하지 않았고 기존 인증 범위에 추가하지 않았다.** [리서치와 대안 비교](docs/HARD_REGION_RESEARCH.md), [2페이지 수식·증명 PDF](docs/NORMAL_ECONOMIZATION.pdf), [재현 결과·정확한 hex 상한](results/2026-11-10/hard-region-research/economization.json)을 보존한다. 기존 세 검색은 그대로 진행한다.

2026-11-10 추가: 검색기가 실제로 쓰는 행만 전체 열에 걸쳐 복원하는 최적화와, 마지막 입력을 직접 검사하고도 실패를 반환하던 경계 사례 수정을 검증했다. 기존 빌드에서도 실패를 재현했고, 수정한 빌드는 직접 전수 검사한 후보 58개와 일치했다. 새 빌드는 전수 비교·변조 거부 14개 및 추가 안전 검사 21개를 통과했다. 캐시·전체 행렬에 관한 보조정리 7개를 Lean으로 따로 검사했고 [3페이지 증명 PDF](docs/NORMAL_SEARCH_REFINEMENTS.pdf)의 모든 폰트를 내장했다. 세 시험점의 순서 교대 측정에서 eager 복원보다 중앙값 시간이 4.9–7.7% 줄어 가운데 검색에 적용했다. [자세한 변경·검증 범위](research/bacsel_normal/README.md#2026-11-10-추가-행-복원과-마지막-입력의-완료-상태)를 참고한다. **전 입력 correct rounding 성공 보장은 아직 미완료다.**

새 빌드의 완료 조각을 포함한 [독립 감사](results/2026-11-10/normal-certifying-refined.json)는 117/120개 구간, 활성 입력 약 **99.04%**를 덮는다. 세 검색 모두 실제 PID를 대조했고, 반복 전체 로그 감사의 비율을 줄이기 위해 모두 1,800초 배치로 재개했다. 완료 조각은 보존하고 미완료 시도만 재시도 대상으로 남겼다. [이번 단계의 결과·해시](results/2026-11-10/research-update-refinements.json)를 보존한다.

2026-11-10: [인증용 독립 감사](results/2026-11-10/normal-certifying-tuned.json)는 **117/120개 구간, 활성 입력 약 99.03%**를 덮는다. 전 입력 수치 반환 성공 보장은 아직 미완료다. 남은 검색의 비용을 줄이기 위해 전체 행 검사는 유지하면서 격자 계산에 선택하는 열 수를 줄인 별도 빌드를 검증했다. 전수 비교·변조 거부 14개 검사와 저장·복구·중앙부터의 입력 배정 등 15개 검사가 통과했다. 가운데 검색은 새 빌드와 1,800초 배치로 숨김 백그라운드에서 재개했다. [실험과 변경 이유](research/bacsel_normal/README.md#2026-11-10-검색-비용과-작업-배정-개선), [실행 기록](results/2026-11-10/controllers/), [최종 인증 소스 해시 사전 검사](results/2026-11-10/finalization-preflight.json)를 보존한다. 같은 세 구간을 순서 교대로 비교했을 때 두 곳은 중앙값 시간이 7.6–9.5% 줄었고, 한 곳은 약 0.8% 늘었다. 이 속도 실험은 완료 범위의 증거로 사용하지 않는다.

2026-11-09: **MPFR 없이 binary64와 FMA만 사용하는 중앙 정규 CDF 인증 경로**를 `|x|<=2`까지 구현했다. `|x|<=1`은 기존 24차, 그 바깥은 40차 Taylor 다항식의 보상 Horner 평가를 사용한다. 정확한 유리수 계수 인증과 구간 오차 누적으로 반환값의 올바른 반올림을 판정한다. [구현](src/normal_central_fast.cpp), [호출 API](src/normal_central_fast.hpp), [수학적 증명 PDF](docs/NORMAL_CENTRAL_FAST.pdf) · [LaTeX](docs/NORMAL_CENTRAL_FAST.tex), [검사 기록](results/2026-11-09/normal-central-fast.json)이 있다. 시험 입력 80,031개 중 80,028개를 이 경로에서 인증했고 오답은 없었다. 미판정 3개는 알려진 중앙 난점 1개와 범위 밖 이웃 입력 2개이며 기존 검사 평가기로 확인했다. `[-2,2)` 표본에서 새 하이브리드는 약 1.70 us/호출, 기존 검사 평가는 약 9.96 us/호출이었다. 다섯 번의 순서 교대 측정에서 중앙값을 사용했으며, 해당 표본·동시 검색 환경의 결과이고 전역 성능 보장은 아니다. 계수·밀도 상수는 MPFR 대신 정확한 유리수 부등식으로 인증했다. 여러 binary64 성분을 이용하는 보상 계산이고, 기존 기본 평가기와 별도 API로 제공한다. 초기 `[-1,1]` 구현·증명·측정은 [이전 버전 기록](results/2026-11-09/central-fast-v1/manifest.json)에 보존했다. **전체 binary64 입력에서의 수치 반환 성공은 아직 미완료다.**

검색은 실행 초기화 오류 기록을 보존하면서 실패한 두 조각만 복구해 재개했다. 세 번째 실행을 추가한 [11월 9일 독립 감사](results/2026-11-09/normal-certifying-three-lanes.json)는 117/120개 구간, 활성 입력의 약 98.34%를 덮는다. [주 실행](results/2026-11-03/normal-full-campaign.json), [큰 입력 쪽 보조 실행](results/2026-11-03/normal-tails-campaign.json), [중간 지수 보조 실행](results/2026-11-03/normal-middle-campaign.json)이 각각 남은 구간을 처리한다. 전 입력 인증용 검색 결과와 중앙 경로의 표본 검사는 구분한다.

```powershell
python scripts/check_normal_central_fast.py
python scripts/check_normal_central_standalone.py
python scripts/build_normal_central_proof.py
build/normal-central-fast/normal-central-fast.exe eval -2 --fast-only
build/normal-central-fast/normal-central-fast.exe eval 0x1.910f7e7f3b0c7p-51
build/normal-central-fast/normal-central-only.exe -2
python scripts/normal_campaign_status.py
```

`normal-central-only.exe`는 MPFR·GMP·CORE-MATH를 링크하지 않는 독립 실행 파일이다. 인증에 성공한 경우에만 값을 출력하며, 미확정 또는 대상 범위 밖이면 값 없이 종료 코드 2를 반환한다. [링크 의존성과 CLI 검사](results/2026-11-09/normal-central-standalone.json)를 확인할 수 있다. 검색 상태는 파일의 `searching` 문자열만으로 판단하지 않고, `normal_campaign_status.py`로 실제 PID·프로세스 생성 시각·실행 인자를 대조한다. 세 검색은 숨김 백그라운드 실행으로 재시작했고 [실제 실행 확인](results/2026-11-09/normal-controller-status.json)을 별도로 보존한다.

2026-11-03: [전체 인증 실행 관리기](scripts/run_normal_full_campaign.py)를 추가했다. 30분 뒤 멈추는 제한 없이 남은 구간을 이어 처리하고, 전 범위가 덮이면 후보 값 인증과 고정 256비트 런타임 생성까지 검사한다. 현재는 **전 입력 보장 미완료**다. Windows의 카운터 폭을 명시한 빌드만 [인증용 완료 범위](results/2026-11-03/normal-certifying-coverage.json)로 인정하며, 이전 [전체 실행 기록](results/2026-11-03/normal-combined-coverage.json)과 구분한다. 기본 빌드와 열 투영 빌드는 각각 전수 비교·변조 거부 14개, 저장·복구·제외 범위 검사 13개, [Lean 정리 65개](results/2026-11-03/lean-proof-audit.json)를 통과했다. 조각 크기와 격자 설정을 조정했고, 진행 집계와 별도의 전체 감사를 분리하여 반복 작업 비용을 줄였다. [현재 실행 상태](results/2026-11-03/normal-full-campaign.json), [생성 전 완료 검사](scripts/finalize_normal_totality.py), [갱신한 증명 PDF](docs/NORMAL_TOTALITY_CERTIFICATE.pdf)를 확인할 수 있다. 완료 검사는 미완료 범위에서 전 입력용 헤더를 생성하지 않는다.

2026-11-02 전 입력 인증 작업: [고정 정밀도 구간 폭 정리와 종료 인증서의 명세](docs/NORMAL_TOTALITY_CERTIFICATE.pdf) · [LaTeX](docs/NORMAL_TOTALITY_CERTIFICATE.tex)를 작성하고, [BaCSeL 정규 CDF 검색기](research/bacsel_normal/README.md)를 구현했다. 256비트 포함 구간의 폭이 국소 binary64 간격의 `2^-188`배보다 작음을 증명했다. 기본 검색은 88/120개 구간을 완료했다. 추가로 **`x>=7.5` 또는 `x<=-38.25`인 모든 표준정규 CDF 입력의 정확한 반올림값을 반환하는 [독립 런타임 표](src/normal_tail_table.hpp)**를 구현했다. 4,498개 상수 구간, 8,996개 끝점을 별도 512비트 공식과 정확한 유리수 반올림 셀 검사로 인증했다. 검색과 상수 인증서를 합쳐 89/120개 입력 구간이 완전히 덮였고, 나머지는 중단·재개 가능한 조각 검색을 진행한다. **중앙 구간을 포함한 전 입력 수치 반환 성공은 아직 미증명이다.** [최신 합집합 감사](results/2026-11-02/normal-combined-coverage.json), [꼬리 인증서](results/2026-11-02/normal-tail-validation.json), [Lean 보조정리 58개 검증](results/2026-11-02/lean-proof-audit.json)을 보존한다.

2026-11-02 브루트포스: [7개 구현을 서로 다른 입력 2,343,211개에서 비교한 결과](docs/NORMAL_BRUTE_FORCE.md)를 정리했다. 입력 변환만 정확히 반올림한 조합에서도 **850단계 반례**를 찾았다. FMA·1차 보정 후보는 관측 최대 1단계였지만 오답이 남았다. 세 인증 방식에는 오답·미확정·인접 역전이 없었으며, 비용이 큰 독립 급수는 공통·집중 표본 64,993회에서 검사했다. 관측값을 전 입력 상한으로 간주하지 않는다. [통합 결과·해시](results/2026-11-02/normal-bruteforce-summary.json)

2026-11-02 추가: [`erf`·`erfc`에 의존하지 않는 정규 CDF 급수 인증기](src/normal_series.cpp)와 [정식 증명 PDF](docs/NORMAL_SERIES_CERTIFICATE.pdf) · [LaTeX](docs/NORMAL_SERIES_CERTIFICATE.tex)를 추가했다. CORE-MATH 소스, Chevillard–Revol 원문, MPFR의 공식 *Algorithms and Proofs*를 대조했다. 입력 제곱의 정확성, 급수 꼬리, 실제 방향 반올림 연산의 포함 관계와 구간 폭을 증명했다. **성공한 반환값은 최근접 짝수 반올림의 정확한 값이며, 모든 입력에서 예산 내 수치 반환에 성공한다는 보장은 아직 없다.** 재현: `python scripts/check_normal_series.py`; 259개 기준값 비교와 32개 독립 공식 비교를 통과했다. [조사 근거](results/2026-11-02/normal-cr-source-audit.json)와 [검사 결과](results/2026-11-02/normal-series.json)를 보존한다.

2026-10-15 추가: [`x/√2`의 정확한 반올림과 정규 CDF 검사 평가기](docs/NORMAL_CORRECT_ROUNDING.md)를 구현했다. 입력 변환은 모든 유한 binary64 입력에서 올바른 반올림과 유한 종료를 증명한다. CDF는 CORE-MATH 양 끝점 또는 MPFR 포함 구간으로 **확정된 반올림 결과만 반환**하며, 예산 안에서 미확정이면 예외를 낸다. CDF 전 입력의 종료·정밀도 상한 증명은 아직 없다. 재현: `python scripts/run_rounding.py`, 실행: `build/normal-checked.exe eval 8`. 아래 세 분포의 `10^-9` 근사 계약과 구분한다.

2026-10-05: 정규·감마·포아송의 세 고정 설정값에서 **C++ 구현, 구조적 단조성 증명, 오차 인증, 경계 검사와 로컬 속도 측정**을 완료했다. 공통 기반은 인증된 적응형 표와 단조 선형 보간이며, 정규 `erfc` 조합과 포아송 양수 항 누적도 구현했다. 빠른 실행 파일에는 MPFR/GMP 의존성이 없다.

| 구현 | CDF 상대오차 인증 영역 | 인증한 내부 상대오차 상한 |
| --- | --- | --- |
| 정규 표·보간 | `x >= -10` | `8e-10` 이하 |
| 감마 shape 2, scale 1 표·보간 | `x >= binary64(0.01)` | `8e-10` 이하 |
| 포아송 λ=4 표 조회 | `x >= 0` | `2^-53` 이하 |
| 정규 CORE-MATH erfc 조합 | `x >= -37.5` | `2.166e-12` 이하¹ |
| 포아송 λ=4 양수 누적 | `x >= 0` | `8.882e-15` 이하 |

오른쪽 포화까지 포함해 위 영역에서는 상대오차 `≤1e-9`다. 단조성은 영역 밖에서도 성립한다. 정규 표의 `x<-10`과 감마 표의 `0<x<0.01`은 0을 반환하므로 정확도 보장 밖이다. ¹ 정규 커널 조합은 CORE-MATH의 올바른 반올림 계약을 가정한다. 모든 인증은 지정한 IEEE 실행 환경과 MPFR 계약 아래의 수학적 인증이며 증명 보조기의 기계 검증은 아니다.

아이디어 비교, 실패한 공식의 반례, 실제 표 크기와 후속 과제는 [진행 기록](docs/IMPLEMENTATION_STATUS.md), 실제 연산의 증명은 [증명 문서](docs/TABLE_PROOF.md)에 있다. [SciPy 자체 실험](docs/SCIPY_MONOTONICITY.md)도 별도로 기록했다.

**연구 기여는 아직 확정하지 않았다.** 정규 erfc 조합과 현재 세 고정 사례는 기준 구현이다. 주 연구 대상은 일반적인 감마·베타 CDF로 옮기고, 실제 계산의 단조성·오차 인증을 유지하면서 표의 메모리와 설정값별 비용을 줄이는 공통 구조를 비교한다. [연구 초점과 기여의 판단](docs/IMPLEMENTATION_STATUS.md#연구-초점과-기여의-판단)

## 빌드와 실행

Windows의 MinGW-w64 GCC, MPFR, GMP와 Python을 사용한다. 현재 GCC 14.2.0, MPFR 4.2.1이며 `C:\msys64\mingw64\bin`이 PATH에 있다. 정규 CORE-MATH 빌드는 SSE4.1·AVX·FMA 지원 CPU가 필요하다.

```powershell
python scripts/build.py
build/table-tool.exe generate build/tables
build/cdf-fast.exe normal-table -1
build/cdf-fast.exe gamma2-table 1
build/cdf-fast.exe poisson4-table 4
build/cdf-fast.exe normal-core -37.5
build/cdf-fast.exe poisson4-sum 4
```

전체 표 재검증·커널 인증·실험·결과 기록은 `python scripts/run_research.py`로 재현한다. 표가 없으면 생성하고, 이미 있으면 검증한다. 재생성하려면 `--regenerate`를 붙인다. 생성한 큰 표와 실행 파일은 `build/`에 두며 Git에서 제외한다. 작은 인증서와 해시는 [결과 폴더](results/2026-10-05/)에 보존한다. 라이브러리로 사용할 때는 [`table.hpp`](src/table.hpp)의 API로 표를 한 번 로드하고 반복 호출한다. CLI 한 번의 실행 시간에는 표 로딩 비용도 포함된다.

API 사용 전 `check_fp_environment()`를 호출하고 최근접 짝수 반올림·점진적 언더플로 환경을 유지한다. 임의의 설정값 전체나 생존함수의 상대오차는 현재 인증 대상이 아니다.

## 문서

| 문서 | 내용 |
| --- | --- |
| [연구 결과 종합 보고서의 각 장 (LaTeX)](docs/research_report/) | 2026-12-05까지의 전체 결과를 장별로 정리한 96쪽 보고서: 배경, 기준 구현, 정규 CDF correct rounding의 판정·전 입력 인증·빠른 경로, binary64 연산만 쓰는 런타임 평가기와 그 Lean 형식화·termination 증명(7장), 합성 계산법, 로그–2차 표, 문서화된 39개 분포의 64비트 correct rounding(10장), Lean 검증 범위(정리 234개), 정준 문턱값 반올림(12장). 표지가 든 주 파일과 PDF는 과제 제출본이라 저장소에 없다. |
| [정준 문턱값 반올림](docs/CONSISTENT_ROUNDING.md) | 정확한 반올림 없이 단조성·충실성을 주는 일반 방법: 정의, 증명(Lean 대응), 정규·감마·베타 실험, SciPy 비교, 관련 연구와 한계 |
| [감마·베타의 로그–2차 단조 표](docs/MONOTONE_LOGQUAD_TABLES.md) | 타입이 맞는 평가식, 감마 `φ'=a/S`의 오목성, 베타의 반사·누적률 상한, 조각별 오차 인증과 결과 |
| [binary64 연산만 쓰는 표준정규 correct rounding](docs/NORMAL_CR64.md) | MPFR 없이 binary64 확장(TwoSum·TwoProd)과 볼 연산으로 하는 2·3·6워드 판정, 건전성·종료 논증, 45만 비교, 시간 |
| [표준정규 correct rounding의 빠른 앞단](docs/NORMAL_RN_FAST.md) | 96비트 연분수·MPFR 포함 구간 판정, 기존 인증 평가기로의 대체, 일치·속도 측정 |
| [합성으로 증명되는 단조 CDF](docs/COMPOSITIONAL_MONOTONE_CDF.md) | 분산 계산법과 건전성, 29개 분포군의 인증·정확도·속도, 거부된 식의 실제 역전, SciPy 스캔, correct rounding의 종료 분류와 Ziv 평가기 7종 |
| [표준정규 전 입력 인증의 완료 인증서 (PDF)](docs/NORMAL_TOTALITY_COMPLETE.pdf) · [LaTeX](docs/NORMAL_TOTALITY_COMPLETE.tex) | 120/120 영역 완료, 계약과 검증 범위, 결과물 해시 |
| [전 입력 종료 인증서의 명세 (PDF)](docs/NORMAL_TOTALITY_CERTIFICATE.pdf) · [LaTeX](docs/NORMAL_TOTALITY_CERTIFICATE.tex) | 균일 구간 폭, 상수 꼬리 인증, SLZ의 핵심, 고정 256비트 성공 조건과 미완료 범위 |
| [정규 CDF 완전 검색 도구](research/bacsel_normal/README.md) | BaCSeL·MPFR·FLINT 어댑터, 정확한 입력 범위, 전수 검사와 재현 방법, GPL 라이선스와 미완료 의무 |
| [정규 CDF 브루트포스 결과](docs/NORMAL_BRUTE_FORCE.md) | 7가지 구현, 약 234만 고유 입력, 중점·꼬리·변환 오차 집중 탐색, 정확한 hex 반례와 재현 방법 |
| [정규 CDF의 독립 급수 인증 (PDF)](docs/NORMAL_SERIES_CERTIFICATE.pdf) · [LaTeX](docs/NORMAL_SERIES_CERTIFICATE.tex) | CORE-MATH·MPFR 증명 자료 검토, erfc에 의존하지 않는 반환값 정확성 증명, 구간 폭과 성공 조건; 전 입력 성공은 미증명 |
| [English background and proof (PDF)](docs/NORMAL_CORRECT_ROUNDING_EN.pdf) · [LaTeX](docs/NORMAL_CORRECT_ROUNDING_EN.tex) | CDF·binary64·오차·반올림의 상세 배경, 예제와 전체 수학적 증명, Lean 검증 범위·확인 문제 |
| [현재 구현과 선택 이유](docs/IMPLEMENTATION_STATUS.md) | 여러 후보의 실제 결과, 실행 방법, 남은 확장 |
| [단조성·오차 증명](docs/TABLE_PROOF.md) | 실제 binary64 연산, 전체 구간 인증, 커널 계약과 정확도 영역 |
| [정규 CDF 반올림의 수학적 증명 (PDF)](docs/NORMAL_CORRECT_ROUNDING.pdf) · [LaTeX](docs/NORMAL_CORRECT_ROUNDING.tex) | 입력 변환의 정확성과 종료, CORE-MATH 끝점 판정, MPFR 포함 구간; CDF 전 입력 수치 반환은 미증명 |
| [Lean 증명과 검토 범위](formal/README.md) · [검증 기록](results/2026-12-04/lean-proof-audit.json) | 핵심 수학적 판정의 기계 검증, 정리별 가정과 남은 C++·binary64 대응 |
| [반올림 구현과 실험 기록](docs/NORMAL_CORRECT_ROUNDING.md) | API 사용법, 반례와 로컬 표본 검사; 정식 증명은 위 LaTeX 문서 |
| [CORE-MATH erfc 소스 해설](docs/CORE_MATH_ERFC_WALKTHROUGH.md) | 함수·줄 번호별 계산 구조, double-double·다항식·반올림 판정·예외 입력, 실행 추적과 보장 근거 검토 |
| [정규 erfc 합성의 정확한 최대 ULP 거리 (PDF)](docs/NORMAL_ULP_BOUND.pdf) · [LaTeX](docs/NORMAL_ULP_BOUND.tex) | 기존 `normal_core`의 전 입력 단계 거리 상한 1,716과 달성 예; IEEE·CORE-MATH·MPFR 계약을 가정한 조건부 증명 |
| [인증서와 실험 결과](results/2026-10-05/) | 수치 상한, 진단 검사, 로컬 측정, 재현 환경·해시 |
| [초기 구현 설계](docs/IMPLEMENTATION_1E9.md) | 2026-10-01 설계안과 비인증 용량 추정 |
| [MPFR 기준 구현의 인증](docs/CERTIFICATION.md) | 비교 기준 함수의 증명과 범위 |
| [작업 명세](docs/SPEC.md) | 함수 계약, 인증 영역, 평가 지표 |
| [기존 구현 분석표](docs/BASELINES.md) | GSL·SciPy의 현재 조사 상태와 기록 양식 |
| [관련 논문과 방법론](docs/LITERATURE.md) | 단조성·오차 인증·올바른 반올림 문헌 |
| [읽을 자료](docs/REFERENCES.md) | 지도교수 지정 자료와 추가 참고문헌 |
| [초기 로드맵](docs/ROADMAP.md), [초기 설계 메모](docs/DESIGN.md) | 기존 계획; 현재 상태와 보장은 위 진행 기록·증명 문서가 우선 |

실험에서 단조성 위반이 관측되지 않았다는 결과와 모든 입력에 대한 증명은 별개의 산출물이다.
