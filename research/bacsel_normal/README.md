# Normal-CDF hard-case search

## 2026-11-11 economization의 실제 검색 적용

[독립 감사](../../results/2026-11-11/normal-certifying-economized.json)는 새 세 실행의 완료 조각 28·43·62개를 포함해 **118/120개 영역, 활성 입력 99.6627%**를 덮는다. 남은 영역은 `negative-e+5`, `negative-e+6`이며 전 입력 성공은 아직 미완료다. [이번 단계의 결과·해시](../../results/2026-11-11/research-update-economized.json)를 보존한다.

전날의 근사 오차 실험을 실제 SLZ 검색에 적용했다. 선택한 빌드는 `bacsel-economized-cached-d9`이며, 이전 빌드를 수정하지 않고 별도 폴더에서 만들었다. 실행별 복사본도 소스·실행 파일·manifest가 원본과 같은지 검사한다. 원본, 계수 계산을 재사용하는 대조군, economization과 재사용을 함께 적용한 변형을 비교했다.

셀의 정규화 변수 `|v|<=1`에서 `P11=sum(a_j*v^j)`를 계산한 뒤 다음 9차 다항식을 만든다.

```
P9 = P11 - (a10/512)*T10 - (a11/1024)*T11
error <= Taylor_remainder_order12 + original_coefficient_error
         + abs(a10)/512 + abs(a11)/1024 + exact_conversion_error
```

Chebyshev 계수와 변환은 정확한 유리수로 처리한다. 계산된 새 계수를 MPFR로 옮길 때 생기는 오차도 정확히 합산한다. 호출부 `bnddiff`는 SLZ 차수 9에 대해 **해석적 Taylor 차수 11**을 사용하여 12차 나머지를 계산한다. 최종 격자에 넘기는 계수는 10개이며, 기존 full-row norm·정수 결합·Hensel·최종 후보 검사는 유지한다. 상한을 줄였다는 이유만으로 후보를 생략하지 않는다. [구현](normal_economized.hpp), [재사용한 점화식](normal_cached_taylor.hpp), [3페이지 수학적 증명](../../docs/NORMAL_ECONOMIZED_SEARCH.pdf) · [LaTeX](../../docs/NORMAL_ECONOMIZED_SEARCH.tex)가 있다.

Hermite 점화식과 스케일 인자는 이전 계수의 prefix를 재사용한다. 처음부터 다시 계산할 때와 같은 방향 반올림 연산을 같은 순서로 적용한다. 원본과의 비교는 두 함수·여섯 차수·여러 중심과 셀 크기에서 324개 사례, 계수 2,538개를 검사했으며 값·부호 있는 영·오차 예산이 모두 일치했다.

[수치 검사](../../results/2026-11-11/economized-cached-search-validation.json)는 기존 검사 14개와 스레드·캐시·마지막 입력 등 추가 검사 21개를 통과했다. 실제 컴파일한 나머지 계산과 계수 콜백을 27개 전체·확대·절단 셀에서 연결하고, 정확한 유리수 다항식 평가와 독립 1024비트 `sqrt`·나눗셈·`erfc` 구간으로 459개 잔차 포함 관계를 확인했다. 이는 분석적 균일 상한을 보완하는 검사이며 전 입력 증명이 아니다. [Lean 정리 3개](../../formal/Economization.lean)는 Chebyshev 절댓값 상한, 항 제거의 오차 상한, 계수 변환 오차 합을 커널로 확인했다. `sorry`나 새 전역 공리는 없다. 기존 65개·행 캐시 7개 정리는 수정하지 않았다.

다음은 한 스레드, 초기 `t=25`, 같은 입력 구간을 순서 교대로 다섯 번씩 측정한 중앙값이다. 다른 검색 작업은 계속 실행 중이었다. 모든 시도는 완료됐고 비교한 후보 집합이 일치했다.

| 시작 입력 크기 | 입력 개수 | 기존 project2 | 새 빌드 | 시간 감소 | LLL 호출 수 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 23.5 | `2^33` | 3.359초 | 2.265초 | 32.6% | 167 → 133 |
| 31.25 | `2^33` | 4.234초 | 3.516초 | 17.0% | 186 → 167 |
| 32.5 | `2^32` | 3.172초 | 2.609초 | 17.7% | 187 → 169 |

기존 가운데 검색의 project1 lazy 빌드 대비 시간 감소는 앞의 두 점에서 각각 28.2%, 16.0%였다. [e=5 원시 측정 30회](../../results/2026-11-11/search-schedule-pilots/1794364886149508000/results.json), [e=6 원시 측정 10회](../../results/2026-11-11/search-schedule-pilots/1794365086582862900/results.json)를 보존한다. 이 결과는 전역 속도 보장이 아니며, 타이밍 측정 입력은 인증 범위에 추가하지 않는다. 오차 상한의 약 512배 개선은 실행 시간 512배 개선을 뜻하지 않는다.

세 검색은 새 빌드로 숨김 백그라운드에서 재개했다. 이전 완료 기록은 삭제하거나 다시 계산하지 않았고, 전환할 때 미완료였던 조각만 복구 기록을 남겨 재시도 대상으로 돌렸다. 주·꼬리·가운데 검색의 네이티브 스레드 수는 각각 4·4·2다. [전환·복구 기록](../../results/2026-11-11/controllers/), [동일 빌드 배치 검사](../../results/2026-11-11/economized-build-deployment.json), [독립 감사](../../results/2026-11-11/normal-certifying-economized.json)를 보존한다.

새 빌드의 완료 조각을 인정하려면 수치 검사·Lean·LaTeX/PDF의 해시와 추가 포함 오차 모델이 함께 유효해야 한다. 감사와 최종 생성기가 이를 검사한다. 최종 생성기는 120개 영역의 완전성, 후보 각각의 반올림값 인증, 고정 256비트 경로 검사를 모두 통과해야 전 입력용 헤더를 만든다. 새 이론 PDF도 그때 동결한다. **현재 전 입력 성공은 아직 미완료이며, C++·MPFR·컴파일러 전체를 Lean으로 검증했다는 주장은 하지 않는다.**

```powershell
# 새 빌드 폴더가 없는 상태에서 생성한다. 실행 중인 빌드는 덮어쓰지 않는다.
python scripts/build_bacsel_cached.py --economized
python scripts/check_economized_search.py --build-dir build/bacsel-economized-cached-d9 --report results/2026-11-11/economized-cached-search-validation.json
python scripts/check_economization_lean.py
python scripts/build_economized_search_proof.py
python scripts/normal_campaign_status.py
```

## 2026-11-10 추가: 행 복원과 마지막 입력의 완료 상태

행렬 전체를 미리 복원하던 대신 실제 norm 검사에 읽는 행만 복원하는 변형을 검증했다. 각 행은 여전히 원래 행렬 `B`와 정수 변환 `U`의 **전체 열에 대한 `U*B` 행**이며, 후보 제외에 사용하기 직전에 모든 열을 독립적으로 재검사한다. 캐시를 매 격자 계산마다 초기화하고 스레드별로 분리한다. FLINT의 한 행 window에 대한 정확한 행렬 곱을 사용하며, 기존의 full-row norm 기준을 유지한다. [수학적 증명 PDF](../../docs/NORMAL_SEARCH_REFINEMENTS.pdf) · [LaTeX](../../docs/NORMAL_SEARCH_REFINEMENTS.tex), [구현](selected_lll_lazy_window.cpp), [별도 Lean 증명](../../formal/LazyRows.lean)을 보존한다.

새로 확대한 다중 스레드 검사에서 기존 검색기의 잘못된 실패 반환도 재현했다. `n=nn=12`, `m=6`, `[2048,4096)`, `d=9`, `alpha=4`, `t=3`, 네 스레드의 생존함수 검색은 마지막 잔여 구간 `[3426,3427)`을 점별 검사하고도 음수 상태를 반환했다. 기존 eager 빌드에서도 같은 현상이 나타났다. `doit`의 전체 입력 루프를 정상적으로 끝낸 경우에만 완료 위치와 양수 완료 상태를 기록하도록 수정했다. 조기 미완료 경로와 실제 오류는 기존처럼 완료로 인정하지 않는다. 이 수정은 기존 완료 증거의 타당성을 바꾸지 않는다.

수정한 두 변형은 위 2,048개 입력을 직접 검사한 후보 58개를 모두 복원했다. [재현 기록](../../results/2026-11-10/completed-point-return/validation.json)을 남겼다. 새 lazy 빌드는 기존 14개 전수 비교·변조 거부 검사에 더해 캐시 상태, 1·2·4개 스레드, 마지막 입력 처리를 다루는 21개 추가 검사를 통과했다. [35개 검사 기록](../../results/2026-11-10/lazy-search-validation.json)이 있다. 초기 실패 변형과 그 로그도 삭제하거나 완료로 바꾸지 않았다.

`LazyRows.lean`에서는 캐시 불변식, 행 복원과 정수·실수 다항식 평가의 관계, 정수 나눗셈 성질과 zero 판정 등 보조정리 7개를 따로 검사했다. [Lean 커널 검사·공리 감사](../../results/2026-11-10/lazy-row-lean.json)는 모두 통과했고 `sorry`나 새 전역 공리는 없다. 기존 65개 정리의 소스는 수정하지 않았다. **C++ 메모리·제어 흐름 전체, FLINT 바이너리와 전 입력 성공을 새로 기계 검증했다는 주장은 아니다.**

아래는 완료 상태 수정을 양쪽에 적용한 뒤, 기존 eager 복원과 FLINT window를 쓰는 lazy 복원을 같은 순서 교대 방식으로 비교한 중앙값이다. 입력 조각은 `2^35`개, 스레드는 2개, 세 번씩 측정했다. 세 번 모두의 후보 목록이 일치했다.

| 입력 크기 시작값 | eager 복원 | lazy 복원 | 시간 감소 |
| --- | ---: | ---: | ---: |
| 약 18.39 | 3.656초 | 3.375초 | 7.7% |
| 24 | 5.781초 | 5.343초 | 7.6% |
| 31.25 | 7.719초 | 7.344초 | 4.9% |

이는 다른 검색들이 돌아가는 동안 측정한 로컬 결과이며 전 구간 성능 보장이 아니다. [18회 원시 측정](../../results/2026-11-10/search-schedule-pilots/1794246535425011100/results.json)은 인증 범위에 포함하지 않는다. 스칼라 연산으로 한 행씩 복원한 초기 변형은 일관된 개선이 없어 채택하지 않았다.

가운데 검색은 `bacsel-selected-raw-0_999-safe-project1-lazy-window-complete` 빌드와 독립 체크포인트로 전환했다. 이전 체크포인트의 완료 조각은 모두 보존했고 중단된 미완료 시도는 [복구 원본](../../results/2026-11-10/controllers/interrupted-p1-before-refinement.json)을 저장한 뒤 재시도 대상으로 남겼다. 새 실행에서도 `m=180`, 작업 정밀도 384비트, norm·정수 결합·전체 로그 감사 조건은 유지한다. **전 입력 수치 반환 성공 보장은 아직 미완료다.**

새 빌드에서 완료한 12개 조각을 포함한 [독립 감사](../../results/2026-11-10/normal-certifying-refined.json)는 117/120개 구간, 활성 입력 약 99.04%를 덮는다. 주 검색과 꼬리 검색도 같은 바이너리·체크포인트를 유지하면서 1,800초 배치로 재개했다. 각 배치와 최종 판정의 전체 감사를 유지하며 반복 비용만 줄인다. [재시작·복구 기록](../../results/2026-11-10/controllers/)과 [이번 단계의 결과·해시](../../results/2026-11-10/research-update-refinements.json)를 보존한다. 미완료 구간이 있으므로 완료 요구 감사는 예상대로 거부됐고 전 입력용 헤더는 생성하지 않았다.

## 2026-11-10 검색 비용과 작업 배정 개선

세 검색의 실제 PID를 대조하여 계속 실행 중임을 확인했다. [독립 감사 스냅샷](../../results/2026-11-10/normal-certifying-tuned.json)은 새 빌드의 완료 조각도 포함하여 117/120개 구간, 활성 입력 약 99.03%를 덮는다. 미완료 영역은 음수 입력 크기의 `[8,16)`, `[16,32)`, `[32,40)`에 속하는 세 구간의 일부이며, **전 입력에서 수치 반환에 성공한다는 보장은 아직 완료되지 않았다.** 아래 속도 실험은 이 완료 범위에 추가하지 않는다.

기존 열 투영의 크기를 줄인 별도 빌드 `bacsel-selected-raw-0_999-safe-project1`을 만들었다. 선택한 열로 변환 행렬 `U`를 구한 뒤 원래 전체 행렬 `A`에 대해 `U*A`를 복원한다. 후보 제외에 실제 사용하는 행은 전체 열에 걸친 정확한 정수 선형결합 검사와 원래의 norm 검사를 모두 통과해야 한다. 따라서 생략한 열에서의 조건을 가정하지 않으며, 투영의 품질은 속도와 성공률에만 영향을 준다. 기존의 `checked_integer_combination_zero`, `slz_short_polynomial_zero` 보조정리와 같은 수학적 원리를 사용한다. 이 변경이 C++ 전체에 대한 새로운 Lean 검증을 뜻하지는 않는다.

새 빌드는 [전수 비교·변조 거부 14개 검사](../../results/2026-11-10/projection1-search-validation.json)를 통과했다. 세 빌드를 동일한 세 입력 구간에서 각각 세 번씩, 실행 순서를 번갈아 비교했다. `2^35`개 입력 조각, 2개 스레드, 기존 `m=180`, 384비트 작업 정밀도를 사용했다.

| 입력 크기 시작값 | 기존 빌드 중앙값 | 새 빌드 중앙값 | 시간 감소 |
| --- | ---: | ---: | ---: |
| 약 18.39 | 2.641초 | 2.391초 | 9.5% |
| 24 | 5.343초 | 4.937초 | 7.6% |
| 31.25 | 6.109초 | 6.156초 | -0.8% |

27회 모두 완료했고 완료한 설정 사이의 후보 목록은 일치했다. 이는 다른 검색들이 실행되는 동안 측정한 로컬 속도이며 전 구간의 성능 보장은 아니다. LLL의 delta를 낮춘 변형도 검사했으나 채택하지 않았다. 더 넓은 어려운 입력 집합 `H_60`을 찾는 큰 조각 시험은 6회 모두 각 12초 안에 끝나지 않아 채택하지 않았다. [실험 요약과 해시](../../results/2026-11-10/search-tuning.json), [27회 원시 기록](../../results/2026-11-10/search-schedule-pilots/1794243320231897200/results.json)을 보존한다.

가운데 검색은 배치를 300초에서 1,800초로 늘려 전체 로그를 반복 감사하는 빈도를 줄인다. 각 배치의 시작·끝과 최종 완료 판정에서는 전체 입력 트리·로그 감사를 유지한다. 입력 순서는 각 binade의 정수 중점부터 위쪽을 먼저 검색하고, 이후 아래쪽을 역순으로 검색한다. 양 끝에서 진행하는 다른 검색과 중복을 줄이기 위한 순서 변경이며 어느 입력도 생략하지 않는다. 이 순서, 저장·복구, 수치 비교, 잘못된 완료 거부를 포함한 [15개 검사](../../results/2026-11-03/normal-chunk-validation.json)가 통과했다. 변경 전 소스와 검증 기록은 [별도 보관](../../results/2026-11-10/before-center-scheduling/manifest.json)했다.

```powershell
python scripts/run_normal_full_campaign.py --lane middle --build-dir build/bacsel-selected-raw-0_999-safe-project1 --threads 2 --batch-seconds 1800
python scripts/normal_campaign_status.py
```

기존 실행이 정상적으로 배치를 저장하고 멈춘 뒤, `scripts/start_normal_middle_tuned.ps1`으로 동일한 명령을 숨김 백그라운드에서 시작할 수 있다. 기존 실행의 모든 완료 증거는 원래 체크포인트에 남긴다. 새 빌드는 별도 체크포인트에서 이미 인증된 범위를 제외하여 이어간다. 최종 생성기는 여전히 120/120개 구간과 개별 후보·고정 정밀도 인증을 모두 요구한다.

## 2026-11-09 재개

완료 로그 40,698개를 다시 해시 검사했고 손상은 없었다. 이와 별도로 `0xC0000142` Windows 초기화 실패 2개를 재시도 대기열로 되돌렸다. 원래 실패 기록과 빈 출력 파일은 보존했다. 복구 도구는 해당 종료 코드, 빈 로그와 해시, 실행 파일 해시가 일치하는 경우에만 이 재시도를 허용하며 다른 오류는 자동으로 처리하지 않는다. [복구 기록](../../results/2026-11-09/reboot-recovery/summary.json), [복구 보호 조건 검사](../../results/2026-11-09/startup-recovery-validation.json)를 남겼다.

주 실행은 기존 열 투영 빌드를 유지한다. 보조 실행은 동일한 매니페스트·바이너리를 가진 별도 디렉터리의 복사본을 사용해, 독립된 잠금과 체크포인트로 실행한다. [동일 빌드 확인](../../results/2026-11-09/tail-worker-build.json)을 보존했고 실행 중인 바이너리를 재빌드하지 않았다. 초기 격자 크기는 보통 음수 `e=4`에서 `t=27`, 음수 `e=6`에서 조각 전체가 `|x|<=37.5`이면 `t=25`, 그 밖이면 기존 `t=29`다. 실제 포함 관계·norm 검사는 동일하며, [속도 시험](../../results/2026-11-09/tail-schedule-pilots/results.json)은 인증 범위에 넣지 않는다.

```powershell
python scripts/run_normal_full_campaign.py --threads 4
python scripts/run_normal_full_campaign.py --lane tails --build-dir build/bacsel-selected-raw-0_999-safe-project2-tails --threads 4
python scripts/run_normal_full_campaign.py --lane middle --threads 2
```

`middle` 실행은 지수 `e=5`를 우선 처리하며 2개 스레드를 사용한다. 역시 [동일한 검토된 빌드의 복사본](../../results/2026-11-09/middle-worker-build.json)과 별도 체크포인트·잠금을 사용하므로 기존 두 검색에 간섭하지 않는다. 보조 실행들은 최종 인증서를 생성하지 않으며 주 실행이 완전한 감사를 통과한 뒤에만 그 작업을 담당한다.

이후 실제 프로세스가 끝나도 예전 상태 파일에 `searching`이 남는 사례를 확인하여, 각 상태에 제어 프로세스 PID와 시작 시각을 기록하도록 수정했다. 세 제어 프로세스는 숨김 백그라운드로 실행하며 [시작 기록](../../results/2026-11-09/controllers/)을 보존한다. `python scripts/normal_campaign_status.py`는 실제 PID·시작 시각·실행 인자를 대조해 오래된 상태와 PID 재사용을 구별한다. `--stop-file`을 지정한 실행은 해당 파일이 생기면 현재 배치를 보존한 뒤 종료한다.

[세 실행을 합친 독립 감사](../../results/2026-11-09/normal-certifying-three-lanes.json)는 117/120개 구간, 활성 입력의 약 98.34%이며, 전 입력 성공 보장은 미완료다. 새 중앙 binary64/FMA 경로는 런타임 성능 개선을 위한 별도 연구이며 이 오프라인 검색의 증명 조건을 바꾸지 않는다.

## 2026-11-03의 인증용 실행

현재 [실행 상태](../../results/2026-11-03/normal-full-campaign.json)는 별도 파일에 갱신된다. **전 입력 보장은 아직 미완료다.** 11월 2일의 아래 숫자는 당시 기록이며, 현재 판단에는 [안전 카운터 빌드의 인증용 합집합](../../results/2026-11-03/normal-certifying-coverage.json)을 사용한다. [기존 결과까지 합친 실행 기록](../../results/2026-11-03/normal-combined-coverage.json)은 재활용 가능한 실험 자료로 보존한다.

```powershell
# 현재 버전의 무제한 전체 실행. 완료 조각은 재실행 시 건너뛴다.
python scripts/run_normal_full_campaign.py --threads 4

# 별도 터미널에서: 큰 입력 쪽부터 진행하는 보조 실행.
python scripts/run_normal_full_campaign.py --lane tails --threads 4

# 인증에 사용하는 완료 범위와 현재 미완료 범위를 다시 감사한다.
python scripts/audit_normal_combined.py --certifying

# 전 범위가 미완료이면 종료 코드 2로 거부하고 생산용 헤더를 만들지 않는다.
python scripts/finalize_normal_totality.py
```

실행 관리기는 모든 인증용 구간이 완료된 뒤에 후보 입력을 개별 인증하고, 고정 256비트 경로의 헤더 생성과 컴파일 검사를 수행한다. 성공 주장은 문서의 IEEEㆍMPFRㆍ정수 연산 및 소스 모델 계약을 명시하며, C++ 전체나 바이너리의 기계 검증으로 표시하지 않는다. 유한 시간 안에 끝난다는 검색 시간 추정을 약속하지 않는다. 예산을 제한해서 실행하려면 `--max-seconds`를 명시한다.

주 실행은 작은 지수와 작은 입력부터, 보조 실행은 큰 지수와 큰 입력부터 진행한다. 서로 다른 두 검토된 빌드와 체크포인트를 사용하고, 완료 범위의 합집합을 공유한다. 두 실행 모두 시간 제한 없이 이어가지만 최종 인증서 생성은 주 실행만 담당한다. 완료하면 개별 후보 인증·컴파일 검사·폰트 포함 검사를 통과한 `docs/NORMAL_TOTALITY_COMPLETE.tex` 및 PDF와 `src/normal_total_certificate.hpp`를 함께 생성한다. 현재는 이 최종 파일들을 생성할 조건이 충족되지 않았다. 중복 실행은 각 실행의 잠금으로 거부한다.

새 LLL 어댑터는 실제로 사용할 짧은 행마다 원래 기저의 정수 선형결합인지 정확히 검사한다. 기저 전체의 unimodularity나 LLL 품질은 이 후보 포함 관계의 전제가 아니다. SLZ의 정수 항등식과 다항식 norm 상계까지 포함한 전체 Lean 정리 65개가 검사됐다. 좋은 행을 얻지 못하면 셀을 줄인다. 실제 행 변조를 거부하는 테스트와 알려진 어려운 입력ㆍsubnormal 주변의 전수 비교 등 14개 검사를 통과했다. 초기 높은 차수 15ㆍ31ㆍ63ㆍ95의 추가 실험은 각 15초 예산 안에 끝나지 않아 인증 범위에 포함하지 않았다.

현재 전체 실행의 기본 빌드는 `bacsel-selected-raw-0_999-safe-project2`다. 일부 열을 선택하여 정수 변환 행렬을 구한 뒤 전체 원래 기저의 선형결합으로 행을 복원한다. norm과 정수 결합 검사는 원래의 모든 열에 적용한다. 이 빌드도 별도의 14개 전수 비교·변조 거부 검사를 통과했다. 제외한 열의 변조도 거부했다. [동일 구간 속도 비교](../../results/2026-11-03/projection-pilots/results.json)와 [차수·격자 설정 비교](../../results/2026-11-03/parameter-pilots/results.json)는 탐색용 실험이며 전역 완료 증거로 세지 않는다. 실제 검색은 소스 해시가 고정된 SQLite 조각 기록만 집계한다.

완료 조각이 쌓일 때마다 전체 로그를 반복해서 읽는 비용을 줄였다. `progress.json`은 실행 중인 집계이며 인증서가 아니다. 각 배치는 끝날 때 입력 구간 트리와 완료 로그 전체를 감사하고 집계와 대조한다. 실제 완료 조각의 진행 집계와 독립 전체 감사가 일치하는지도 [확인했다](../../results/2026-11-03/normal-progress-validation.json). 이 검사의 두 스냅샷은 내용 해시와 함께 별도로 보존한다. 현재 실행 관리기는 구간의 크기도 조정하여 같은 큰 조각을 시간 초과로 반복 취소하는 비용을 줄인다. 시간 초과는 더 작은 조각으로 재시도하지만 실제 프로그램 오류나 완료 표식 누락은 실패로 전파한다.

추가로 SQLite의 최신 시도 조회와 대기 조각 선택에 인덱스를 추가했다. [같은 258개 조회의 비교](../../results/2026-11-03/sqlite-index-pilot.json)에서 반환된 기록은 모두 같았고, 조회 시간은 약 2.42초에서 0.0034초로 줄었다. 전체 검색의 속도 보장으로 해석하지 않는다. 인덱스는 검색 결과와 후보 판정을 바꾸지 않는다.

음수 입력의 크기가 38.25에 가까워지는 subnormal 출력 구간에서는 초기 `t=21`에서 최고차 정수 계수가 0이 되어 점별 검사로 내려가는 병목을 확인했다. 같은 구간을 `t=29`로 시작하면 기존 norm 검사를 그대로 적용하면서 다항식 검색으로 완료된다. [동일 구간 시험](../../results/2026-11-03/subnormal-search-pilots/results.json)에서 전자는 12초에 시간 초과, 후자는 약 0.25초에 완료됐다. 실제 실행에도 이 설정을 반영했다. 정·역순 대기열 선택까지 포함한 저장·복구·실패 거부 검사는 14개가 통과했다.

격자에 넣는 다항식의 수를 늘린 변형도 [별도로 비교](../../results/2026-11-03/horizontal-shift-pilots/results.json)했지만, 비교한 입력에서 속도 개선이 없어 인증용 빌드로 채택하지 않았다. 이런 비교 실험은 전역 완료 범위에 포함하지 않는다.

Windows에서 32비트인 `long` 카운터를 그대로 최종 증명의 근거로 삼지 않도록, 안전 빌드는 관련 카운터를 `long long`으로 바꾸고 출력·변환을 맞추었으며 `-fwrapv`를 명시했다. 인증용 감사는 검토한 빌드의 해시와 최대 `2^48`개 입력 조각, 선택한 차수ㆍ정밀도 범위를 함께 검사한다. 기존 결과를 삭제하지 않고 새 집합을 따로 계산한다. 외부에서 완료했다고 지정하여 대기열에서 뺀 구간은 새 증명 근거로 세지 않는다.

```powershell
python scripts/build_bacsel_selected.py --raw --counter64
python scripts/check_selected_search.py
python scripts/build_bacsel_selected.py --raw --counter64 --project-factor 2
python scripts/check_selected_search.py --build-dir build/bacsel-selected-raw-0_999-safe-project2 --report results/2026-11-03/projection-search-validation.json
python scripts/check_normal_chunks.py
python scripts/check_normal_progress.py
python scripts/check_lean_proof.py --results-dir results/2026-11-03
python scripts/certify_normal_points.py
python scripts/finalize_normal_totality.py --smoke-test
python scripts/build_totality_proof.py
```

빌드의 바이너리 해시는 고정되어 있으므로, 이미 진행 중인 실행 도중 재빌드하지 않는다. 새로 빌드한 경우에는 소스ㆍ명령과 해시를 검토한 뒤 인증용 허용 목록을 갱신해야 하며, 기존 결과를 같은 빌드인 것처럼 합치지 않는다. 검증 결과와 수학적 범위는 [증명 PDF](../../docs/NORMAL_TOTALITY_CERTIFICATE.pdf)에 있다.

2026-11-02 현재 **전 입력 correctly rounded normal CDF는 미완성**이다. 이 폴더는 그 완성에 필요한 어려운 입력 목록을 만들기 위한 독립 연구 도구이며, 런타임 CDF 라이브러리가 아니다.

수학적 목표와 구간 폭 정리는 [LaTeX](../../docs/NORMAL_TOTALITY_CERTIFICATE.tex) · [PDF](../../docs/NORMAL_TOTALITY_CERTIFICATE.pdf)에 있다. `p=256` MPFR 포함 구간의 폭은 모든 활성 입력에서 국소 binary64 간격의 `2^-188`배보다 작다. 참값이 반올림 중점에서 `2^-60` 간격보다 가까운 모든 입력을 찾아 개별 인증하면, 나머지 입력은 고정 정밀도 한 번으로 반드시 판정할 수 있다. **현재 그 완전한 목록은 없다.**

## 현재 검색

전체 비트 패턴을 중심·꼬리·NaN·활성 구간으로 정확히 나누었다. 활성 구간은 양수 59개, 음수 61개이며 총 `533,113,605,889,982,462`개 입력이다. 음수는 양수 크기 `u=-x`를 이용해 생존함수 `Q(u)=Phi(-u)`로 검색한다. `M*2^(e-53)`의 정수 입력 격자를 사용한다.

동일한 빌드 `597d149e0a9c`에서 양쪽 부호의 `e=-54..-11`, 총 88개 구간을 완료했다. 그 로그는 `396,316,767,208,603,646`개 입력을 포괄하며 후보는 0개였다. 추가 꼬리 인증서를 합치면 89/120개 입력 구간이 완전히 덮인다. **중앙을 포함한 31개 구간은 부분 완료 또는 미완료다.** 완료 상태는 로그의 `Done`, 종료 코드, SHA-256으로 확인한다. 이것은 검색 프로그램의 실행 완료 기록이며, 검색 내부 알고리즘 전체의 기계 검증을 뜻하지 않는다.

- [입력 목록과 완료 로그](../../results/2026-11-02/normal-domain-search/597d149e0a9c/coverage.json)
- [비트 범위·해시 감사 결과](../../results/2026-11-02/normal-domain-search/597d149e0a9c/coverage-audit.json)
- [작은 전수 검사와 비교한 결과](../../results/2026-11-02/bacsel-validation/adapter-checks.json)
- [균일 구간 폭 회귀 검사](../../results/2026-11-02/normal-width-regression.json)
- [검색 조각과 직접 인증 구간의 합집합 감사](../../results/2026-11-02/normal-combined-coverage.json)
- [상수 꼬리 구간 인증](../../results/2026-11-02/normal-tail-validation.json)
- [조각 저장·복구·변조 거부 검사](../../results/2026-11-02/normal-chunk-validation.json)

```powershell
# 현재 로컬 빌드의 완료 구간을 건너뛰고, 지정 범위에서 검색한다.
python scripts/run_normal_domain_search.py --max-e-in -12 --timeout 300

# 입력 배정·완료 로그·소스 해시를 확인한다.
python scripts/audit_normal_domain_coverage.py

# 현재 상태에서는 종료 코드 2로 거부되어야 한다.
python scripts/audit_normal_domain_coverage.py --require-complete

# 작은 전수 검색과 비교하고, 구간 포함 및 폭을 검사한다.
python scripts/check_bacsel_normal.py
python scripts/check_normal_width.py

python scripts/build_totality_proof.py
```

## 재개 가능한 조각 검색

```powershell
# 검색 조각은 SQLite 트랜잭션으로 저장한다. 30분의 유한 작업 예산.
python scripts/normal_chunk_search.py --seconds 1800 --max-chunks 10000 --timeout 15 --threads 2 --skip-job positive-e+4
python scripts/normal_chunk_search.py --audit
python scripts/check_normal_chunks.py

# 기본 검색·조각 검색·직접 인증서의 비트 구간 합집합을 검사한다.
python scripts/audit_normal_combined.py
# 독립 MPFR 끝점 계산도 전부 다시 실행한다면 다음 옵션을 추가한다.
python scripts/audit_normal_combined.py --replay-tail-endpoints
```

새 조각 검색은 `m=180`, 오프라인 정밀도 384비트를 사용한다. `H_180`은 `H_60`의 부분집합이므로 기존 `m=60` 결과를 재사용할 수 있다. 실제 반환 구간은 256비트여도 폭이 `2^-188` 간격보다 작아, `H_180` 밖에서 판정이 보장된다. 입력 목록의 부분집합 관계를 바꾸는 것이며 정확도 계약을 완화하는 것은 아니다.

시간 초과 조각은 완료에 포함하지 않고 이분한다. 재개하면 완료한 조각을 건너뛴다. 중단된 자식이 종료되었음을 확인한 경우에만 그 조각을 다시 시도한다. 살아 있는 자식 프로세스는 임의로 종료하거나 덮어쓰지 않는다. 프로세스 실행과 PID 기록 사이에 중단되어 PID를 알 수 없으면 안전하게 자동 복구할 근거가 없어 명시적인 점검이 필요하다. 이전 `e=-10` 전체 구간 검색도 별도 프로세스로 진행할 수 있으며, 완료하면 조각 검색이 그 더 큰 완료 범위를 받아들인다. 합집합 감사는 서로 겹치는 결과를 중복 계산하지 않는다.

`--skip-job positive-e+4`는 오른쪽 꼬리 인증서가 이미 덮는 작업을 제외한다. 이 옵션 자체가 그 구간을 검색 완료로 표시하지는 않는다. 직접 인증서는 별도의 합집합 감사에서 확인한다.

## 상수 꼬리의 정확한 반올림 구현

`x>=7.5`와 `x<=-38.25`인 모든 표준정규 입력은 [생성된 런타임 표](../../src/normal_tail_table.hpp)로 처리할 수 있다. 양쪽 무한대를 포함하며 NaN은 적용 대상에서 제외한다.

```cpp
#include "normal_tail_table.hpp"
double value;
if (monotone_cdf::normal_tail_certified(x, value)) {
    // value == RN64(Phi(x)) on the entire certified tail domain.
} else {
    // The central input needs another implementation.
}
```

기존 검사 평가기까지 연결한 공개 진입점은 [normal_checked_with_tails.hpp](../../src/normal_checked_with_tails.hpp)의 `normal_round_checked_with_tails(x, options)`다. 꼬리에서는 표를 사용하고, 중앙에서는 기존 `normal_round_checked`를 호출한다. **중앙의 정밀도 예산 예외는 계속 가능하다.** `python scripts/check_normal_tail_integration.py`로 기존 평가기와의 값 일치, 꼬리의 MPFR 호출 생략, 잘못된 옵션과 NaN 처리 등 17개 통합 검사를 재현한다.

입력 구간의 양 끝에서 정확히 반올림한 결과가 같으면 CDF와 반올림의 단조성으로 그 사이의 모든 입력이 인증된다. 4,498개의 상수 구간과 8,996개 끝점을 보존했다. 유한 구간 `[7.5,9)`, 음수 크기 `[38.25,40)`에서 직접 인증한 입력 비트 패턴은 `1,372,190,511,464,448`개다. 마지막 오른쪽 값 1과 왼쪽 값 0은 CDF의 `[0,1]` 범위와 단조성으로 양쪽 무한대까지 확장한다.

끝점의 정확한 dyadic 포함 구간은 유리수 연산으로 ties-to-even 반올림 셀 안에 있는지 검사한다. 별도 512비트 `sqrt`·나눗셈 기반 공식으로 모든 끝점의 포함 관계도 재검사했다. 런타임은 비트 패턴을 이분 탐색하며 MPFR·CORE-MATH·FLINT를 호출하지 않는다. 경계·이웃·무한대·NaN 9,011개 검사도 통과했다. **중앙 구간의 전 입력 수치 반환 보장은 아직 없다.**

```powershell
python scripts/certify_normal_tails.py
python scripts/check_normal_tail_runtime.py
```

원래 BaCSeL 도구와 분리된 수치 데이터 및 짧은 C++ 조회 함수만 런타임 헤더에 들어간다. 오프라인 생성·검증 소스는 `normal.h`를 사용하는 GPL 연구 도구이며 런타임에 링크하지 않는다.

빌드와 검색 소스는 해시로 묶는다. 진행 중인 검색 도중에 재빌드하거나 소스를 바꾸지 않는다. 새 빌드는 새 fingerprint의 기록으로 취급한다. 재빌드 시 현재 폴더의 테스트 등 부가 파일도 manifest에 포함될 수 있어, 수치 커널이 같아도 fingerprint는 바뀔 수 있다. 다른 빌드의 완료 구간을 근거 없이 합치지 않는다. 최초 실행 때의 개별 바이너리 해시는 기록되지 않았으며, `current-binaries.json`은 캠페인 이후 현재 파일을 감사한 해시다.

## 어댑터의 내용

`normal.h`는 MPFR 방향 반올림으로 CDF·계수·미분의 포함 구간을 계산한다. Taylor 계수 자체의 계산 오차도 합산한다. 정수 계수 변환에는 GMP의 정확한 곱과 몫·나머지를 사용한다. Subnormal 출력 격자는 `2^-1074`로 고정한다. 최종 후보 판정은 반올림 오차 여유를 포함한다.

`flint_wrapper.cpp`는 FPLLL 대신 FLINT의 LLL을 사용하며, 출력마다 정수 행렬 변환과 행렬식 `±1`을 정확히 검사한다. Windows LLP64의 32비트 `long`을 고려해 Hensel의 작은 모듈러 단계를 수정했다. LLL이 충분히 짧은 기저를 만들지 못하면 원래 검색기가 더 작은 구간으로 나눈다. 이 사실과 기저 불변식만으로 SLZ·Hensel의 후보 완전성이 모두 증명되는 것은 아니다.

`test_adapter.cpp`는 2048비트 중심형 `erf` 공식과 비교하며, `test_width.cpp`는 직접 `erfc` 경로의 포함 관계·균일 구간 폭을 같은 독립 공식과 대조한다. 별도의 작은 전수 검색은 차수 1·2·3과 D3A2 검색의 후보 집합이 직접 검사와 같음을 확인한다. 이 회귀 검사는 전 입력 증명을 대체하지 않는다.

추가 D3A2·APPROX·고차 실험은 별도 실행 파일과 로그를 사용했다. 현재 86개 완료 구간에 그 실험을 합치지 않았다. 중앙 구간의 `2^40`개 입력 pilot은 차수 5에서 약 8초였고, 차수 7·9·11에서는 각각 12초 예산 안에 끝나지 않았다. 소구간 성능을 전체 범위 완료나 전체 시간의 엄밀한 추정으로 제시하지 않는다.

## 원본과 빌드 의존성

원본: [BaCSeL 4.0](https://gitlab.inria.fr/zimmerma/bacsel), commit `e372414bc6af4a2911e07abe03de9854f32561fd`. 연구 원본은 `build/bacsel-study`, 수정해 빌드한 원본은 `build/bacsel-normal`에 있다. 원본의 README에 SLZ/ANTS/ARITH 논문이 정리되어 있다. [CORE-MATH의 어려운 입력 안내](https://core-math.gitlabpages.inria.fr/worst.html)에 있는 `erfc` 목록은 dyadic `erfc` 입력을 대상으로 하므로, 정규 CDF의 `-x/sqrt(2)`에 대한 완전한 목록으로 그대로 사용할 수 없다.

기존 MinGW-w64 GCC 14.2.0, MPFR 4.2.1, GMP를 사용했다. FLINT와 DLL 의존성은 공식 MSYS2 저장소에서 내려받아 `build/bacsel-deps`에만 풀었다. 시스템 패키지 설치나 WSL 설치는 하지 않았다.

| 공식 MSYS2 패키지 | SHA-256 |
| --- | --- |
| [FLINT 3.1.3-2](https://repo.msys2.org/mingw/mingw64/mingw-w64-x86_64-flint-3.1.3-2-any.pkg.tar.zst) | `8628dc595d66323622e0a2292b3f8216b0267ea9e4ebdf5b5d1b92e80c505bed` |
| [OpenBLAS 0.3.29-1](https://repo.msys2.org/mingw/mingw64/mingw-w64-x86_64-openblas-0.3.29-1-any.pkg.tar.zst) | `e0c22584647202589901dd08715b814fe9529830848742fe19682dd34cabf245` |
| [GCC libgfortran 14.2.0-2](https://repo.msys2.org/mingw/mingw64/mingw-w64-x86_64-gcc-libgfortran-14.2.0-2-any.pkg.tar.zst) | `5ecaacaf20d3f86276791e0f8399e901f913ef0a9dea016f14108cfe20b059ce` |

첫 빌드는 `python scripts/build_bacsel_normal.py`로 한다. 필요할 때 별도로 `build_bacsel_normal_d3.py`, `build_bacsel_normal_fast.py [--generic]`를 사용한다. 후자는 성능 실험이며 완성 인증서가 아니다. DLL 경로와 `OPENBLAS_NUM_THREADS=1`은 실행 자식 프로세스에만 설정한다.

## 라이선스와 완료 조건

BaCSeL 수정·어댑터는 **GPL-2.0-or-later**이며 [COPYING](COPYING)을 동봉했다. BaCSeL은 GPL 도구이며, CORE-MATH의 MIT 라이선스와 구분한다. BaCSeL과 FLINT를 런타임 CDF 소스에 링크하지 않았다. 원본과 바이너리는 `build/`에 두며 배포한 것처럼 주장하지 않는다.

전 입력 구현을 완료로 인정하려면 다음이 모두 필요하다.

1. 모든 활성 구간에서 어려운 입력을 빠짐없이 찾는 검색의 완료.
2. 계수·Taylor 나머지·SLZ 정수 격자·Hensel·최종 판정에서 참 후보를 버리지 않는다는 감사 또는 검사 가능한 증명.
3. 발견한 후보 각각의 엄밀한 반올림 결과 인증. 정확한 tie를 가정으로 배제하지 않는다.
4. 완전한 후보 표와 고정 256비트 구간 경로의 런타임 연결 및 검증.

현재 `normal_round_checked`는 정밀도 예산에서 미확정이면 예외를 낸다. 예외를 제거하거나 큰 정밀도 상수를 선택하는 것만으로 위 조건을 충족하지 않는다.
