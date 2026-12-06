# 2026-10-05 구현·인증 결과

재현: 저장소 루트에서 `python scripts/run_research.py`. 처음에는 표를 생성하고, 이후에는 저장된 표를 다시 검증한다. `--regenerate`로 재생성할 수 있다. 구현 선택은 [진행 기록](../../docs/IMPLEMENTATION_STATUS.md), 실제 평가 순서와 증명은 [증명 문서](../../docs/TABLE_PROOF.md)에 있다.

| 파일 | 의미 |
| --- | --- |
| `normal.certificate.json`, `gamma2.certificate.json`, `poisson4.certificate.json` | 모든 표 구간의 인증된 상대오차 상한과 오른쪽 포화 상한 |
| `kernel-certificate.json` | 정규 CORE-MATH 조합과 포아송 양수 누적의 오차 상한; 커널 계약 표시 |
| `selftest.json` | 약 262만 인접 쌍의 진단 검사와 MPFR 기준 대비 표본 오차 |
| `benchmark.json` | 2,000개 입력의 반복 호출 시간; 표 로딩·생성 비용 제외 |
| `naive-scan.txt` | 인증하지 않은 직접 실수 공식 후보의 단조성 역전 탐색 |
| `negative-certificate.txt` | 정렬은 유지했지만 첫 정규 끝점 값을 1단계 높인 표가 거부된 기록 |
| `runtime-smoke.json` | standalone 실행 파일의 특수값·영역 경계 검사 |
| `manifest.json` | 실제 MPFR 버전, CPU, 컴파일 옵션, seed, 소스·표·결과 해시와 런타임 DLL 의존성 |

`selftest.json`의 최대 오차는 **관측치**다. 모든 입력의 단조성은 구조적 논증, 상대오차는 모든 구간의 포함 구간 검사로 인증한다. 감마에는 별도 커널 후보를 구현하지 않았으므로 alternative 항목이 `null`이다. 포아송 baseline은 이미 정적 표 조회이며 매 호출 MPFR를 계산하는 함수가 아니다.

수치 상한은 MPFR에서 binary64 위 방향으로 변환한 값의 17자리 표현이다. 판정에는 MPFR 포함 구간을 사용한다. 표 파일은 큰 생성물이라 `build/tables`에 두고 Git에 포함하지 않는다. manifest의 표 해시는 현재 결과와 해당 생성물을 연결한다.

표의 상대오차 보장 영역은 정규 `x≥-10`, 감마(2,1) `x≥binary64(0.01)`, 포아송(4) `x≥0`이다. 정규 CORE-MATH 조합은 `x≥-37.5`까지 인증하며 올바른 반올림 erfc 계약을 가정한다. 모든 보장은 지정 IEEE 실행 환경과 MPFR 계약 아래의 수학적 인증이며 증명 보조기의 기계 검증은 아니다.
