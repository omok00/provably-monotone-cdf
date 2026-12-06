# 입력 변환·정규 CDF 반올림 실험

작업 시작일인 2026-10-14의 디렉토리다. 실제 기록 시간은 manifest를 따른다. 재현: `python scripts/run_rounding.py`.

- `shortcut-certificate.txt`: 0·1·1/2 반환 구간의 MPFR 부등식 검사.
- `selftest.json`, `selftest.txt`: 정확한 √2 나눗셈, 독립 공식으로 구한 CDF 기준, 반올림 중점, 부족한 정밀도에서의 거부 검사.
- `benchmark.json`, `benchmark.txt`: 단일 로컬 반복 호출 시간과 CORE-MATH로 판정한 입력 수.
- `cli-examples.json`: 경계와 실제 단순 조합 반례의 실행 결과.
- `manifest.json`: 환경, 소스·결과 해시와 증명 범위.

입력 변환은 정확한 정수 비교와 유한 검색의 수학적 증명이 있다. CDF는 **모든 반환값의 correct rounding**을 인증한다. 모든 입력에서 주어진 예산 안에 반환한다는 증명은 아직 없고, 미확정이면 예외로 종료한다. CORE-MATH와 MPFR의 계약, 최근접 짝수 반올림과 점진적 언더플로 환경을 가정한다. [상세 증명](../../docs/NORMAL_CORRECT_ROUNDING.md)
