# 읽을 자료

제공된 링크와 공식 문서를 기준으로 정리했다. 링크 확인과 자료의 완독·소스 분석은 별개다.

추가로 찾은 논문, 제시된 알고리즘, 증명 범위와 프로젝트 적용 방향은 [관련 논문과 방법론](LITERATURE.md)에 정리했다. 우선 읽을 자료는 Ferguson–Brightman (1991), Chevillard (2012), Ziv/CORE-MATH, RLIBM이다.

| 자료 | 읽을 목적 | 확인 상태 |
| --- | --- | --- |
| [POSTECH PL 튜토리얼](https://github.com/postech-pl/lab-docs/blob/main/paper/all-tutorial.md) | 부동소수점 입문 및 학습 순서 | 이번 공개 접근에서는 404; 삭제 여부를 단정할 수 없으며 권한/경로 확인 필요 |
| *Elementary Functions*, §12.2 Monotonicity | 오차와 입력 간격을 연결한 단조성 조건 | 사용자 제공 서지 단서; 판본과 절 번호를 보유 자료에서 확인할 것 |
| [TOSEM, DOI 10.1145/3410875](https://doi.org/10.1145/3410875) | 실제 수학 함수의 glitch와 검증 방법 | ACM 본문 직접 접근은 403; 아래 저자 원고 참고 |
| [저자 원고: A Practical Approach to Verification of Floating-Point C/C++ Programs with math.h/cmath Functions](https://air.unipr.it/retrieve/e177fbc6-d9b4-50b0-e053-d805fe0adaee/main_full.pdf) | glitch 관련 개념과 논문의 검증 대상 파악 | 대학 저장소 원고 확인; 출판본과의 버전 차이에 유의 |
| [GSL Gaussian distribution](https://www.gnu.org/software/gsl/doc/html/randist.html#the-gaussian-distribution) | P/Q, 표준정규 API 확인 | 공식 문서 확인; 소스 구현 분석은 미수행 |
| [SciPy Normal.cdf](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.Normal.cdf.html) | 새 API의 계산 전략과 호출 계약 | 공식 문서 확인 |
| [SciPy special.ndtr](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.ndtr.html) | 표준정규 CDF 핵심 비교 대상 | 공식 문서 확인 |
| [GNU MPFR 매뉴얼](https://www.mpfr.org/mpfr-current/mpfr.html) | 정밀도, 방향 반올림, 기준값 인증 | 공식 문서 확인 |

TOSEM 원고는 기존 수학 함수 구현의 glitch를 고려한 프로그램 검증을 다룬다. 이 논문이 Gaussian CDF의 특정 버전에서 위반을 이미 발견했거나 이 프로젝트의 새 CDF를 증명했다고 해석하지 않는다.

`stable`이나 현재 문서 링크는 바뀔 수 있다. 재현 실험에 사용하는 버전은 따로 고정하고 소스 commit permalink를 [BASELINES.md](BASELINES.md)에 추가한다.
