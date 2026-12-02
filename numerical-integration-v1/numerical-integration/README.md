# 수치적분 알고리즘의 정확도 및 계산 효율 비교

사다리꼴법, 합성 심프슨 1/3법, 균일 표본 몬테카를로 적분을 C11로 구현한다. 1차원과 2차원에서 동일 문제에 대한 오차와 실행 시간을 비교한다. 본 버전은 구현 및 예비 측정 단계이며 최종 보고서가 아니다.

## 실행 방법

GitHub Codespaces 또는 Linux/WSL에서 C 컴파일러(GCC/Clang), GNU Make가 필요하다. 모든 명령은 이 저장소의 최상위 디렉터리에서 실행한다. Windows 네이티브 MinGW용 고해상도 타이머 분기를 제공하지만 본 버전은 Linux에서만 검증했다.

```sh
make test
make run
```

- `make test`: 적분 결과, 가중치 적용, 유효하지 않은 입력, 난수 재현성, 함수 평가 횟수 등 29개 검사.
- `make run`: 전체 132가지 조건을 실행하고 `results/benchmark.csv`에 기록한다(기존 CSV 덮어쓰기). 터미널에도 출력한다.
- 실행 기록을 저장하려면 `make run | tee results/run.log`를 실행한다.
- 측정 환경도 기록한다: `uname -a`, `cc --version`, `lscpu`(Linux), 컴파일 플래그.
- `make clean`은 빌드 파일만 삭제한다.
- Make 없이 빌드하려면 `cc -Iinclude -O2 -std=c11 -Wall -Wextra -Wpedantic src/*.c -lm -o benchmark`를 실행한 후 `./benchmark results/benchmark.csv`를 실행한다.

기본 컴파일 옵션은 `-O2 -std=c11 -Wall -Wextra -Wpedantic`이다. 세 방식에 동일하게 적용하며 `-ffast-math`를 사용하지 않는다. 표본이나 격자 전체를 저장하지 않는다.

## 실험 설계

| 함수 이름 | 1차원 | 2차원 | 정확한 적분값(1D / 2D) |
|---|---|---|---|
| exp | exp(x) | exp(x+y) | e-1 / (e-1)^2 |
| kink | abs(x-1/3) | abs(x-y) | 5/18 / 1/3 |

구간은 [0,1] 또는 [0,1]^2. 입력 데이터는 코드에서 직접 생성하므로 외부 데이터 파일이 필요 없다.

- baseline: exp만 사용. 1D 분할 수 및 MC 표본 수 = 10,100,1000,10000. 2D 격자 각 축 분할 수 = 10,20,50,100. 2D MC 표본 수 = 10,100,1000,10000. 총 24행. 동일한 행 순서가 동일 계산량을 뜻하지 않는다.
- matched: 모든 함수 사용. 2D 각 축 n=2,4,6,10,20,50,100,200,500. M=(n+1)^2, 1D 격자 분할 수 M-1, MC 표본 수 M. 총 108행. 세 방식과 차원 간 함수 평가 횟수를 맞춘다.
- 2D 격자 방식은 텐서곱 가중치와 이중 반복문을 사용한다. exp(x+y)의 변수 분리 성질을 활용한 계산량 절감은 의도적으로 하지 않는다.

## 측정 방법

정확한 적분값은 해석식에서 `long double`로 계산하며 근삿값은 모두 `double`이다. 플랫폼에 따라 long double 정밀도가 double과 같을 수 있다. 사다리꼴·심프슨 정확도는 한 번, MC는 고정된 기준 시드로 100회 의사난수 반복을 수행한다. SplitMix64의 시작 상태를 2^32번 생성 간격으로 배치하여 정확도 실험의 표본 스트림이 겹치지 않도록 한다(통계적 독립성을 증명하는 것은 아니다).

실행 시간은 정확도 측정과 분리한다. 워밍업 및 자동 배치 크기 보정 후 10개 배치를 측정하고, 각 배치 시간을 호출 수로 나눈 값의 평균과 표본 표준편차를 기록한다. 목표 배치 시간은 약 3ms 이상이다(최대 배치 제한 적용). Linux에서는 CLOCK_MONOTONIC을 사용하고 Windows에서는 QueryPerformanceCounter를 사용한다. CSV 출력, 오차 계산은 타이밍 밖에서 수행하며 MC 난수 생성은 타이밍에 포함한다. 측정 루프, 함수 호출 및 volatile 결과 저장의 작은 공통 오버헤드는 포함된다. 동일한 CPU, 컴파일러, 플래그에서 비교할 것.

함수 평가 횟수는 구현 구조에서 계산하며, 별도 테스트에서 실제 호출 횟수와 일치함을 검사한다. 실행 시간에 카운터를 추가하지 않는다. 추가 공간 복잡도는 세 방식 모두 O(1)이며 실제 메모리 바이트 측정은 하지 않는다. 측정 프로그램도 온라인 통계량만 누적한다.

## CSV 열 정의

| 열 | 의미 |
|---|---|
| suite, function, dimension, method | 실험 종류, 함수, 차원, 방식 |
| input_size | 격자 분할 수 n 또는 MC 표본 수 N |
| evaluations | 한 번 적분의 전체 함수 평가 횟수 M |
| accuracy_repeats, time_repeats, batch_size | 정확도 반복 횟수, 타이밍 배치 수, 배치당 호출 수 |
| case_id, base_seed | 정확도 난수 스트림 재현 정보 |
| exact, mean_estimate | 해석 기준값, 근삿값 평균 |
| mae, mean_relative_error | 평균 절대 오차 및 상대 오차(비율) |
| rmse | 평균 제곱근 오차 |
| estimate_sd, abs_error_sd | 근삿값 및 절대 오차의 표본 표준편차(결정론적 방식은 반복 1회로 0 표기) |
| mean_time_s, time_sd_s | 적분 1회 평균 실행 시간 및 배치 평균 실행 시간의 표본 표준편차(초) |

수렴 차수는 매끄러운 함수에서만 이론식과 직접 비교한다. 전체 평가 횟수 M을 기준으로 사다리꼴 1D/2D는 -2/-1, 심프슨은 -4/-2, MC RMSE는 -0.5의 로그-로그 기울기를 예상한다. 부동소수점 오차가 지배하는 구간 및 0 오차는 별도 표시하고 수렴 회귀에서 제외해야 한다. 비매끄러운 함수의 결과는 별도 분석한다. 함수 평가 횟수 동일 조건과 실행 시간이 동일한 조건은 구분한다.

## 파일 구조

```
include/integration.h       공통 인터페이스
src/trapezoidal.c          1D/2D 사다리꼴법
src/simpson.c              1D/2D 심프슨법
src/monte_carlo.c          1D/2D MC 및 PRNG
src/functions.c            실험 함수
src/benchmark.c            실험 및 CSV 출력
tests/test_integration.c   정확성 및 함수 평가 횟수 검사
results/                   예비 측정 CSV, 로그, 환경 정보
Makefile                   빌드/실행 자동화
```

## 결과와 출처

첨부된 results는 ChatGPT 실행 컨테이너에서 얻은 예비 실측이다. 본인 PC 또는 Codespaces에서 다시 실행한 후 최종 보고서에 그 환경과 측정값을 기록한다. 최종 그래프, 보고서 및 실행 화면 캡처는 이 버전에 포함되지 않는다.

- 난수 생성기: Sebastiano Vigna, SplitMix64 공개 참조 구현, https://prng.di.unimi.it/splitmix64.c . 상태를 포인터로 전달하고 상위 53비트를 [0,1) 실수로 변환하도록 적용하였다.
- AI 사용: ChatGPT에 실험 설계 확정, C11 구현, 테스트 및 성능 측정 자동화 초안 작성을 요청했다. 본 버전의 소스와 예비 실험은 AI가 작성·실행하였다. 제출 전 작성자가 수식, 코드, 측정 방식 및 결과를 직접 검토하고 수정 및 AI 활용 내역을 최종 보고서에 추가할 것.
