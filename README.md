# 수치적분 알고리즘의 정확도 및 계산 효율 비교
### 볼록해석 기반 오차 분석과 적응형 구적법

고급알고리즘 개인 프로젝트 | C11 · Python | [GitHub 저장소](https://github.com/kimsungwon07-maker/algorithms-project)

## 1. 연구 목적

사다리꼴법, 합성 심프슨 1/3법, 균일 표본 몬테카를로 적분을 1차원과 2차원에서 비교한다. 함수 평가 횟수, 정확도, 실행 시간, 수렴 차수 및 추가 공간 복잡도를 분석하고, 함수의 매끄러움과 유한 정밀도가 성능에 미치는 영향을 조사한다. 확장 연구에서는 볼록성과 Hermite–Hadamard 부등식을 이용하여 오차 상한을 구성하고, 최대 힙 기반 적응형 분할을 적응형 심프슨법과 비교한다.

## 2. 실행 방법

Linux 또는 GitHub Codespaces에서 GCC/Clang, GNU Make, Python 3가 필요하다. 모든 명령은 저장소 최상위 폴더에서 실행한다.

### 정확성 검증

```bash
make test
make -f Makefile.ext test
```

기대 출력: `PASS: 29 checks`, `PASS: 34 checks (including expected estimator blind spot)`. 두 번째 검사는 추정 오차의 반례가 의도대로 재현되는지도 포함한다.

### 기존 데이터로 그래프 재생성 (권장)

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/plot.py
python scripts/plot_extended.py
```

### 성능 실험 재측정 (선택)

다음 명령은 저장된 CSV 및 로그를 갱신한다. 제출된 실측값을 보존하려면 먼저 `results/`와 `graphs/`를 저장소 외부에 백업한다. 실행 시간은 하드웨어와 시스템 부하에 따라 달라진다.

```bash
set -o pipefail
mkdir -p results/extended
(date -Iseconds; uname -a; lscpu; free -h; cc --version; python3 --version; echo 'Build: -O2 -std=c11 -Wall -Wextra -Wpedantic') > results/environment.txt
make test 2>&1 | tee results/test.log
make run 2>&1 | tee results/run.log
(date -Iseconds; uname -a; lscpu; free -h; cc --version; python3 --version; echo 'Build: -O2 -std=c11 -Wall -Wextra -Wpedantic') > results/extended/environment.txt
make -f Makefile.ext test 2>&1 | tee results/extended/test.log
make -f Makefile.ext run 2>&1 | tee results/extended/run.log
python scripts/plot.py
python scripts/plot_extended.py
```

`make run`은 기본 연구 결과를, `make -f Makefile.ext run`은 확장 연구 결과를 생성한다. `make clean`은 빌드 파일만 삭제한다. 기본 컴파일 옵션은 `-O2 -std=c11 -Wall -Wextra -Wpedantic`이며 `-lm`으로 수학 라이브러리를 연결한다.

## 3. 기본 연구

| 방법 | 1D 시간 | 2D 시간 | 추가 공간 | 매끄러운 함수 오차 (전체 평가 횟수 M 기준, 1D / 2D) |
|---|---|---|---|---|
| 합성 사다리꼴 | O(n) | O(n²) | O(1) | O(M⁻²) / O(M⁻¹) |
| 합성 심프슨 | O(n) | O(n²) | O(1) | O(M⁻⁴) / O(M⁻²) |
| 몬테카를로 | O(M) | O(M) | O(1) | RMSE O(M⁻¹/²) / O(M⁻¹/²) |

n은 각 축의 분할 수, M은 전체 함수 평가 횟수이다. 1D 격자는 M=n+1, 2D 격자는 M=(n+1)², MC는 M=N(표본 수)이다. 심프슨은 n이 짝수여야 한다. 시간 복잡도는 함수 평가 비용이 일정하다는 가정에 따른다. 오차 차수는 필요한 미분 가능성 또는 유한 분산 조건 아래 성립한다.

| 함수 | 1D | 2D | 해석 기준값 (1D / 2D) |
|---|---|---|---|
| exp | exp(x) | exp(x+y) | e−1 / (e−1)² |
| kink | abs(x−1/3) | abs(x−y) | 5/18 / 1/3 |

구간은 [0,1] 또는 [0,1]². 입력 함수는 코드에 정의되므로 외부 입력 데이터가 필요하지 않다.

- baseline 24개: exp 함수. 1D n 및 MC 표본 수 10, 100, 1000, 10000. 2D 각 축 n=10,20,50,100; MC 표본 수 10,100,1000,10000.
- matched 108개: 두 함수, 두 차원, 세 방식, 아홉 평가 횟수(9, 25, 49, 121, 441, 2601, 10201, 40401, 251001).
- 2D 격자 방식은 텐서곱 가중치를 사용하며 변수 분리를 이용한 최적화는 하지 않는다.

정확도는 결정론적 방법 1회, MC 100회 반복의 평균 절대 오차(MAE)와 RMSE 등으로 비교한다. 기본 MC 기준 시드는 20261202이며 SplitMix64를 사용한다. 2^32 간격으로 의사난수 스트림 시작점을 배치한다(통계적 독립성의 증명은 아님).

## 4. 확장 연구

확장 연구는 [0,1]의 1차원 적분으로 한정한다.

| 함수 | 정확한 적분값 | 성질 |
|---|---|---|
| exp(x) | e−1 | 매끄러운 볼록함수 |
| abs(x−1/3) | 5/18 | 미분 불가능한 볼록함수 |
| sqrt(x) | 2/3 | 끝점 미분 특이성이 있는 오목함수 |
| x²⁰ | 1/21 | 곡률이 오른쪽 끝에 집중된 볼록함수 |

### 볼록성 기반 적응형 구적법 (HH, V2)

부분구간 길이 h=b−a, 중점 m=(a+b)/2에 대하여 T=h(f(a)+f(b))/2, L=hf(m)으로 정의한다. 볼록함수에 대한 Hermite–Hadamard 부등식은 L≤I≤T를 준다. 같은 세 점으로 두 반구간의 사다리꼴 합 R=(T+L)/2를 계산하면 L≤I≤R≤T이다. 오목함수에서는 부등호 방향이 반대이다.

따라서 근삿값 Q=(T+3L)/4, 오차 상한 B=|T−L|/4를 얻는다. 기존 단순 상·하한의 중앙값을 사용하는 방식(B=|T−L|/2)에 비해 동일한 세 평가점으로 오차 상한을 절반으로 줄인다. 정확한 산술에서 각 부분구간의 B 합은 전체 절대 오차의 상한이다. 실제 오차가 반드시 절반이 되는 것은 아니다.

호출자가 사전에 볼록성 또는 오목성을 수학적으로 확인해야 한다. 유한한 함수 평가만으로 전체 볼록성을 증명할 수 없으며, 부동소수점으로 계산한 상·하한은 방향성 반올림을 적용한 구간 산술 인증값이 아니다.

### 적응형 심프슨법 (AS)

단일 구간의 Simpson 근사 S1과 두 반구간의 Simpson 합 S2로 Q=S2+(S2−S1)/15, 지표 E=|S2−S1|/15를 계산한다. E는 S2의 점근적 오차 추정값으로서 보정된 Q의 엄밀한 상한이 아니다. `status=ok`는 내부 지표가 허용 오차 이하라는 뜻이며 실제 목표 달성은 `target_met`으로 사후 검증한다.

### 공통 알고리즘 구조

두 방법은 최대 힙을 사용하여 가장 큰 국소 지표를 가진 부분구간을 이분할하고 전체 지표의 합을 갱신한다. 정상적으로 구성된 최종 잎 구간 수 k에 대해 HH는 M=2k+1, AS는 M=4k+1이다. 추가 함수 평가점은 분할마다 각각 2개, 4개이다. 시간은 O(k log k), 추가 공간은 O(k) (함수 평가 비용 일정 가정). 예산 제한, 분할 정체, 잘못된 입력 및 할당 실패를 별도 상태로 처리한다.

4함수 × 5허용 오차(10⁻²~10⁻⁶) × 2적응형 방법 = 40개 조건을 실험한다. 각 조건의 실제 M을 기준으로 균일 HH, 사다리꼴, 심프슨, MC의 네 가지 대조 방식을 실행하여 160개 추가 조건을 만든다. 두 적응형 방법의 M은 서로 다를 수 있다. 동일 공식의 균일 HH는 적응형 분할 자체의 효과를 분리하기 위한 대조군이다.

### 국소 오차 및 반례

사다리꼴 국소 오차 δᵢ=Tᵢ−Iᵢ의 부호, 절대 오차 총합, 상쇄율 1−|Σδᵢ|/Σ|δᵢ|를 분석한다. (x−1/2)³에서는 대칭성으로 전체 오차가 상쇄되어도 국소 오차는 존재한다. 정확한 원시함수 값은 검증에만 사용한다. 좁은 삼각형 봉우리의 초기 다섯 평가점이 모두 0인 반례에서는 AS 지표가 0이어도 실제 적분은 0.02이다. 이 함수는 볼록성 조건을 만족하지 않아 HH 적용 대상이 아니다.

## 5. 측정 방법 및 환경

기본 연구는 결정론적 방법 1회, MC 100회 정확도 반복을 사용하고 실행 시간은 정확도 측정과 분리하여 10개 배치에서 측정한다. 확장 연구 역시 실행 시간 10개 배치를 사용하며 MC 대조군은 100회 MAE를 기록한다. Linux CLOCK_MONOTONIC 기반으로 배치 크기를 자동 보정한다. 파일 출력 및 검증용 정확한 적분값 계산은 측정에서 제외하며 함수 평가, 난수 생성 및 적응형 힙 관리 비용은 포함한다. 기본 근삿값은 double, 기준값은 long double이며 확장 HH 합산에는 long double도 사용한다. 이 정밀도 차이와 플랫폼별 자료형 구현이 시간 및 오차에 영향을 줄 수 있다. 실제 메모리 바이트가 아니라 추가 공간 복잡도를 분석한다.

| 항목 | 기록된 환경 |
|---|---|
| 실행 환경 | GitHub Codespaces, Linux 6.8.0-1070-azure, x86-64 |
| CPU | AMD EPYC 7763, 할당 논리 CPU 2개 |
| 메모리 | 7.8 GiB |
| 컴파일러 | GCC 13.3.0 |
| Python | 3.14.2 |

기본 측정은 2026-12-02에, 확장 측정은 2026-12-04에 수행했다. 환경 정보는 모두 2026-12-04에 기록했으며, 기본 측정 당시와 완전히 동일한 환경이었다는 것을 독립적으로 증명하지는 않는다. 확장 환경 정보 역시 실험 직후의 기록이다. 가상화된 환경의 실행 시간에는 부하와 스케줄링 등에 따른 변동이 있다.

## 6. 주요 결과

아래 값은 Codespaces에서 생성한 CSV를 기준으로 한다.

| 방법 | 이론 p (1D / 2D) | 실측 p (1D / 2D) |
|---|---|---|
| 사다리꼴 | 2 / 1 | 2.0154 / 1.0637 |
| 심프슨 | 4 / 2 | 4.1077 / 2.2078 |
| MC | 0.5 / 0.5 | 0.4991 / 0.4952 |

p는 MAE(결정론적 방법에서는 절대 오차)의 로그 회귀에서 얻은 감소 지수이다. MC 이론값은 RMSE의 정확한 지수와 대응하며 MAE도 같은 점근 차수를 따르는 조건에서 비교한다. 1D Simpson 회귀는 반올림 오차가 지배하기 전 M≤441의 5개 점을 사용했다. 다른 회귀는 matched의 9개 점을 사용한다.

![기본 연구 수렴 차수](graphs/09_convergence.png)

확장 연구의 목표 허용 오차 달성은 HH 20/20, AS 15/20이었다. 이는 선택한 실험 조건에 대한 결과로 일반적인 성공 확률을 뜻하지 않는다.

| 함수 (허용 오차 10⁻⁶) | HH 평가 횟수 | HH 실제 오차 | AS 평가 횟수 | AS 실제 오차 |
|---|---:|---:|---:|---:|
| exp | 483 | 3.324e−7 | 13 | 5.329e−9 |
| kink | 21 | 1.060e−7 | 5 | 6.803e−18 |
| sqrt | 533 | 3.267e−7 | 45 | 2.250e−6 |
| power20 | 399 | 3.311e−7 | 37 | 6.298e−8 |

![제곱근 함수의 오차 지표 및 실제 오차](graphs/extended/target_sqrt.png)

매끄러운 함수에서 AS는 적은 함수 평가로 높은 정확도를 얻었지만 일부 조건에서는 실제 목표 오차를 초과했다. HH는 볼록·오목성 조건을 요구하는 대신 수학적 상한을 구성한다. 적응형 분할은 특이점과 집중된 곡률에 유리할 수 있으나 최대 힙의 오버헤드 때문에 동일 평가 횟수에서 실행 시간이 더 길어질 수 있다. 1D Simpson의 반올림 오차 정체, 2D 비매끄러운 함수에서의 성능 역전 역시 기본 연구의 중요한 결과이다.

## 7. 저장소 구조와 결과 파일

```text
include/               공통 및 적응형 인터페이스
src/                   기본·확장 적분 알고리즘, 실험 프로그램
tests/                 기본 29개 및 확장 34개 검사
scripts/               plot.py, plot_extended.py
results/               기본 측정 CSV, 분석표 및 로그
results/extended/      확장 측정 CSV, 국소 오차, 분할 및 로그
graphs/                기본 그래프 11종 (PNG/SVG)
graphs/extended/       확장 그래프 18종 (PNG/SVG)
Makefile               기본 연구 빌드/실행
Makefile.ext           확장 연구 빌드/실행
README-extended.md     확장 연구 상세 설명
requirements.txt       Python 의존성
```

| 데이터 파일 | 행 수(헤더 제외) | 설명 |
|---|---:|---|
| results/benchmark.csv | 132 | 기본 성능 실험 |
| results/convergence.csv | 6 | 로그 회귀 및 수렴 지수 |
| results/target_accuracy.csv | 30 | 목표 MAE별 최소 관측 평가 횟수 |
| results/matched_10201.csv | 12 | 동일 M의 기본 비교 |
| results/extended/extended_benchmark.csv | 40 | 목표 오차·실제 오차·지표·상하한·상태·시간 |
| results/extended/matched_budget.csv | 160 | 동일 평가 횟수의 대조 방식 |
| results/extended/local_errors.csv | 3100 | 구간별 부호 있는 오차 및 커널 예측 |
| results/extended/local_summary.csv | 25 | 오차 총합과 상쇄율 |
| results/extended/adaptive_intervals.csv | 740 | 목표 10⁻⁶의 최종 잎 구간 |
| results/extended/estimator_counterexample.csv | 1 | 좁은 봉우리 반례 |

시간 열의 기본 단위는 초(s)이다. 결정론적 방식의 MAE는 절대 오차, MC의 MAE는 반복 평균이다. AS의 `lower`, `upper`는 정의되지 않으므로 NaN이다. 정확도 목표별 최소 평가 횟수는 시험한 후보 중 최소값이지 전역 최적값이 아니다. `time_sd_s`는 반복 배치 시간의 표준편차이다.

## 8. 참고 자료 및 AI 활용

- NIST Digital Library of Mathematical Functions, §3.5 Quadrature: https://dlmf.nist.gov/3.5
- S. Wąsowicz, *Adaptive integration of convex functions of one real variable*, Annales Mathematicae Silesianae 38(1), 120–133 (2024): https://doi.org/10.2478/amsil-2023-0028 . 관련 연구의 초록을 참고했으며 본 구현은 해당 논문 알고리즘을 그대로 재현한 것이 아니다.
- Driscoll & Braun, *Fundamentals of Numerical Computation*, Adaptive integration: https://fncbook.com/julia/adaptive/
- Sebastiano Vigna, SplitMix64 reference implementation: https://prng.di.unimi.it/splitmix64.c

ChatGPT를 활용하여 실험 설계, C11 구현 초안, 정확성 검사, 성능 측정, Python 시각화, 수학적 오차 분석 및 README 초안을 작성하였다. 학생은 GitHub Codespaces에서 코드를 실행하고 테스트와 실험 결과를 확보하여 저장소에 업로드하였다. 코드와 수학적 유도에 대한 최종 이해·검토 및 보고서의 해석은 제출자가 책임지고 수행한다. AI 생성 코드 및 설명을 본인이 독립적으로 작성한 것으로 표시하지 않는다.
