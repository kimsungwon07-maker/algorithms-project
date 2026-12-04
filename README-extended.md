# 확장 연구: 볼록성 기반 적응형 구적법과 적응형 심프슨법

기존 `Makefile`, `src/benchmark.c`, `results/benchmark.csv`와 그래프를 수정하지 않는 별도 확장 모듈이다. 기존 저장소의 **최상위 폴더**에 이 ZIP의 내용을 합친다. `Makefile.ext`는 기존 `Makefile`과 독립적이다.

## 실행 (Linux / GitHub Codespaces)

```bash
make test
make -f Makefile.ext test
mkdir -p results/extended
set -o pipefail
make -f Makefile.ext run | tee results/extended/run.log
source .venv/bin/activate
python scripts/plot_extended.py
```

`results/extended` 폴더가 없는 경우 먼저 `mkdir -p results/extended`를 실행한다. Python은 기존 requirements.txt의 numpy, pandas, matplotlib를 사용한다. `make -f Makefile.ext run`은 **확장 결과만** 덮어쓴다. 기존 132개 결과는 보존된다. 시간 측정은 Linux monotonic clock, 10회 배치 평균이며 파일 출력과 검증용 정확한 적분값 계산은 시간에 포함하지 않는다. HH는 heap 할당/해제도 측정한다. 균일 HH의 합산은 long double, 기존 세 방법은 기존 double 코드 그대로이며 이 차이는 시간과 반올림에 영향을 준다.

## 수학 및 구현

* HH: 볼록 함수에 대해 중점법 L, 사다리꼴법 U로 L <= I <= U. 오목 함수에서는 반대. v2: 세 점을 재사용해 두 반구간 사다리꼴의 합 R=(L+U)/2를 계산한다. 볼록 함수에서 L <= I <= R <= U이고 오목 함수에서 반대다. Q=(U+3L)/4, B=|U-L|/4. 기존 v1의 B=|U-L|/2보다 절반이며 평가점 수는 같다. 여기서 L은 항상 중점 공식, U는 항상 사다리꼴 공식으로 사용한다(오목이면 역할이 반대). 코드의 `convexity`는 호출자가 증명한 조건(+1/-1)이다. 유한한 점 평가만으로 전체 볼록성을 증명할 수 없다. `lower`, `upper`는 정확한 산술에서의 상하한을 부동소수점으로 계산한 값이며 엄밀한 구간 산술 인증값은 아니다.
* 적응형 Simpson: 하나의 Simpson 값 S1과 두 반구간 Simpson 합 S2의 차이 / 15를 오차 지표로 사용하며 Q=S2+(S2-S1)/15. 이 지표는 S2의 오차 추정이며 보정된 Q의 엄밀한 오차 상한이 아니다. 종료 상태 ok는 지표 기준 충족만 뜻한다. `target_met`은 정확한 값으로 사후 검증한 결과다.
* 양쪽 모두 최대 힙으로 가장 큰 국소 지표를 가진 구간을 이분할하고 전체 지표의 합이 목표 이하일 때 종료한다. 초기 HH 3점, Simpson 5점; 분할마다 2점/4점만 새로 평가한다. 최종 잎 수 k에 대해 M=2k+1/4k+1. O(k log k) 시간 (함수 평가 비용 일정 가정), O(k) 추가 공간. 최대 1,000,001회 평가, 분할 정체 또는 할당 실패는 별도 상태로 반환한다.
* 균일 HH 비교군은 같은 M=2n+1회 평가로 n개 중점과 n+1개 끝점의 값을 사용한다. 이 비교는 적응형 분할 자체의 이점을 분리한다. 기존 사다리꼴, Simpson, MC도 각 적응형 실험에서 나온 M에 맞춰 비교한다. MC는 100회 MAE, 다른 방법은 결정론적 절대 오차. 동일 M에서 두 종류의 HH는 계산 방식이 같지만 partition이 다르다.
* 국소 오차는 각 구간의 정확한 원시함수 차를 사용해 T_i-I_i로 계산한다. 이 값은 검증에만 쓰며 적응형 알고리즘에는 전달되지 않는다. cancellation=1-|sum(delta)|/sum(|delta|), 국소 오차 합이 1e-14 이하이면 반올림 지배로 NaN 처리. kink의 커널 예측은 (c-a)(b-c) (c가 구간 내부에 있을 때), cubic은 h^3(mid-1/2)/2.
* 별도 반례: 좁은 삼각형 봉우리 max(0,1-|x-0.125|/0.02)는 정확한 적분값 0.02이나 초기 Simpson 5점 모두 0이어서 추정 지표가 0이다. 일반적인 오차 추정의 한계를 보여주며 볼록성 가정이 없으므로 HH에 적용하지 않는다.

## 데이터

- `extended_benchmark.csv`: 4함수 × 5목표오차 × 2방법 = 40개. 실제 오차, 오차 지표, HH 상하한, 평가 횟수, 상태, 목표 만족, 시간/표준편차.
- `matched_budget.csv`: 각 40개 조건에서 동일 평가 횟수의 4개 균일/MC 비교군 = 160개.
- `adaptive_intervals.csv`: 목표 1e-6에서 최종 잎 구간 경계 및 지표.
- `local_errors.csv`, `local_summary.csv`: 국소 오차 및 상쇄 분석 (5함수 × 5분할수).
- `estimator_counterexample.csv`: 적응형 Simpson 반례.
- 그래프는 `graphs/extended/`에 별도 생성한다. 0 및 NaN은 로그축에서 제외한다.

## 참고 및 AI 사용

- S. Wąsowicz (2024), Adaptive integration of convex functions of one real variable, Annales Mathematicae Silesianae 38(1), 120–133, https://doi.org/10.2478/amsil-2023-0028 . 관련 연구의 초록을 참고했다. 이 구현은 기본 Hermite–Hadamard 부등식과 최대 힙을 사용한 별도 구성으로 논문 알고리즘의 재현이라고 주장하지 않는다.
- Driscoll & Braun, Fundamentals of Numerical Computation, Adaptive integration, https://fncbook.com/julia/adaptive/ . Simpson 외삽 기반 오차 추정의 참고 자료.
- ChatGPT로 실험 설계, C 코드 초안, 테스트, Python 시각화 코드를 생성 및 검증했다. 본인 실행 결과와 본인의 해석을 최종 보고서에 사용하고 AI 사용 사실을 명시한다.

v2 ZIP에는 소스만 포함하며 예비 데이터와 그래프는 포함하지 않는다. Codespaces에서 직접 생성하고 환경과 측정 시점을 기록해야 한다. v1의 HH 수치와 v2의 HH 수치를 혼용하지 않는다. 균일 HH도 동일하게 개선된 공식을 적용했다. AS는 고전적 추정 기준을 유지한다. 동일 계산량 비교 CSV에는 시간 표준편차도 기록한다. 적응형 두 방법끼리는 동일 목표 오차에서 비교하고 각 방법의 실제 평가 횟수를 기준으로 고정 격자/MC 비교군을 따로 맞춘다. 따라서 두 적응형 방법의 평가 횟수가 서로 같은 것은 아니다. 평가 횟수 공식은 정상적으로 구성한 잎에 한하며 실패한 평가까지 포함하면 달라질 수 있다. 작은 음의 HH 간격을 0으로 처리하는 것은 반올림 대응 휴리스틱이지 인증이 아니다.
