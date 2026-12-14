# Muse AI Agent용 3체 문제 연구 자동화 인계 지시서

## 1. 개요
이 작업은 평면 등질량 3체 문제의 주기 궤도(Hristov·Hristova·Tanikawa 2026 카탈로그 971개)에 대해 **KAM(Kolmogorov-Arnold-Moser) 불변 토러스 안정성을 컴퓨터로 엄밀 증명**하는 연구입니다.
batch 1·2에서 12개 궤도(6·10·11·34·35·36·37·40·41·72·105, 대조군 1·2)의 4단계가 닫혔고, 결과는 Zenodo DOI(`10.5281/zenodo.25178100`, v1.0.0 패키지)와 GitHub `cosmooslee/three-body-hht6-kam`에 있습니다.

## 2. Muse 환경 세팅 (Secure VM 터미널)
Muse의 Linux 환경에서 아래 명령어를 실행하세요:

```bash
# 1. 저장소 클론 및 이동
git clone https://github.com/cosmooslee/three-body-hht6-kam.git
cd three-body-hht6-kam

# 2. 필수 의존성 설치 (Arb 볼 산술 라이브러리)
pip install python-flint mpmath
```

## 3. 연구 자동화 실행 방식

### 단일 궤도 검증 실행
```bash
python3 batch_prove.py 212 --workers 4
```

### 추천 우선순위 후보군 (스크리닝 후보 풀, s₂ 여유 순)
- **1순위**: 212, 309, 308 (s₂ 여유 1.3~1.8)
- **2순위 신규 도전군**: 160, 161, 546, 240, 162, 163 (s₂ 여유 0.6~1.0)
- 후보 풀 110행 전체와 지표는 `batch_results/screening.json`(`pool_top`)에 있습니다.

### 4단계 검증 통과 기준
1. **① 존재·유일성**: Krawczyk 수축 조건 `K/r < 1` (인증서 `krawczyk_ratio_upper`)
2. **② 선형안정성**: 특성지수 s1, s2가 모두 (−2, 2) 안의 서로 다른 실수 (두 타원 쌍)
3. **③ 비공명성**: 4차 이하 모든 정수벡터에서 `min |k·α − n| > 0`, 2차 나눗셈 최소 > 0
4. **④ Twist 조건**: 3차 Birkhoff 정규형 twist 행렬 `det D`의 Arb 구간이 0을 포함하지 않음

## 4. Muse 에이전트의 역할
1. 후보 궤도를 하나씩 순차 실행하고, `batch_results/HHT_row<번호>.json` 생성 확인.
2. 결과가 `verdict: CERTIFIED`인지 `FAILED`인지, 실패면 `failed_stage`가 어디인지 판정.
3. 통과된 궤도들의 수치(s1, s2, det D, 교차수, 스텝)를 표로 취합해 사용자에게 주기적으로 진행 상황 보고.
4. 배치 완료 후 `python3 batch/summarize.py`로 `BATCH_SUMMARY.json`을 갱신하고 누적 인증 수를 함께 보고.
