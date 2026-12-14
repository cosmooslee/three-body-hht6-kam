# Claude Duet용 3체 궤도 KAM 연구 자동화 인계 지시서

## 1. 프로젝트 요약
- **목표**: 971개 평면 등질량 3체 주기 궤도(Hristov·Hristova·Tanikawa 2026)에 대한 KAM 불변 토러스 안정성 컴퓨터 보조 증명.
- **공개 실적**: 저자 Dongkeun Lee, Zenodo DOI `10.5281/zenodo.25178100`, GitHub `https://github.com/cosmooslee/three-body-hht6-kam`
- **검증 완료 궤도**: batch 1·2에서 12개 궤도 4단계 인증(6·10·11·34·35·36·37·40·41·72·105, 대조군 1·2). 5개(3·9·33·38·39)는 ①②③ 통과·④ twist 미완.

## 2. Claude Duet 가상머신(VM) 세팅
Claude Duet의 터미널/환경에서 아래를 실행합니다:

```bash
# 1. 저장소 클론
git clone https://github.com/cosmooslee/three-body-hht6-kam.git
cd three-body-hht6-kam

# 2. 고정밀 볼 산술(Arb) 라이브러리 설치
pip install python-flint mpmath
```

## 3. 자동화 수행 가이드 (Duet 백그라운드 태스크)
Duet은 사용자가 자리를 비워도 백그라운드에서 주기적으로 작업을 이어갈 수 있습니다.

1. **단일 궤도 4단계 검증 명령** (행 번호는 위치 인자):
   ```bash
   python3 batch_prove.py 212 --workers 4
   python3 batch_prove.py 212 --stage cert     # 인증서만 다시 조립
   ```
2. **4단계 필수 통과 기준**:
   - ① Krawczyk 수축 조건 (`K/r < 1`, 인증서 `krawczyk_ratio_upper`)
   - ② 타원형 선형 안정성 (특성지수 s1, s2가 (−2, 2) 안의 서로 다른 실수)
   - ③ 4차 이하 비공명 (`min |k·α − n| > 0`, 모든 2차 나눗셈 > 0)
   - ④ 3차 Birkhoff 정규형 twist 행렬식 0 배제 (`det D` 구간이 0을 포함하지 않음)
3. **다음 공략 대상 궤도 추천** (전체 971행 스크리닝 `batch_results/screening.json` 후보 풀 110행 중 s₂ 여유 순):
   - 212, 309, 308, 160, 161, 546, 240, 162, 163
   - 스크리닝은 순위·위험 표시용(float64)이며 판정은 언제나 Arb 인증서로 한다.
4. **결과 보고**:
   - 계산 완료 시 `batch_results/HHT_row<번호>.json`의 verdict(`CERTIFIED` / `FAILED`)와 `det D` 수치를 사용자에게 아침 브리핑이나 완료 알림으로 전달.
   - 배치 완료 후 `python3 batch/summarize.py`로 `batch_results/BATCH_SUMMARY.json`을 갱신.
