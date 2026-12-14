# 데이터 출처

모두 2026-12-13에 내려받았다. 재배포 조건은 각 원본을 따른다.

| 파일 | 원본 URL | 비고 |
|---|---|---|
| `ics_971_100.txt` | https://db2.fmi.uni-sofia.bg/3bodystab971/ics_971_100.txt | 971행. 열: vx, vy, T, T* (각 100 유효숫자, `…e0` 형식, CRLF) |
| `Shubart_S_num.txt` | https://db2.fmi.uni-sofia.bg/3bodystab971/Shubart_S_num.txt | 377행, Schubart·S 영역. 행 앞에 `n)` 영역 내 번호 |
| `Intermediate_Moth_num.txt` | https://db2.fmi.uni-sofia.bg/3bodystab971/Intermediate_Moth_num.txt | 147행, 중간 Moth 영역 |
| `Eight_num.txt` | https://db2.fmi.uni-sofia.bg/3bodystab971/Eight_num.txt | 346행, Figure-8 영역 |
| `Broucke_num.txt` | https://db2.fmi.uni-sofia.bg/3bodystab971/Broucke_num.txt | 101행, Broucke 영역 |
| `refs/arXiv_2510.22802.pdf` | https://arxiv.org/pdf/2510.22802v1 | I. Hristov, R. Hristova, K. Tanikawa, New Astronomy 125 (2026) 102528. 11쪽 |
| `refs/Nguyen_MothII_KAM_stability.pdf` | https://zenodo.org/records/24237402/files/Nguyen_MothII_KAM_stability.pdf | row 4 Moth II KAM 증명. DOI 10.5281/zenodo.24237401 |
| `refs/Nguyen_2026_figure_eight_satellite_proof.pdf` | https://zenodo.org/records/24517889/files/Nguyen_2026_figure_eight_satellite_proof.pdf | row 88 Figure-8 위성 KAM 증명 (v2, 2026-11-24) |

관련(받지 않음):

- row 88 증명 배포본 `row88_proof_deposit.zip` (1.26 MB) — 코드·로그·538 조각 포함.
  필요하면 `https://zenodo.org/records/24517889/files/row88_proof_deposit.zip`
- Moth II 증명의 후속: 같은 저자의 Moth II 각운동량 창 논문, Zenodo 24251508.
- Moth I 조건부 KAM 결과: https://gocheckyourself.org/data/files/three-body/chapters/03-moth-i.md
  (twist determinant ≈ −1230.0886 ± 2.6e-4, 네 전제 위의 조건부).
- 원 논문의 영역별 궤적 그림 zip: `*_pic.zip` (같은 서버).

## 재현

```
cd three-body-kam
python3 -m pip install python-flint          # arb
python3 src/catalogue.py                     # 카탈로그 파싱 검증
python3 src/show_ic.py 6                     # row 6 100자리 IC
python3 src/smoke.py 6 mp --dps 36 --rel 1e-28 --N 26
python3 src/survey.py 1 30                   # 1주기 스크리닝
```
