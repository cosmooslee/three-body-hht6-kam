# BENCHMARK — 3체 KAM 엔진 초고속화 (fast_engine)

`three-body-kam/astra_delivery/HHT6/`의 파이프라인을 **원본 파일을 전혀 수정하지 않고**
`three-body-kam/fast_engine/`에 복사해, 병목 1·2·3과 자잘한 병목을 제거한 결과와
실측 벤치마크다. 원본은 `_baseline_ref/`에 그대로 복사해 두고 A/B 측정에만 쓴다
(`astra_delivery/HHT6/`, `batch/`, `batch_results/`는 읽기만 했고 한 바이트도 바꾸지 않았다).

측정 환경: 같은 머신(4 vCPU), 동시에 7차 배치(`drive7.py`, worker 2)가 도는 상태.
두 엔진을 **같은 조건에서 연속으로** 측정했고 build는 양쪽 모두 worker 2로 돌렸다.
모든 수치는 `bench/results.json`, `bench/micro.json`에 원본 그대로 남아 있다
(추측·외삽 없음, `bench/run_bench.py`·`bench/micro.py`로 재현 가능).

---

## 1. 파이프라인 단계별 실측 (row 1, worker 2)

| 단계 | 원본 엔진 | fast 엔진 | 배수 |
|---|---:|---:|---:|
| `plan.py 1` | 6.18 s | 3.60 s | **1.71×** |
| `build.py 1 2` | 54.30 s | 29.21 s | **1.86×** |
| `verify.py 1` | 1.65 s | 1.25 s | **1.32×** |
| `check_events.py 1` | 0.13 s | 0.10 s | 1.25× |
| `finish.py 1` | 0.108 s | 0.107 s | 1.01× |
| `verify_twist.py 1` | 0.106 s | 0.102 s | 1.04× |
| **합계** | **62.4 s** | **34.4 s** | **1.82×** |

단일 스텝 기준(1코어, `bench/micro.py`, 최소값):

| 작업 | 원본 | fast | 배수 |
|---|---:|---:|---:|
| 로컬 해 스텝 `piece` 전체 | 328.0 ms | 171.5 ms | **1.91×** |
| `fixed` (공간 제트 재귀, 병목 1) | 296.9 ms | 151.3 ms | **1.96×** |
| `Series.build` N=44 (병목 2) | 7.9 ms | 2.7 ms | **3.00×** |
| 꼬리 한계 `_scalar`+`_time` (미최적화 구간) | 8.8 ms | 8.8 ms | 1.00× |
| 캐시 쓰기 311스텝 (병목 3) | 131.5 ms | 55.9 ms | 2.35× |
| 캐시 읽기 311스텝 (병목 3) | 374.6 ms | 88.8 ms | **4.22×** |

전체 파이프라인의 86%가 `build`였고, 그 `build`의 90%가 `fixed`였다. 그래서 총 배수는
`fixed`의 배수(1.96×)에 수렴한다.

---

## 2. 병목별로 무엇을 했는가

### 병목 1 — `kam/local.py`의 `Multi` dict + `tuple(sorted(...))` 곱셈

**원인.** 6변수 3차(단항식 84개) 제트 곱셈이 `dict`+`tuple(sorted(a+b))`로 구현돼 있었다.
한 스텝에 그런 쌍곱이 11,664회, 각 쌍은 시간차수 30의 절단 다항식 곱(계수곱 465회)이다.
프로파일에서 `times()` 0.246 s 중 실제 `arb_series` 곱이 0.229 s, 나머지 0.12 s가
dict/튜플/정렬/할당 오버헤드였다.

**조치.**
1. 환경 점검: 이 머신에는 `gcc`·`cc`·`clang`·`make`·`pkg-config`·`cython`이 **없다**.
   `pip install ziglang`(휠에 C 컴파일러 포함)으로 `zig cc`를 확보하고, python-flint 0.9.0이
   싣고 있는 **FLINT 3.6.0 헤더**(`arb_poly.h` 등)와 `gmp.h`/`mpfr.h`를 받아
   `libflint-6839011d.so.24.0.0`에 직접 링크되는 CPython 확장 `kam/_fast.c`를 빌드했다
   (`kam/build_ext.py`). 즉 python-flint와 **같은 산술 백엔드·같은 반올림**을 쓴다.
2. `Multi`를 단항식 정적 인덱스 테이블(84×84, `short`)로 평탄화하고, 시간방향은
   `arb_poly_mullow`(C)로 절단 곱을 수행. `power()`의 오일러 항등식, `nonlinear()`의
   모든 곱, `_matrices`/`Y` 재귀(`arb_mat`), Horner 평가까지 C로 옮겼다.
3. 결과: `fixed` 296.9 → 151.3 ms (**1.96×**). 남은 151 ms는
   11,664 × 13.0 µs = FLINT `arb_poly_mullow` 자체 비용과 일치한다. 즉 이 단계는
   이제 **인터프리터가 아니라 산술에 묶여 있다**(아래 5절).

### 병목 2 — `kam/ring.py`의 `RingContext.mul` & `kam/series.py`의 `muln` 파이썬 루프

**원인.** 시간 재귀는 계수마다 `muln`/`sqrn`/`_inv3h_extend`를 파이썬 루프로 돌렸다
(row 1 `plan`에서 `muln` 559,178회 = 2.67 s, `sqrn` 0.60 s, `_inv3h_extend` 0.67 s).

**조치.** `Series`의 전체 계수 재귀(중간열 18개 포함)를 C로 옮겼다(`gen_series.inc`를
`arb`/`acb` 두 타입에 대해 인스턴스화). 호출마다 스크래치를 할당하지 않고 타입별
공유 스크래치 슬롯을 쓴다. `RingContext`(4변수 35단항식) 곱은 `verify.py`에서 0.013 s로
이미 작아서 손대지 않았다 — 병목 2의 실제 비중은 `Series` 쪽이었다.
결과: `Series.build` **3.0×**, `plan` 6.18 → 3.60 s.

### 병목 3 — `build.py` → `cache{n}.jsonl` 텍스트 JSON

**원인.** 스텝마다 볼 498개를 10진 JSON 문자열로 덤프하고(`cache1.jsonl` 14.5 MB)
`verify.py`가 다시 파싱 + `unpack`(158,486회, 0.44 s)했다.

**조치.** `cache{n}.bin` — 매직 + 헤더 1개 + 스텝별 `pickle` 레코드(7.7 MB).
읽기 **4.22×**, 쓰기 2.35×. `build.py 1 2 --jsonl`은 원본과 **바이트 호환** `cache1.jsonl`을
그대로 만들어 주므로, 손대지 않은 원본 `verify.py`가 fast 엔진의 캐시를 그대로 검증한다.

### 자잘한 병목

* `verify.py`의 `convolution()`을 `sum(generator)` 대신 평탄 인덱스 테이블 + 단일 누산
  루프로 바꿨다. **측정상 차이는 노이즈 범위였다**(0.52 → 0.53 s). `verify`가 1.64 → 1.25 s로
  줄어든 것은 대부분 `landing()` 안의 `Series`/`fixed`가 C로 갔고 캐시 디코딩이 빨라진 덕이다.
* `Series`가 실제로 쓰는 계수열(`Y`, `iq1`, `r3i`, `u3i`)만 파이썬으로 꺼낸다.
* `piece`가 `fixed` 직후 `inflate`까지 C에서 처리해 498개 볼을 파이썬으로 꺼냈다 다시
  포장하던 왕복을 없앴다(`fixed_packed`).
* `mp.Pool.imap(..., chunksize=8)` 및 캐시 스트리밍 기록(스텝 단위 flush).

---

## 3. 정확도(무결성) 동치 검증 — 전부 실측

**(1) 계획이 원본과 바이트 단위로 동일하다.** `plan1.json`(311스텝, 각 스텝의 중심 좌표와
스텝 크기)이 원본 `astra_delivery/HHT6/plan1.json`과 **완전히 같다**. 즉 스텝 선택
(`0.65e-34/top` 규칙 + 꼬리 한계 반복)이 같은 판단을 내린다.

**(2) 로컬 제트 캐시는 원본과 유효숫자 37자리까지 같다.**
`tests/compare_engines.py` → `bench/equivalence.txt`

```
cache: 154878 balls over 311 steps
  identical midpoints      : 60720/154878 (39.2%)
  worst midpoint deviation : 3.395e-35 (relative)
  worst radius deviation   : 1.225e-08 (relative, mag ulp)
  max |midpoint difference| / radius : 3.418e-10
```

311 스텝 × 498 볼 = 154,878개 중 39.2%가 **비트 단위로 동일**하고, 나머지는
중심이 상대 3.4e-35(=유효숫자 37자리), 반지름이 mag 1 ulp(2^-30) 이내로 다르다.
중심 차이는 볼 반지름의 **10^-10 배**이므로 두 볼은 사실상 같은 구간이고, 어느 쪽도
상대를 포함하지 못하는 것은 그 미세한 차이 때문이다(포함관계가 필요한 곳은 캐시가 아니라
`verify.py`의 체인 검사이며, 아래 (4)에서 양쪽 캐시 모두 통과한다).
차이의 원인은 C 코어가 단항식 쌍을 **정적 인덱스 순서**로 누산하는 반면 파이썬 구현은
dict 삽입 순서로 누산하기 때문이다(원본과 비트 동일을 원하면 파이썬 dict 해시 순서를
재현해야 하는데, 그 대가로 얻는 것이 반지름의 1e-10 이하라 하지 않았다).

**(3) 하류 계산이 동일하다.** `jet1.json`(Krawczyk: K, CF, defect, K/r, max_link,
min_distance, tail, jet radii, crossings), `torsion1.json`(S, alpha, sigma, D, detD,
scaled 2π), `twist_independent1.json`(status, D, detD) 전 항목이 **1e-12 상대오차 안**에서
일치하고 대부분은 문자열까지 동일하다. 예: `K/r = 5.0773255542968662553342406248916849e-13`,
`det D = -15.30307931659…`, `2π scaled = [-37.6092183732962, 3.510082080740, 3.510082080740,
0.081142435099, -15.3723797745]` — 두 엔진에서 같은 값이 나온다.

**(4) 원본 검증기가 fast 캐시를 그대로 통과시킨다.** 손대지 않은 `_baseline_ref/verify.py`를
fast 엔진의 캐시로 실행 → **rc = 0**. 즉 fast 캐시는 원본 증명 코드가 요구하는 모든 구간
검사(스텝 편차 ≤ width 1e-30, 단면 교차 6회, Krawczyk, 오일러 대칭)를 통과한다
(원본 캐시를 fast `verify.py`로 검증해도 동일하게 통과한다. row 6의 기존 `cache6.jsonl`로도
`verify.py 6`이 통과하는 것을 확인했다).

**(5) C 코어 ↔ 파이썬 구현 원자 대조.** `tests/test_equiv.py`
— `Series.build`(arb N=30/34, acb N=20)의 계수 전부와 `fixed`(deg 1·2·3) 행렬 전부를
파이썬 참조 구현과 맞대어 **불일치 0**을 확인했다. 즉 시간 재귀와 제트 재귀의 각 원자는
파이썬 구현과 비트 동일하다. (2)의 차이는 `Multi` 곱의 누산 순서에서만 생긴다.

경계 처리에 대한 주의: python-flint의 공개 생성자로 볼을 되살리면 반지름이 mag 1 ulp
올라가 `plan.py`의 스텝 크기가 달라진다(개발 중 실제로 그랬다). 그래서 C 코어는
`arb`/`acb` 객체를 직접 할당해 `arb_struct`를 그대로 복사한다(`ball_new_arb`).
레이아웃(python-flint 0.9.0: PyObject 헤더 16 + 컨텍스트 포인터 8 + `arb_struct`)은
import 시 `layout_probe()`로 검증하고, 실패하면 자동으로 파이썬 경로로 되돌아간다.

## 4. 사용법

```bash
cd three-body-kam/fast_engine
python kam/build_ext.py          # C 코어 빌드 (zig cc / cc / gcc / clang 자동 탐색)

python plan.py 1
python build.py 1 2              # cache1.bin
python verify.py 1               # jet1.json, Krawczyk
python check_events.py 1
python finish.py 1               # torsion1.json
python verify_twist.py 1         # twist_independent1.json, PASS

python bench/run_bench.py --workers 2   # 원본 vs fast 단계별 A/B
python bench/micro.py                   # 병목별 in-process A/B
python tests/test_equiv.py              # C 코어 ↔ 파이썬 원자 대조
python tests/compare_engines.py         # 캐시/하류 동치 + 원본 검증기 교차검증
```

C 코어를 쓰지 않고 예전 속도로 돌리려면 `kam/local.py`·`kam/series.py`에서 `_C = None`
경로가 그대로 남아 있다(참조 구현). 확장이 없으면 자동으로 그쪽으로 떨어진다.

---

## 5. 남은 병목과 한계 (정직한 기록)

1. **`fixed`는 이제 FLINT 산술에 묶여 있다.** 스텝당 절단 다항식 곱 11,664회 × 13.0 µs
   = 151 ms로, 측정한 `arb_poly_mullow`(30×30, 200 bit, cap 30) 12.8 µs와 일치한다.
   더 줄이려면 (a) 대칭 곱(`b*b`, `c*c`, `(a-b)²`)에서 중복 쌍을 접어 약 10% 절감,
   (b) 시간방향 FFT/카라추바(길이 30에서는 이득 없음), (c) 정밀도 인하(증명 불가) 중
   하나인데, (a)는 누산 순서를 바꿔 캐시 비트 동일성을 깨므로 하지 않았다.
2. **꼬리 한계 `_time`/`_enclose`는 아직 파이썬이다** — `piece`의 15%(8.8 ms/스텝).
   `plan`이 3.6 s인 것도 이 부분 때문이다. `arb_poly`/`acb_poly` 곱과 mag 노름을 C로
   옮기면 `plan`·`build`에서 각각 20% 안팎 더 줄일 수 있다(미착수).
3. `verify.py`의 `nonlinear()`는 여전히 파이썬 리스트 순회다(스텝당 6,425 곱).
   `verify` 1.25 s 중 0.5 s. row 6 같은 큰 행에서는 더 크게 보일 수 있다.
4. 병렬은 worker 수에 그대로 비례한다. 7차 배치가 도는 동안이라 양쪽 모두 worker 2로
   측정했다(4코어 머신에서 worker 4면 build는 대략 절반이 된다).
5. `kam/ring.py`의 `RingContext` 연산은 C로 옮기지 않았다(측정 비중 1% 미만).

---

## 6. 파일 지도 (fast_engine)

| 경로 | 역할 |
|---|---|
| `kam/_fast.c`, `kam/gen_series.inc` | C 코어: 시간 재귀(arb/acb), 공간 제트 `fixed`, 볼 래퍼 |
| `kam/build_ext.py` | 확장 빌드 (zig cc / cc / gcc / clang, `_toolchain/`의 FLINT·GMP·MPFR 헤더) |
| `kam/series.py` | `Series` — C 코어 우선, 파이썬 재귀는 참조 구현으로 유지 |
| `kam/local.py` | `Multi`/`fixed`/`piece` — `fixed`·`fixed_packed`가 C로 위임 |
| `kam/_pack.py`, `kam/cache.py` | 볼 패킹 형식, 바이너리 캐시 읽기(JSONL 호환) |
| `build.py` | `cache{n}.bin`, `--jsonl`이면 원본 호환 캐시 |
| `verify.py`, `check_events.py`, `finish.py`, `verify_twist.py`, `plan.py` | 파이프라인(원본과 같은 CLI) |
| `bench/run_bench.py`, `bench/micro.py`, `bench/*.json` | 단계별·병목별 실측 |
| `tests/test_equiv.py`, `tests/compare_engines.py` | 동치 검증 |
| `_baseline_ref/` | 손대지 않은 원본 사본(비교·A/B 전용) |
| `_toolchain/` | 확장 빌드용 헤더(FLINT 3.6.0, gmp.h, mpfr.h) |
