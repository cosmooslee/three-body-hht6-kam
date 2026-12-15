# fast_engine — HHT6 KAM 파이프라인 초고속 엔진

`astra_delivery/HHT6/`의 원본 파일을 **수정하지 않고** 복사해 만든 별도 작업 공간이다.
같은 수학·같은 CLI·같은 출력 파일을 유지하면서 로컬 제트 솔버와 시간 재귀를 FLINT C API로
직접 구현했다. 원본은 `_baseline_ref/`에 그대로 남아 있어 A/B 측정과 교차 검증에 쓴다.

* 최적화 내역과 **실측 벤치마크·동치 검증 결과**: [BENCHMARK.md](BENCHMARK.md)
* 빌드: `python kam/build_ext.py` (ziglang 휠의 `zig cc` / `cc` / `gcc` / `clang` 자동 탐색)
* 실행: `python plan.py 1` → `build.py 1 2` → `verify.py 1` → `check_events.py 1` →
  `finish.py 1` → `verify_twist.py 1`
* C 코어가 없거나 `layout_probe()`가 실패하면 자동으로 파이썬 참조 구현으로 떨어진다.
  (강제로 끄려면 `kam/local.py`·`kam/series.py`의 `_C`를 `None`으로 둔다.)

row 1 전체 파이프라인 62.4 s → 34.4 s (1.82×). `plan1.json`은 원본과 바이트 단위로 동일하고,
로컬 제트 캐시 154,878 볼은 중심 유효숫자 37자리(반지름의 1e-10 배)까지 일치하며,
손대지 않은 원본 `verify.py`가 이 캐시를 그대로 통과시킨다(rc=0).
