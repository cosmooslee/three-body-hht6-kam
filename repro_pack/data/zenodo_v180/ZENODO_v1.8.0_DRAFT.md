# Zenodo v1.8.0 발행 준비 메타데이터 초안

- Title: Spatial three-body KAM certificates for disjoint unequal-mass Li–Liao orbits, batch 3 (v1.8.0)
- Author: Lee, Dongkeun (CosmoSpace Inc., Busan)
- Version: v1.8.0-2026-12-25
- License: CC-BY-4.0
- Related identifiers: v1.7.0 10.5281/zenodo.25618481 (직전 버전, 2026-12-25 발행); v1.4.0 10.5281/zenodo.25409785 (References)
- 선행 연구 비교(1줄): Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 등질량 185행 검증; 본 자료는 비등질량(m3≠1) Li–Liao 신규 궤도에 대한 자체 clean-room 4단계 KAM 인증 및 독립 235-bit 검증.

## Description

We certify existence, linear stability, non-resonance and third-order Birkhoff twist for 3 additional spatial (3D) equal-two-mass (m1=m2=1, m3!=1) periodic orbits of the three-body problem from the Li & Liao 10,059-row catalogue: O_4(1.5) (m3=1.5), O_20(1.7) (m3=1.7), O_17(1.6) (m3=1.6). All are disjoint from the 185 equal-mass rows rechecked in arXiv:2612.37210v1, from our previously certified 10 unequal-mass spatial orbits, and from the three v1.6.0 orbits (O_6(1.7), O_3(1.3), O_2(0.5)) and three v1.7.0 orbits (O_5(1.2), O_13(0.9), O_2(1.8)). Each certificate has four PASS stages and an independent 235-bit fixed-point stage-1 verification. The package lists the 19-orbit disjoint candidate list (13 not yet certified after v1.7.0+v1.8.0) with a zero-overlap assert log.

## Files
- `candidate_list_disjoint_v17.json`, `duplicate_zero_assert_log.json`
- `orbits/o4_m15/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs
- `orbits/o20_m17/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs
- `orbits/o17_m16/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs
- `README.md`, `RELEASE_NOTES_v1.8.0.md`, `SHA256SUMS.txt`, `verification_log.json`

## Citation prior work
Chen, Y., Chen, Y., Liang, K., Yuille, A. (2026). Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses. arXiv:2612.37210v1; OpenPhysics-Bench/three-body-stability dataset.
