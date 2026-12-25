# Zenodo v1.7.0 발행 준비 메타데이터 초안

- Title: Spatial three-body KAM certificates for disjoint unequal-mass Li–Liao orbits, batch 2 (v1.7.0)
- Author: Lee, Dongkeun (CosmoSpace Inc., Busan)
- Version: v1.7.0-2026-12-25
- License: CC-BY-4.0
- Related identifiers: v1.6.0 10.5281/zenodo.25607159 (직전 버전, 2026-12-25 발행); v1.4.0 10.5281/zenodo.25409785 (References)
- 선행 연구 비교(1줄): Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 등질량 185행 검증; 본 자료는 비등질량(m3≠1) Li–Liao 신규 궤도에 대한 자체 clean-room 4단계 KAM 인증 및 독립 235-bit 검증.

## Description

We certify existence, linear stability, non-resonance and third-order Birkhoff twist for 3 additional spatial (3D) equal-two-mass (m1=m2=1, m3!=1) periodic orbits of the three-body problem from the Li & Liao 10,059-row catalogue: O_5(1.2) (m3=1.2), O_13(0.9) (m3=0.9), O_2(1.8) (m3=1.8). All are disjoint from the 185 equal-mass rows rechecked in arXiv:2612.37210v1, from our previously certified 10 unequal-mass spatial orbits, and from the three v1.6.0 orbits (O_6(1.7), O_3(1.3), O_2(0.5)). Each certificate has four PASS stages and an independent 235-bit fixed-point stage-1 verification. The package lists the 19-orbit disjoint candidate list (16 not yet certified) with a zero-overlap assert log.

## Files
- `candidate_list_disjoint_v17.json`, `duplicate_zero_assert_log.json`
- `orbits/o5_m12/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs
- `orbits/o13_m09/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs
- `orbits/o2_m18/` — certificates, plans, frames, refined starts, jets, Birkhoff results, independent verification, logs
- `README.md`, `RELEASE_NOTES_v1.7.0.md`, `SHA256SUMS.txt`, `verification_log.json`

## Citation prior work
Chen, Y., Chen, Y., Liang, K., Yuille, A. (2026). Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses. arXiv:2612.37210v1; OpenPhysics-Bench/three-body-stability dataset.
