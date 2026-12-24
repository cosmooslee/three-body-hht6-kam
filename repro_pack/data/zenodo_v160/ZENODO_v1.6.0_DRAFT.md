# Zenodo v1.6.0 발행 준비 메타데이터 초안 (미발행)

- Title: Spatial three-body KAM certificates for disjoint unequal-mass Li–Liao orbits (v1.6.0)
- Author: Lee, Dongkeun (CosmoSpace Inc., Busan)
- Version: v1.6.0-2026-12-25
- License: CC-BY-4.0
- Related identifiers: v1.4.0 10.5281/zenodo.25409785; v1.5.0 prep DOI 10.5281/zenodo.25593997 (본 v1.6.0은 아직 Publish 안 함).
- 선행 연구 비교(1줄): Chen, Chen, Liang, Yuille, arXiv:2612.37210v1 (Dec 2026), OpenPhysics-Bench/three-body-stability — 등질량 185행 검증; 본 자료는 비등질량(m3≠1) Li–Liao 신규 궤도 3개에 대한 자체 clean-room 4단계 KAM 인증 및 독립 235-bit 검증.

## Description

We certify existence, linear stability, non-resonance and third-order Birkhoff twist for three additional spatial (3D) equal-two-mass (m1=m2=1, m3≠1) periodic orbits of the three-body problem from the Li & Liao 10,059-row catalogue: O_6(1.7), O_3(1.3) and O_2(0.5). All three are disjoint from the 185 equal-mass rows rechecked in arXiv:2612.37210v1 and from our previously certified 10 unequal-mass spatial orbits. Each certificate has four PASS stages and an independent 235-bit fixed-point stage-1 verification.

## Files
- `candidate_list_disjoint.json`, `duplicate_zero_assert_log.json`
- `orbits/o6_m17/`, `orbits/o3_m13/`, `orbits/o2_m05/` — certificates, plans, frames, refined starts, jets, independent verification and logs
- `FIXED256_M4_PLAN.md`, `README.md`, `SHA256SUMS`

## Citation prior work
Chen, Y., Chen, Y., Liang, K., Yuille, A. (2026). Linear and KAM stability of spatial three-body orbits, and their continuation to unequal masses. arXiv:2612.37210v1; OpenPhysics-Bench/three-body-stability dataset.
