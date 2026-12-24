# Release Notes v1.6.0 (2026-12-25, prep)

- Spatial 3D 3-body disjoint Li–Liao orbits: 22 candidate list, 0 overlap with OPB 185 rows + existing 10 orbits (assert log).
- CERTIFIED O_6(1.7) (`o6_m17`): m3=1.7, T=9.7730472004602712, α=[0.336957, 0.260373, 0.215057], gap_angle=0.003824, detD=[-2320582.147892788, -2320460.505663112], stages 4/4 PASS, independent ① PASS (1503 steps, K/r 3.403e-09).
- CERTIFIED O_3(1.3) (`o3_m13`): m3=1.3, T=8.2240768527855724, α=[0.116388, 0.097187, 0.020391], gap_angle=0.001189, detD=[-8.964930368367225, -7.9150692017410105], stages 4/4 PASS, independent ① PASS (2772 steps, K/r 9.557e-07).
- CERTIFIED O_2(0.5) (`o2_m05`): m3=0.5, T=4.0591878997715843, α=[0.307414, 0.064137, 0.000864], gap_angle=0.000864, detD=[1.2503833394259074, 1.5135529223590949], stages 4/4 PASS, independent ① PASS (2036 steps, K/r 4.306e-11).
- Compared with arXiv:2612.37210v1 (Chen et al., Dec 2026): equal-mass 185-row recheck vs this unequal-mass disjoint batch; clean-room CosmoSpace pipeline.
- FIXED256_M4_PLAN.md added (256-bit fixed point, 2^-192 scale, 512-bit exact multiply, outward rounding, tests, speed criteria).
