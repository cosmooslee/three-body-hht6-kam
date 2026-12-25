# Release Notes v1.7.0 (2026-12-25, prep)

- Batch 2 of disjoint unequal-mass spatial (3D) Li–Liao orbits: 19-candidate disjoint list (3 certified here, 16 pending), 0 overlap with OPB 185 rows + existing 10 orbits + v1.6.0 3 orbits (assert log).
- CERTIFIED O_5(1.2) (`o5_m12`): m3=1.2, T=7.8921528301593990, α=[0.061716, 0.011964, 0.010102], gap_angle=0.001861, detD=[-70.73145835136914, -70.67184403259692], steps=1376, 4 stages PASS (K/r 1.266e-05, T/2 9.879e-06), radius=1e-32 chain_width=1e-27, independent ① PASS (3096 steps, K/r 1.108e-03).
- CERTIFIED O_13(0.9) (`o13_m09`): m3=0.9, T=19.003137044645934, α=[0.422207, 0.160343, 0.105474], gap_angle=0.003953, detD=[-514.491560572287, -506.87155504663843], steps=2593, 4 stages PASS (K/r 2.595e-07, T/2 1.718e-07), radius=1e-26 chain_width=1e-21, independent ① PASS (3007 steps, K/r 1.326e-03).
- CERTIFIED O_2(1.8) (`o2_m18`): m3=1.8, T=10.370443512281786, α=[0.487752, 0.078353, 0.012824], gap_angle=0.001153, detD=[-55.47375775083387, -49.0290428022989], steps=2134, 4 stages PASS (K/r 4.869e-06, T/2 2.777e-07), radius=1e-33 chain_width=1e-27, independent ① PASS (6809 steps, K/r 3.504e-08).
- Parameter notes: o5_m12 r=1e-32 (S6(K) containment at default 1e-33 failed in the independent verifier); o13_m09 r=1e-26, chain_width=1e-21, independent width/eps 3e-22; o2_m18 default r=1e-33, chain_width=1e-27, independent width/eps 1e-27 (no retuning).
- Compared with arXiv:2612.37210v1 (Chen et al., Dec 2026): equal-mass 185-row recheck vs unequal-mass disjoint batch 2; clean-room CosmoSpace pipeline.
