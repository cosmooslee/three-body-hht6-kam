# Release Notes v1.8.0 (2026-12-25, prep)

- Batch 3 of disjoint unequal-mass spatial (3D) Li–Liao orbits: 3 additional certified orbits (6 of 19 certified cumulatively, 13 pending).
- CERTIFIED O_4(1.5) (`o4_m15`): m3=1.5, T=18.396708305618302, α=[0.465992, 0.177273, 0.025718], gap_angle=0.002189, detD=[-56.670079282225, -19.03287827104412], steps=3467, 4 stages PASS (K/r 4.186e-05, T/2 1.531e-05), radius=1e-33 chain_width=1e-27, independent ① PASS (9324 steps, K/r 1.418e-05).
- CERTIFIED O_20(1.7) (`o20_m17`): m3=1.7, T=29.027743841316564, α=[0.428872, 0.249562, 0.129694], gap_angle=0.001751, detD=[-288.9764800687969, -288.9574975051343], steps=4340, 4 stages PASS (K/r 3.036e-05, T/2 1.632e-05), radius=1e-33 chain_width=1e-27, independent ① PASS (6229 steps, K/r 3.134e-08).
- CERTIFIED O_17(1.6) (`o17_m16`): m3=1.6, T=28.104638296412710, α=[0.478431, 0.089614, 0.003778], gap_angle=0.003778, detD=[-129.1371073081834, -129.10479676471797], steps=4424, 4 stages PASS (K/r 3.749e-03, T/2 2.043e-03), radius=1e-33 chain_width=1e-27, independent ① PASS (7090 steps, K/r 2.711e-06).
- Parameter notes: all three use the default box radius 1e-33 / chain width 1e-27 / independent width=eps 1e-27. o20_m17 and o17_m16 independent stage-1 plans were resplit with resplit_indep.py (6,020→6,229 and 6,861→7,090 steps) before the independent PASS; o4_m15 passed with no retuning.
- Compared with arXiv:2612.37210v1 (Chen et al., Dec 2026): equal-mass 185-row recheck vs unequal-mass disjoint batch 3; clean-room CosmoSpace pipeline.
