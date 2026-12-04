"""human15 M1 job list. Stage A (one line per start cell): 48 h starvation then gen0 EGF 3.308 + INS 1721.76 for a
random duration U(0,48) h (= their uniformly random time point of gen0), exact engine -> start state.
Stage B: from each start state, 72 h with drug, exact (ts 30) and emulator (sched 7200:150,300 sub 30), SAME seed.
usage: m1_jobs.py OUT_A OUT_B"""
import sys, numpy as np
outA, outB = sys.argv[1:3]
N = 40; NA = 100; SEED0 = 15000000   # stage A makes 100 start cells (M2 reuses them), M1 uses the first 40
rng = np.random.default_rng(20261203)
g0h = np.maximum(np.round(rng.uniform(0, 48, NA) * 3600 / 300), 1) * 300 / 3600   # 300 s grid, >= 300 s
with open(outA, 'w') as f:
    for i in range(NA):
        f.write(f"start{i:02d} {SEED0 + i} {g0h[i]:.6f}\n")
ARMS = [('ctrl', '', 0.0)] + [(f'{d}_{lab}', f'{d}_EC', c) for d in ('trame', 'alpel', 'palbo', 'nerat')
                              for lab, c in (('d10n', 10.0), ('d100n', 100.0), ('d1u', 1000.0))]
with open(outB, 'w') as f:
    for arm, sp, nm in ARMS:
        for eng in ('exact', 'emu'):
            for i in range(N):
                f.write(f"{arm} {eng} start{i:02d} {SEED0 + 1000 + i} {sp or '-'} {nm}\n")
print(NA, 'start cells (M1 uses', N, ');', len(ARMS), 'arms x 2 engines x', N, '=', len(ARMS) * 2 * N, 'stage-B jobs')
