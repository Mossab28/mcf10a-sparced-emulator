"""human15 M2 judge, written before any M2 cell: did we reproduce Mutsuddy et al. 2025's four written findings?
usage: analyse_m2.py M2.json LINCS_DIR OUT.json
Simulated GR at 72 h per arm: GR = 2^(log2(N72/N0) / log2(Nctrl72/N0)) - 1 (Hafner 2016), N from the lineage
counts of m2_pop.py (N0 = cells alive at t = 0). Lab GR = human4's measured() on LINCS MCF10A 20309-20311 (72 h,
mean of all wells of the 3 replicates), log-linearly interpolated to the simulated doses inside the measured
range (outside: not used). This is NOT a blind test: these lab values were read in human4.
Checks (PLAN15.md, from the authors' sentences):
  R1 palbociclib: sim GR <= 0.1 at every simulated dose >= 0.1 uM (their 'complete cytostasis above 0.1 uM'); lab
     reported, not required (fixed 2026-12-03 ~14:05 before any M2 cell: the first wording also required lab >= 0.5,
     which LINCS violates at 10 uM (0.28), so R1 could never pass whatever the simulation).
  R2 neratinib : sim GR - lab GR >= 0.3 at the two highest simulated doses with lab values.
  R3 trametinib: |sim - lab| <= 0.25 at a majority of doses with lab values.
  R4 alpelisib : sim GR >= 0.5 at a majority of simulated doses.
REPRODUCED = 4 of 4."""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'human4'))
import analyse as H4   # human4 judge, unchanged: doses() and measured()
m2, lincs, out = sys.argv[1:4]
S = json.load(open(m2))['summary']
def n_at(arm, h):
    t = np.array(S[arm]['t_h']); n = np.array(S[arm]['n']); return float(np.interp(h, t, n))
N0c, N72c = n_at('ctrl', 0), n_at('ctrl', 72)
def gr(arm):
    N0, N72 = n_at(arm, 0), n_at(arm, 72)
    if N72 <= 0: return -1.0
    return float(2 ** (np.log2(N72 / N0) / np.log2(N72c / N0c)) - 1)
NAME = {'trame': 'trametinib', 'alpel': 'alpelisib', 'palbo': 'palbociclib', 'nerat': 'neratinib'}
grid = H4.doses(lincs); lab, _ = H4.measured(lincs, grid)
res = {'ctrl': {'N0': N0c, 'N72': N72c, 'doublings': float(np.log2(N72c / N0c))}}
for short, name in NAME.items():
    ld = np.array(sorted(grid[name])); lv = np.array([lab[(name, c)][0] for c in ld])
    rows = []
    for arm in S:
        if not arm.startswith(short + '_'): continue
        c = float(arm.split('_')[1])
        lg = float(np.interp(np.log10(c), np.log10(ld), lv)) if ld[0] <= c <= ld[-1] else None
        rows.append({'dose_uM': c, 'gr_sim': gr(arm), 'gr_lab': lg, 'N72': n_at(arm, 72)})
    res[short] = sorted(rows, key=lambda r: r['dose_uM'])
def withlab(k): return [r for r in res[k] if r['gr_lab'] is not None]
p = [r for r in res['palbo'] if r['dose_uM'] >= 0.1]
R1 = bool(p) and all(r['gr_sim'] <= 0.1 for r in p)
n2 = withlab('nerat')[-2:]
R2 = len(n2) == 2 and all(r['gr_sim'] - r['gr_lab'] >= 0.3 for r in n2)
t3 = withlab('trame')
R3 = bool(t3) and sum(abs(r['gr_sim'] - r['gr_lab']) <= 0.25 for r in t3) > len(t3) / 2
a4 = res['alpel']
R4 = bool(a4) and sum(r['gr_sim'] >= 0.5 for r in a4) > len(a4) / 2
res['checks'] = {'R1_palbociclib_overpredicted': R1, 'R2_neratinib_underpredicted': R2,
                 'R3_trametinib_agrees': R3, 'R4_alpelisib_weak': R4}
res['verdict'] = 'REPRODUCED' if all(res['checks'].values()) else 'NOT REPRODUCED -- ' + ', '.join(k for k, v in res['checks'].items() if not v)
json.dump(res, open(out, 'w'), indent=1)
print('control doublings in 72 h:', round(res['ctrl']['doublings'], 2))
for k in NAME:
    print(k, ' '.join(f"{r['dose_uM']:g}:{r['gr_sim']:+.2f}/{'' if r['gr_lab'] is None else format(r['gr_lab'], '+.2f')}" for r in res[k]))
print(res['checks']); print('VERDICT', res['verdict'])
