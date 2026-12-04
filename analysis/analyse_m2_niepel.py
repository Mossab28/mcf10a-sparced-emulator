"""human15 M2, POST-HOC secondary analysis (written 2026-12-04 after the M2 verdict; not pre-registered).
usage: analyse_m2_niepel.py VERDICT_M2.json GRVALUES_MERGED.csv OUT.json
Same simulated GR and same four rules (R1-R4) as analyse_m2.py, only the lab reference changes: instead of LINCS
20309-20311, the multi-center MCF10A data of Niepel et al. 2019 (Cell Syst; labsyspharm/MCF10A_DR_reproducibility,
grvalues_merged.csv), which is the reference Mutsuddy et al. 2025 plot in their figure 2d-g (LinResSims
jupyter_notebooks/figure_2defg.ipynb: all centers pooled, rows matched to a simulated dose with abs_tol 1e-4 uM,
median). We copy that matching rule exactly. The pre-registered M2 verdict (verdict_m2.json) is NOT changed by this."""
import csv, json, sys
import numpy as np
vm2, merged, out = sys.argv[1:4]
V = json.load(open(vm2))
rows = list(csv.DictReader(open(merged)))
NAME = {'trame': 'Trametinib', 'alpel': 'Alpelisib', 'palbo': 'Palbociclib', 'nerat': 'Neratinib'}
def lab(name, c):
    v = [float(r['GRvalue']) for r in rows if r['agent'].split('/')[0] == name
         and abs(float(r['concentration']) - c) <= 1e-4 and r['GRvalue'] not in ('', 'nan')]
    return (float(np.median(v)), len(v)) if v else (None, 0)
res = {'ctrl': V['ctrl'], 'note': 'post-hoc; lab = Niepel 2019 multi-center median, Mutsuddy figure-2 matching'}
for short, name in NAME.items():
    res[short] = []
    for r in V[short]:
        g, n = lab(name, r['dose_uM'])
        res[short].append({'dose_uM': r['dose_uM'], 'gr_sim': r['gr_sim'], 'gr_lab': g, 'n_lab': n,
                           'gr_lab_lincs': r['gr_lab']})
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
res['verdict_posthoc'] = 'REPRODUCED' if all(res['checks'].values()) else 'NOT REPRODUCED -- ' + ', '.join(k for k, v in res['checks'].items() if not v)
json.dump(res, open(out, 'w'), indent=1)
for k in NAME:
    print(k, ' '.join(f"{r['dose_uM']:g}:{r['gr_sim']:+.2f}/{'-' if r['gr_lab'] is None else format(r['gr_lab'], '+.2f')}(n{r['n_lab']})" for r in res[k]))
print(res['checks']); print('POST-HOC VERDICT', res['verdict_posthoc'])
