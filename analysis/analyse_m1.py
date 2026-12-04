"""human15 M1 judge: is the emulator (sched 7200:150,300 sub 30) still faithful to the exact 30 s engine once the
LinResSims drug reactions are in the model? Written before any M1 cell.
usage: analyse_m1.py RES_DIR OUT.json   (RES_DIR/<arm>__<exact|emu>/startNN.npz, reduced by reduce.py)
Per arm (13), exact vs emulator, 40 vs 40 cells from the SAME 40 start states:
  n_div (LinResSims rule: Mb peak > 30 nM then first trough < 2 nM)  -> Mann-Whitney U
  dead (cPARP > PARP before 72 h)                                    -> Fisher exact
  mean ppERK, mean ppAKT over the last 36 h                          -> KS 2-sample
  time of first division (dividers only, if >= 10 per side)          -> KS 2-sample
Family: all tests of all arms, Bonferroni at alpha 0.01. PASS = no test rejected AND, per arm, |mean n_div exact -
mean n_div emu| <= 0.25 AND |dead frac diff| <= 0.10. Effect sizes always reported. CPU ratio = sum exact wall /
sum emu wall."""
import json, os, sys, glob
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact, ks_2samp
from scipy.signal import find_peaks
RES, OUT = sys.argv[1:3]
ALPHA = 0.01; DIV_TOL = 0.25; DEAD_TOL = 0.10

def ndiv_first(mb, t):
    p, _ = find_peaks(mb, height=30.0)
    b = (np.diff(np.sign(np.diff(mb))) > 0).nonzero()[0] + 1
    b = b[mb[b] < 2.0] if len(b) else b
    dps = []
    for pk in p:
        nxt = b[b > pk]
        if len(nxt) and (not dps or nxt[0] != dps[-1]):
            dps.append(int(nxt[0]))
    return len(dps), (float(t[dps[0]]) / 3600 if dps else np.nan)

def load(d):
    out = []
    for f in sorted(glob.glob(os.path.join(d, 'start*.npz'))):
        z = np.load(f); n = [str(v) for v in z['names']]; x = z['x'].astype(float); t = z['t'].astype(float)
        nd, t1 = ndiv_first(x[:, n.index('Mb')], t)
        late = t >= t[-1] - 36 * 3600 if float(z['dead_at']) < 0 else t >= max(0, t[-1] - 36 * 3600)
        out.append({'cell': os.path.basename(f)[:-4], 'n_div': nd, 't1': t1, 'dead': float(z['dead_at']) >= 0,
                    'erk': float(np.mean(x[late, n.index('ppERK')])), 'akt': float(np.mean(x[late, n.index('ppAKT')])),
                    'wall': float(z['wall'])})
    return out

arms = sorted({os.path.basename(p).split('__')[0] for p in glob.glob(os.path.join(RES, '*__exact'))})
rows, tests = {}, []
for a in arms:
    E, M = load(os.path.join(RES, f'{a}__exact')), load(os.path.join(RES, f'{a}__emu'))
    if not E or not M:
        rows[a] = {'missing': True}; continue
    v = lambda C, k: np.array([c[k] for c in C], float)
    r = {'n': [len(E), len(M)],
         'n_div': [float(v(E, 'n_div').mean()), float(v(M, 'n_div').mean())],
         'dead': [float(v(E, 'dead').mean()), float(v(M, 'dead').mean())],
         'ppERK': [float(np.median(v(E, 'erk'))), float(np.median(v(M, 'erk')))],
         'ppAKT': [float(np.median(v(E, 'akt'))), float(np.median(v(M, 'akt')))],
         'wall': [float(v(E, 'wall').sum()), float(v(M, 'wall').sum())]}
    p = {}
    ne, nm = v(E, 'n_div'), v(M, 'n_div')
    p['n_div'] = 1.0 if np.all(ne == ne[0]) and np.all(nm == ne[0]) else float(mannwhitneyu(ne, nm).pvalue)
    de, dm = int(v(E, 'dead').sum()), int(v(M, 'dead').sum())
    p['dead'] = float(fisher_exact([[de, len(E) - de], [dm, len(M) - dm]])[1])
    p['ppERK'] = float(ks_2samp(v(E, 'erk'), v(M, 'erk')).pvalue)
    p['ppAKT'] = float(ks_2samp(v(E, 'akt'), v(M, 'akt')).pvalue)
    te, tm = v(E, 't1'), v(M, 't1'); te, tm = te[~np.isnan(te)], tm[~np.isnan(tm)]
    if len(te) >= 10 and len(tm) >= 10:
        p['t_first_div'] = float(ks_2samp(te, tm).pvalue)
    r['p'] = p
    r['div_ok'] = abs(r['n_div'][0] - r['n_div'][1]) <= DIV_TOL
    r['dead_ok'] = abs(r['dead'][0] - r['dead'][1]) <= DEAD_TOL
    rows[a] = r; tests += [(a, k, pv) for k, pv in p.items()]
bar = ALPHA / max(1, len(tests))
rej = [(a, k, pv) for a, k, pv in tests if pv <= bar]
bad = [a for a, r in rows.items() if r.get('missing') or not (r['div_ok'] and r['dead_ok'])]
we = sum(r['wall'][0] for r in rows.values() if 'wall' in r); wm = sum(r['wall'][1] for r in rows.values() if 'wall' in r)
verdict = 'PASS' if not rej and not bad and len(arms) == 13 else 'FAIL'
res = {'arms': rows, 'n_tests': len(tests), 'bonferroni_bar': bar, 'rejected': rej, 'tolerance_fail': bad,
       'cpu_exact_s': we, 'cpu_emu_s': wm, 'cpu_ratio': (we / wm if wm else None), 'n_arms': len(arms),
       'verdict': verdict}
json.dump(res, open(OUT, 'w'), indent=1)
for a, r in rows.items():
    if 'p' in r:
        print(f"{a:12} div {r['n_div'][0]:.2f}/{r['n_div'][1]:.2f} dead {r['dead'][0]:.2f}/{r['dead'][1]:.2f} "
              f"min p {min(r['p'].values()):.3g}")
print('CPU ratio', res['cpu_ratio'], '| rejected', rej, '| tolerance', bad)
print('VERDICT', verdict)
