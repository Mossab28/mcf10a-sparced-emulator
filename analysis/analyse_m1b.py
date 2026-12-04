"""human15 M1b judge (written 2026-12-03 ~19:20 Paris, after the M1 FAIL, BEFORE any M1b cell).
M1 failed ONLY on the death tolerance of two trametinib arms (|dead exact - emu| 0.175 and 0.125 > 0.10, Fisher not
rejected, 0 of 55 tests rejected); with 40 cells per side the SE of a difference of two death fractions near 0.5 is
~0.11, so the 0.10 bar was below the judge's own noise (lesson: measure real-vs-real first). M1 stays FAIL.
M1b re-tests the three trametinib arms with 100 start cells per engine and a real-vs-real ceiling:
  exact  = 30 s engine, seed 15100000+i;  exactB = 30 s engine, seed 15200000+i;  emu = emulator, seed 15100000+i.
Per arm, same statistics as analyse_m1.py (Mann-Whitney n_div, Fisher dead, KS ppERK/ppAKT, KS t_first_div).
  main    = exact vs emu, all tests of the 3 arms in one Bonferroni family at alpha 0.01.
  ceiling = exact vs exactB, same statistics (reported, and used only to decide UNRESOLVED).
PASS       = main: no test rejected AND every arm |d n_div| <= 0.25 AND |d dead| <= 0.10.
UNRESOLVED = main: no test rejected, an arm misses a tolerance, AND the ceiling also misses a tolerance in some arm
             (two runs of the exact engine are not within the bar either: the bar is below the noise at n = 100).
FAIL       = anything else.
usage: analyse_m1b.py RES_DIR OUT.json   (RES_DIR/<arm>__<exact|exactB|emu>/startNN.npz)"""
import json, os, sys, glob
import numpy as np
from scipy.stats import mannwhitneyu, fisher_exact, ks_2samp
from scipy.signal import find_peaks
RES, OUT = sys.argv[1:3]
ALPHA = 0.01; DIV_TOL = 0.25; DEAD_TOL = 0.10
ARMS = ['trame_d10n', 'trame_d100n', 'trame_d1u']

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
        late = t >= max(0, t[-1] - 36 * 3600)
        out.append({'n_div': nd, 't1': t1, 'dead': float(z['dead_at']) >= 0,
                    'erk': float(np.mean(x[late, n.index('ppERK')])), 'akt': float(np.mean(x[late, n.index('ppAKT')])),
                    'wall': float(z['wall'])})
    return out

def compare(E, M):
    v = lambda C, k: np.array([c[k] for c in C], float)
    r = {'n': [len(E), len(M)], 'n_div': [float(v(E, 'n_div').mean()), float(v(M, 'n_div').mean())],
         'dead': [float(v(E, 'dead').mean()), float(v(M, 'dead').mean())],
         'ppERK': [float(np.median(v(E, 'erk'))), float(np.median(v(M, 'erk')))],
         'ppAKT': [float(np.median(v(E, 'akt'))), float(np.median(v(M, 'akt')))],
         'wall': [float(v(E, 'wall').sum()), float(v(M, 'wall').sum())]}
    p = {}; ne, nm = v(E, 'n_div'), v(M, 'n_div')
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
    return r

main, ceil, tests = {}, {}, []
D = {a: {e: load(os.path.join(RES, f'{a}__{e}')) for e in ('exact', 'exactB', 'emu')} for a in ARMS}
complete = all(len(D[a][e]) >= 90 for a in ARMS for e in D[a])
for a in ARMS:
    main[a] = compare(D[a]['exact'], D[a]['emu']); ceil[a] = compare(D[a]['exact'], D[a]['exactB'])
    tests += [(a, k, pv) for k, pv in main[a]['p'].items()]
bar = ALPHA / len(tests)
rej = [(a, k, pv) for a, k, pv in tests if pv <= bar]
tol_main = [a for a in ARMS if not (main[a]['div_ok'] and main[a]['dead_ok'])]
tol_ceil = [a for a in ARMS if not (ceil[a]['div_ok'] and ceil[a]['dead_ok'])]
def pooled(eng):
    d0 = np.array([c['dead'] for a in ARMS for c in D[a]['exact']], float)
    d1 = np.array([c['dead'] for a in ARMS for c in D[a][eng]], float)
    diff = d1.mean() - d0.mean(); se = np.sqrt(d0.var() / len(d0) + d1.var() / len(d1))
    return [float(diff), float(diff - 1.96 * se), float(diff + 1.96 * se)]
if not complete:
    verdict = 'FAIL'
elif not rej and not tol_main:
    verdict = 'PASS'
elif not rej and tol_ceil:
    verdict = 'UNRESOLVED'
else:
    verdict = 'FAIL'
we = sum(main[a]['wall'][0] for a in ARMS); wm = sum(main[a]['wall'][1] for a in ARMS)
res = {'main_exact_vs_emu': main, 'ceiling_exact_vs_exactB': ceil, 'n_tests': len(tests), 'bonferroni_bar': bar,
       'rejected': rej, 'tolerance_fail_main': tol_main, 'tolerance_fail_ceiling': tol_ceil,
       'pooled_dead_diff_emu_minus_exact_ci95': pooled('emu'), 'pooled_dead_diff_exactB_minus_exact_ci95': pooled('exactB'),
       'cpu_ratio': we / wm if wm else None, 'complete': complete, 'verdict': verdict}
json.dump(res, open(OUT, 'w'), indent=1)
for a in ARMS:
    m, c = main[a], ceil[a]
    print(f"{a:12s} n {m['n']} | emu: div {m['n_div'][0]:.2f}/{m['n_div'][1]:.2f} dead {m['dead'][0]:.2f}/{m['dead'][1]:.2f} "
          f"min p {min(m['p'].values()):.3g} | exactB: div {c['n_div'][1]:.2f} dead {c['dead'][1]:.2f}")
print('pooled d dead emu-exact', res['pooled_dead_diff_emu_minus_exact_ci95'], '| exactB-exact', res['pooled_dead_diff_exactB_minus_exact_ci95'])
print('CPU ratio', res['cpu_ratio'], '| rejected', rej, '| tol main', tol_main, '| tol ceiling', tol_ceil)
print('VERDICT', verdict)
