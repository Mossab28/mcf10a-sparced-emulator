#!/usr/bin/env python3
"""human15 M2: LinResSims lineage-resolved dose response (Mutsuddy et al. 2025, cellpop.py) driven by run_linres.py.

Same protocol as their cellpop.py, re-implemented around our engine (their code needs MPI and their AMICI build):
  start states (stage A of M1: 48 h starvation -> gen0 EGF 3.308 + INS 1721.76 nM for a uniformly random duration),
  gen1 = start state + drug at t = 0, simulated TH = 75 h (exp_time 72 + timespan_over 3);
  division = first Mb peak > 30 nM followed by a trough < 2 nM (for gen1 the last 16 h of gen0 Mb are prepended and
  only troughs at t > 0 count, as their tneg_hours); a cell dead at the division point (cPARP/PARP >= 1) does not
  divide; both daughters start from the mother's state at the division point (fresh gene draw), for TH - t_div;
  death: the engine stops at cPARP > PARP and the cell leaves the count at that time (their pop_dyn removes it then).
Seeds depend on (start cell, lineage path) only, not on drug or dose: common random numbers across the dose grid.
usage: m2_pop.py ARMS.txt STARTS_DIR OUT_DIR ENGINE(emu|exact) NPROC
ARMS.txt lines: <arm> <drug species or -> <dose nM>"""
import json, os, subprocess, sys, zlib, time
from concurrent.futures import ProcessPoolExecutor, FIRST_COMPLETED, wait
import numpy as np
from scipy.signal import find_peaks

TH = 75.0; TNEG = 16.0; MB_PEAK = 30.0; MB_TR = 2.0
HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


def first_division(mb, t, t_min):
    """index of the first trough < MB_TR after a peak > MB_PEAK, with t[index] > t_min; None if none."""
    p, _ = find_peaks(mb, height=MB_PEAK)
    b = (np.diff(np.sign(np.diff(mb))) > 0).nonzero()[0] + 1
    if len(b):
        b = b[mb[b] < MB_TR]
    for pk in p:
        nxt = b[b > pk]
        nxt = nxt[t[nxt] > t_min] if len(nxt) else nxt
        if len(nxt):
            return int(nxt[0])
    return None


def run_segment(job):
    """job: dict(arm, path, x0, hours, seed, drug, dose, t0, hist, engine, out_dir). Returns a result dict."""
    out = os.path.join(job['tmp'], f"{job['arm']}.{job['path']}.npz")
    xout = os.path.join(job['tmp'], f"{job['arm']}.{job['path']}.x.npz")
    cmd = [PY, os.path.join(HERE, 'run_linres.py'), '--seed', str(job['seed']), '--hours', f"{job['hours']:.6f}",
           '--x0', job['x0'], '--every', '300', '--out', out]
    if job['drug'] != '-':
        cmd += ['--drug', job['drug'], '--dose_nm', str(job['dose'])]
    if job['engine'] == 'emu':
        cmd += ['--sched', '7200:150,300', '--sub', '30']
    r = subprocess.run(cmd, capture_output=True, text=True)
    res = {'arm': job['arm'], 'path': job['path'], 't0': job['t0'], 'ok': r.returncode == 0}
    if r.returncode != 0 or not os.path.exists(out):
        res['err'] = (r.stderr or r.stdout)[-400:]
        return res
    z = np.load(out); names = [str(v) for v in z['names']]; x = z['x']; t = z['t'].astype(float)
    mb = x[:, names.index('Mb')].astype(float)
    dead_at = float(z['dead_at'])
    res['wall'] = float(z['wall'])
    if job['hist'] is not None:   # gen1: prepend the last TNEG h of gen0 Mb (times < 0)
        ht, hm = job['hist']
        tt = np.concatenate([ht, t]); mm = np.concatenate([hm, mb])
        k = first_division(mm, tt, 0.0)
        k = None if k is None else k - len(ht)
    else:
        k = first_division(mb, t, 0.0)
    if k is not None and (dead_at < 0 or t[k] < dead_at):
        xa = x[k].astype(float)
        if xa[names.index('cPARP')] / max(xa[names.index('PARP')], 1e-300) < 1.0:
            res['div_t'] = float(t[k]) / 3600
            np.savez(xout, x=xa)
            res['xdiv'] = xout
    res['end_t'] = res.get('div_t', (dead_at / 3600) if dead_at >= 0 else float(t[-1]) / 3600)
    res['dead'] = ('div_t' not in res) and dead_at >= 0
    os.remove(out)
    return res


def main():
    arms_f, starts, outd, engine, nproc = sys.argv[1:6]; nproc = int(nproc)
    os.makedirs(outd, exist_ok=True); tmp = os.path.join(outd, 'tmp'); os.makedirs(tmp, exist_ok=True)
    arms = [l.split() for l in open(arms_f) if l.strip()]
    cells = sorted(f[:-4] for f in os.listdir(starts) if f.startswith('start') and f.endswith('.npz') and '.' not in f[:-4])
    hist = {}
    for c in cells:
        g = os.path.join(starts, f'{c}.g0mb.npz')
        if os.path.exists(g):
            z = np.load(g); tt = z['t'].astype(float); keep = (tt >= tt[-1] - TNEG * 3600) & (tt < tt[-1])
            hist[c] = (tt[keep] - tt[-1], z['mb'][keep].astype(float))   # gen0's last state IS gen1's t = 0
        else:
            hist[c] = (np.zeros(0), np.zeros(0))
    pending, segs = [], {a[0]: [] for a in arms}
    for arm, drug, dose in arms:
        for c in cells:
            pending.append({'arm': arm, 'path': c, 'x0': os.path.join(starts, f'{c}.npz'), 'hours': TH,
                            'seed': 16000000 + int(c[5:]) * 1000, 'drug': drug, 'dose': float(dose), 't0': 0.0,
                            'hist': hist[c], 'engine': engine, 'tmp': tmp})
    t_start = time.time(); nseg = 0
    with ProcessPoolExecutor(nproc) as ex:
        futs = {ex.submit(run_segment, j): j for j in pending}
        while futs:
            done, _ = wait(futs, return_when=FIRST_COMPLETED)
            for f in done:
                j = futs.pop(f); r = f.result(); nseg += 1
                segs[r['arm']].append({k: r[k] for k in r if k not in ('xdiv',)})
                if r.get('div_t') is not None:
                    t_div = j['t0'] + r['div_t']; left = TH - t_div
                    if left > 0.25:
                        for d in ('a', 'b'):
                            p = j['path'] + d
                            nj = dict(j, path=p, x0=r['xdiv'], hours=round(left * 12) / 12, t0=t_div, hist=None,
                                      drug='-', dose=0.0,
                                      seed=16000000 + (zlib.crc32(p.encode()) % 900000) * 17 % 10**8)
                            futs[ex.submit(run_segment, nj)] = nj
                if nseg % 200 == 0:
                    print(f"M2 segments {nseg} running {len(futs)} {time.time() - t_start:.0f}s", flush=True)
    summary = {}
    for arm, S in segs.items():
        tg = np.arange(0, 72.01, 0.25); n = np.zeros(len(tg))
        for s in S:
            if not s['ok']:
                continue
            # alive on [t0, t0 + end_t): end = division (daughters take over), death, or the end of the run (75 h)
            n += (tg >= s['t0']) & (tg < s['t0'] + s['end_t'])
        summary[arm] = {'t_h': tg.tolist(), 'n': n.tolist(), 'n_segments': len(S),
                        'n_failed': sum(1 for s in S if not s['ok']), 'cpu_s': sum(s.get('wall', 0) for s in S),
                        'n_divisions': sum(1 for s in S if s.get('div_t') is not None),
                        'n_deaths': sum(1 for s in S if s.get('dead'))}
        print(f"M2 {arm}: N(0)={n[0]:.0f} N(72)={n[-1]:.0f} segs {len(S)} fail {summary[arm]['n_failed']} "
              f"cpu {summary[arm]['cpu_s']:.0f}s", flush=True)
    json.dump({'segments': segs, 'summary': summary, 'engine': engine}, open(os.path.join(outd, 'm2.json'), 'w'))


if __name__ == '__main__':
    main()
