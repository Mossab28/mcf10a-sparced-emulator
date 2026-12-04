"""Figures of the human15 preprint, from the committed verdict files only (no simulation).
usage: make_figs.py   (run from anywhere; writes fig_*.pdf next to this file)"""
import json, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, '..')
m1b = json.load(open(os.path.join(R, 'verdict_m1b.json')))
post = json.load(open(os.path.join(R, 'verdict_m2_niepel_posthoc.json')))
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})

# Figure 1: M1b fidelity, emulator vs exact vs second exact run (ceiling)
arms = ['trame_d10n', 'trame_d100n', 'trame_d1u']; lab = ['10 nM', '100 nM', '1 µM']
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.2))
x = np.arange(3); w = 0.26
for j, (key, title) in enumerate([('dead', 'Fraction of start cells dead'), ('n_div', 'Divisions per start cell')]):
    ex = [m1b['main_exact_vs_emu'][a][key][0] for a in arms]
    em = [m1b['main_exact_vs_emu'][a][key][1] for a in arms]
    eb = [m1b['ceiling_exact_vs_exactB'][a][key][1] for a in arms]
    se = [np.sqrt(v * (1 - v) / 100) if key == 'dead' else 0 for v in ex]
    ax[j].bar(x - w, ex, w, label='exact (seed set A)', color='0.35')
    ax[j].bar(x, eb, w, label='exact (seed set B)', color='0.7')
    ax[j].bar(x + w, em, w, label='emulator (seed set A)', color='tab:orange')
    if key == 'dead':
        ax[j].errorbar(x - w, ex, yerr=se, fmt='none', ecolor='k', capsize=2, lw=0.7)
    ax[j].set_xticks(x); ax[j].set_xticklabels(lab); ax[j].set_title(title); ax[j].set_ylim(0, 0.85)
    ax[j].set_xlabel('trametinib')
ax[0].legend(frameon=False, fontsize=6.5, loc='upper left')
wall = [m1b['main_exact_vs_emu'][a]['wall'] for a in arms]
ax[2].bar(x - 0.18, [v[0] / 3600 for v in wall], 0.36, color='0.35', label='exact')
ax[2].bar(x + 0.18, [v[1] / 3600 for v in wall], 0.36, color='tab:orange', label='emulator')
ax[2].set_xticks(x); ax[2].set_xticklabels(lab); ax[2].set_title('CPU-hours per 100 cells, 75 h')
ax[2].set_xlabel('trametinib'); ax[2].legend(frameon=False, fontsize=6.5)
for i, v in enumerate(wall):
    ax[2].text(i, v[0] / 3600 + 1, f'{v[0] / v[1]:.1f}x', ha='center', fontsize=6.5)
fig.tight_layout(); fig.savefig(os.path.join(H, 'fig_fidelity.pdf'))

# Figure 2: GR at 72 h, emulator population vs the two public lab references
names = [('palbo', 'Palbociclib'), ('nerat', 'Neratinib'), ('trame', 'Trametinib'), ('alpel', 'Alpelisib')]
fig, ax = plt.subplots(1, 4, figsize=(7.0, 2.4), sharey=True)
for k, (s, n) in enumerate(names):
    rows = post[s]; d = [r['dose_uM'] for r in rows]
    ax[k].plot(d, [r['gr_sim'] for r in rows], 'o-', color='tab:orange', ms=3, label='simulation (emulator)')
    dl = [(r['dose_uM'], r['gr_lab']) for r in rows if r['gr_lab'] is not None]
    ax[k].plot(*zip(*dl), 's--', color='tab:blue', ms=3, label='lab: Niepel 2019 multi-center median')
    dn = [(r['dose_uM'], r['gr_lab_lincs']) for r in rows if r['gr_lab_lincs'] is not None]
    ax[k].plot(*zip(*dn), '^:', color='0.4', ms=3, label='lab: LINCS 20309-20311')
    ax[k].set_xscale('log'); ax[k].set_title(n); ax[k].axhline(0, color='0.8', lw=0.6)
    ax[k].set_xlabel('dose (µM)'); ax[k].set_ylim(-0.2, 1.1)
ax[0].set_ylabel('GR value at 72 h')
h, l = ax[0].get_legend_handles_labels()
fig.legend(h, l, frameon=False, fontsize=7, loc='lower center', ncol=3)
fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(os.path.join(H, 'fig_gr.pdf'))
print('ok')
