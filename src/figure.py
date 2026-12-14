"""results/fig_limits.png: best X95 and X_det per planet (primary variant), by gas."""
import os, csv
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
H = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
L = list(csv.DictReader(open(os.path.join(H, 'results', 'limits_by_planet.csv'))))
G = ['NO2', 'CFC11', 'CFC12', 'CF4', 'NF3', 'SF6']
NAME = {'NO2': 'NO$_2$', 'CFC11': 'CFC-11', 'CFC12': 'CFC-12', 'CF4': 'CF$_4$', 'NF3': 'NF$_3$', 'SF6': 'SF$_6$'}
EARTH = {'CFC11': 226.2e-12, 'CFC12': 503.1e-12, 'CF4': 85.5e-12, 'SF6': 9.95e-12, 'NF3': 2.05e-12}
fig, axs = plt.subplots(2, 3, figsize=(13, 7.5), sharey=True)
for ax, g in zip(axs.flat, G):
    P = [r for r in L if r['gas'] == g and r['primary'] == 'True' and r['best_logX95']]
    T = np.array([float(r['T_K']) for r in P]); x = np.array([float(r['best_logX95']) for r in P])
    rocky = np.array([float(r['Rp_e']) < 1.8 for r in P])
    ax.scatter(T[~rocky], x[~rocky], s=18, c='#3b6ea8', label='H$_2$ envelope (R$_p$ ≥ 1.8 R$_⊕$)')
    ax.scatter(T[rocky], x[rocky], s=22, marker='s', c='#c0603a', label='N$_2$ atmosphere (R$_p$ < 1.8 R$_⊕$)')
    if g in EARTH:
        ax.axhline(np.log10(EARTH[g]), color='k', lw=0.8, ls=':', label='Earth today (2019)')
    ax.set_title('%s  (%d planets)' % (NAME[g], len(P))); ax.set_xlabel('equilibrium temperature (K)')
    ax.set_ylim(-12.2, -0.8); ax.grid(alpha=0.3)
for ax in axs[:, 0]:
    ax.set_ylabel('log$_{10}$ X$_{95}$ (volume mixing ratio)')
axs[0, 1].legend(fontsize=8, loc='upper left')
fig.suptitle('95% upper limits per planet from public JWST spectra (primary model, cloud deck 0.1 bar)', fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(H, 'results', 'fig_limits.png'), dpi=130)
print('ok')
