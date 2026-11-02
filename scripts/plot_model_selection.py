"""Model-selection figure: decision path of the automatic search on the two passive networks.
a, b  raw and penalized AIC of all 15 candidates, ordered by the final ranking (software export)
c, d  parameter correlation matrices of M13 and M14 on dataset B (software uncertainty routine)
Values are read from the software exports and the files in results/."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import csv
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from ecore_io import ROOT
from plotstyle import plt, FULL, MM, letter, save
from ecore_io import table

# tier membership as assigned by the software (Tier 0 no penalty, Tier 1 soft flags, Tier 2 HARD flags)
TIERS = {'A': {0: {'8', '7'}, 1: {'2'}},
         'B': {0: {'13', '8', '3', '7'}, 1: {'14', '6'}}}
BUILT = {'A': '7', 'B': '13'}
COL = {0: '#1f5fa8', 1: '#e08214', 2: '#7a7a7a'}
MRK = {0: 'o', 1: 's', 2: '^'}


def ranking(ds):
    h, rows = table(ds, 'Auto_Fit_Ranking')
    out = []
    for r in rows:
        d = dict(zip(h, r))
        m = str(d['Model']).split('.')[0]
        t = 0 if m in TIERS[ds][0] else (1 if m in TIERS[ds][1] else 2)
        out.append((int(d['Rank']), m, float(d['AIC']), float(d['AIC_penalized']), t))
    return sorted(out)


def dotplot(ax, ds, xlim, low_dy=2.2, sel_dx=0.10):
    rk = ranking(ds)
    n = len(rk)
    y = np.arange(n)[::-1]
    # tier bands
    for t in (0, 1, 2):
        ys = [yy for (r, m, a, p, tt), yy in zip(rk, y) if tt == t]
        if ys:
            ax.axhspan(min(ys) - 0.5, max(ys) + 0.5, color=COL[t], alpha=0.07, lw=0)
            ax.text(1.015, (min(ys) + max(ys)) / 2, f'T{t}', transform=ax.get_yaxis_transform(),
                    ha='left', va='center', fontsize=6.5, color=COL[t], fontweight='bold')
    lowest_raw = min(rk, key=lambda r: r[2])
    for (r, m, a, p, t), yy in zip(rk, y):
        if p - a > 0.05:
            ax.plot([a, p], [yy, yy], '-', color='0.55', lw=0.7, zorder=1)
        ax.plot(a, yy, MRK[t], mfc='white', mec=COL[t], ms=4.2, mew=0.9, zorder=2)
        ax.plot(p, yy, MRK[t], color=COL[t], ms=4.2, zorder=3)
    labels = [f'M{m}' + ('  (built)' if m == BUILT[ds] else '') for (r, m, a, p, t) in rk]
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    for tl, (r, m, a, p, t) in zip(ax.get_yticklabels(), rk):
        if m == BUILT[ds]:
            tl.set_fontweight('bold')
    ax.set_ylim(-0.7, n - 0.3)
    ax.set_xlim(*xlim)
    ax.set_xlabel('AIC or AIC$_\\mathrm{pen}$ (lower is better)')
    ax.tick_params(axis='y', length=0, pad=2)
    ax.grid(axis='x', alpha=0.25, lw=0.5)
    # annotations
    yl = y[[i for i, rr in enumerate(rk) if rr == lowest_raw][0]]
    ax.annotate('lowest raw AIC', xy=(lowest_raw[2], yl), xytext=(lowest_raw[2] + 0.06 * (xlim[1] - xlim[0]), yl + low_dy),
                fontsize=6.3, arrowprops=dict(arrowstyle='->', lw=0.6, color='k'), va='center')
    r1 = rk[0]
    ax.annotate('selected', xy=(r1[3], y[0]), xytext=(r1[3] + sel_dx * (xlim[1] - xlim[0]), y[0] - 0.05),
                fontsize=6.3, arrowprops=dict(arrowstyle='->', lw=0.6, color='k'), va='center',
                ha='left' if sel_dx > 0 else 'right')


def corr(ax, labels, path, solid=(), dotted=()):
    rows = list(csv.reader(open(path)))[1:]
    L = [[float(x) for x in row[1:i + 1]] for i, row in enumerate(rows)]
    n = len(labels)
    M = np.full((n - 1, n - 1), np.nan)          # strictly lower triangle: rows 2..n, columns 1..n-1
    for i in range(1, n):
        for j in range(i):
            M[i - 1, j] = L[i][j]
    im = ax.imshow(M, cmap='RdBu_r', vmin=-1, vmax=1)
    fs = 5.6 if n > 6 else 6.4
    for i in range(1, n):
        for j in range(i):
            v = L[i][j]
            ax.text(j, i - 1, f'{v:.2f}'.replace('-', '−'), ha='center', va='center', fontsize=fs,
                    color='white' if abs(v) > 0.7 else 'black')
    for (i, j) in solid:
        ax.add_patch(Rectangle((j - .5, i - 1.5), 1, 1, fill=False, lw=1.5, ec='k'))
    for (i, j) in dotted:
        ax.add_patch(Rectangle((j - .5, i - 1.5), 1, 1, fill=False, lw=1.2, ec='k', ls=':'))
    ax.set_xticks(range(n - 1))
    ax.set_xticklabels(labels[:-1])
    ax.set_yticks(range(n - 1))
    ax.set_yticklabels(labels[1:])
    ax.tick_params(length=0, pad=1.5)
    for sp in ax.spines.values():
        sp.set_visible(False)
    return im


fig = plt.figure(figsize=(FULL, 128 * MM))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.95], hspace=0.34, wspace=0.45,
                      left=0.105, right=0.935, top=0.965, bottom=0.075)
a = fig.add_subplot(gs[0, 0]); dotplot(a, 'A', (-1240, -905), low_dy=2.2, sel_dx=-0.10); letter(a, 'a', -0.2)
b = fig.add_subplot(gs[0, 1]); dotplot(b, 'B', (-1085, -440), low_dy=-1.8, sel_dx=0.10); letter(b, 'b', -0.2)
h = [Line2D([], [], ls='', marker='o', mfc='white', mec='0.3', ms=4.2, label='raw AIC'),
     Line2D([], [], ls='', marker='o', color='0.3', ms=4.2, label='AIC$_\\mathrm{pen}$')]
a.legend(handles=h, loc='lower left', frameon=True, fontsize=6.3, borderpad=0.35, handletextpad=0.2)

lb = ['$R_\\mathrm{s}$', '$R_1$', '$C_1$', '$R_2$', '$C_2$']
lc = ['$R_\\mathrm{s}$', '$R_1$', '$Q_1$', '$n_1$', '$R_2$', '$Q_2$', '$n_2$']
sub = gs[1, :].subgridspec(1, 3, width_ratios=[1, 1.25, 0.045], wspace=0.22)
c = fig.add_subplot(sub[0, 0]); corr(c, lb, ROOT / 'results' / 'correlation_M13_datasetB.csv'); letter(c, 'c', -0.22)
d = fig.add_subplot(sub[0, 1])
im = corr(d, lc, ROOT / 'results' / 'correlation_M14_datasetB.csv', solid=[(4, 1)], dotted=[(3, 2), (6, 5)])
letter(d, 'd', -0.18)
cax = fig.add_subplot(sub[0, 2])
cb = fig.colorbar(im, cax=cax)
cb.set_label('correlation coefficient $\\rho_{ij}$', fontsize=7)
cb.ax.tick_params(labelsize=6.5)
cb.set_ticks([-1, -0.5, 0, 0.5, 1])
c.set_xlabel('M13 (selected)', labelpad=4)
d.set_xlabel('M14 (Tier 1)', labelpad=4)
save(fig, 'model_selection')
