"""Data figures in the style used in the manuscript (passive-network fits, decision path, ferri/ferrocyanide
validation, known-answer simulation).
Same data and routines as the published figures; styling mimics OriginLab defaults:
closed box frame, inward major+minor ticks on all four sides, no grid, Origin colour list
(black, red, blue, olive-green, magenta, orange), filled symbols, frameless legends."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from pathlib import Path
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, LogLocator, NullFormatter
from plotstyle import plt, FULL, MM
from ecore_io import ROOT as REL
from ecore_io import load_fit_export, load_measurement, table
from ecore_kk import kk_test

OUT = Path(__file__).resolve().parents[1] / 'figures' / 'manuscript_style'; OUT.mkdir(parents=True, exist_ok=True)
BLK, RED, BLU, GRN, MAG, ORG = '#000000', '#FF0000', '#0000FF', '#008000', '#FF00FF', '#FF8000'
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
    'font.size': 7.5, 'axes.labelsize': 8, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'axes.linewidth': 0.9, 'axes.spines.top': True, 'axes.spines.right': True,
    'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
    'xtick.major.size': 4, 'ytick.major.size': 4, 'xtick.minor.size': 2, 'ytick.minor.size': 2,
    'xtick.major.width': 0.9, 'ytick.major.width': 0.9, 'xtick.minor.width': 0.7, 'ytick.minor.width': 0.7,
    'xtick.minor.visible': True, 'ytick.minor.visible': True,
    'axes.grid': False, 'legend.frameon': False, 'legend.fontsize': 6.5, 'lines.linewidth': 1.0,
    'axes.labelweight': 'normal', 'mathtext.default': 'regular'})


def letter(ax, s, dx=-0.2, dy=1.03):
    ax.text(dx, dy, f'({s})', transform=ax.transAxes, fontsize=8.5, fontweight='bold', va='bottom', ha='left')


def logminor(ax, axis='x'):
    loc = LogLocator(base=10, subs=np.arange(2, 10) * 0.1, numticks=20)
    (ax.xaxis if axis == 'x' else ax.yaxis).set_minor_locator(loc)
    (ax.xaxis if axis == 'x' else ax.yaxis).set_minor_formatter(NullFormatter())


def save(fig, name):
    fig.savefig(OUT / f'{name}.png', dpi=600); fig.savefig(OUT / f'{name}.pdf'); print('saved', name)


# =============================================================== Fig. 4  fits and residuals
fig, axs = plt.subplots(2, 3, figsize=(FULL, 104 * MM),
                        gridspec_kw=dict(width_ratios=[1.4, 1, 1], hspace=0.5, wspace=0.42,
                                         left=0.075, right=0.985, top=0.95, bottom=0.1))
rows = [('A', 'M8', (45e3, 72e3), 'abc'), ('B', 'M13', None, 'def')]
for r, (fn, model, mask, L) in enumerate(rows):
    f, Z, Zf = load_fit_export(fn)
    d1 = 100 * (Z.real - Zf.real) / np.abs(Z); d2 = 100 * (Z.imag - Zf.imag) / np.abs(Z)
    kr = kk_test(f, Z, 20); k1, k2 = 100 * kr['delta_re'], 100 * kr['delta_im']
    a = axs[r, 0]
    a.plot(Z.real, -Z.imag, 's', color=BLK, mfc=BLK, ms=3.0, label=f'Dataset {fn}')
    a.plot(Zf.real, -Zf.imag, '-', color=RED, lw=1.3, label=f'Fit ({model})')
    x0, x1 = Z.real.min(), Z.real.max(); pad = 0.05 * (x1 - x0)
    a.set_xlim(x0 - pad, x1 + pad); a.set_ylim(0, (-Z.imag).max() * (1.4 if fn == 'A' else 1.75)); a.set_aspect('equal', adjustable='box')
    a.xaxis.set_minor_locator(AutoMinorLocator(2)); a.yaxis.set_minor_locator(AutoMinorLocator(2))
    a.set_xlabel("Z' (Ω)"); a.set_ylabel("−Z'' (Ω)")
    a.legend(loc='upper right', handlelength=1.6, borderaxespad=0.3)
    letter(a, L[0], -0.14)
    lo = min(d1.min(), d2.min(), k1.min(), k2.min(), -2.3) - 0.4
    hi = max(d1.max(), d2.max(), k1.max(), k2.max(), 2.3) + 0.4
    for j, (r1, r2) in enumerate([(d1, d2), (k1, k2)]):
        ax = axs[r, j + 1]
        if mask:
            ax.axvspan(*mask, color='#D9D9D9', lw=0, zorder=0)
        ax.axhline(0, color=BLK, lw=0.6)
        for yv in (-1, 1):
            ax.axhline(yv, color='#808080', ls='--', lw=0.6)
        ax.semilogx(f, r1, 'o-', color=BLU, mfc=BLU, ms=2.4, lw=0.6, label="Δ$_{re}$")
        ax.semilogx(f, r2, '^-', color=RED, mfc=RED, ms=2.4, lw=0.6, label="Δ$_{im}$")
        logminor(ax)
        ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        ax.set_ylim(lo, hi); ax.set_xlim(7, 1.5e5); ax.set_xlabel('Frequency (Hz)')
        ax.set_ylabel('Fit residual (%)' if j == 0 else 'KK residual (%)')
        letter(ax, L[j + 1], -0.32)
        hh, ll = ax.get_legend_handles_labels()
        hh.append(Line2D([], [], color='#808080', ls='--', lw=0.6)); ll.append('±1 %')
        if mask:
            from matplotlib.patches import Patch
            hh.append(Patch(color='#D9D9D9', lw=0)); ll.append('masked')
        ax.legend(hh, ll, loc='lower left', ncol=2, fontsize=6.0, handlelength=1.5, columnspacing=0.8,
                  borderaxespad=0.3, labelspacing=0.3)
save(fig, 'passive_networks_fits')

# =============================================================== Fig. 5a,b  decision path
TIERS = {'A': {0: {'8', '7'}, 1: {'2'}}, 'B': {0: {'13', '8', '3', '7'}, 1: {'14', '6'}}}
BUILT = {'A': '7', 'B': '13'}
TC = {0: BLU, 1: ORG, 2: '#808080'}
TM = {0: 'o', 1: 's', 2: '^'}


def ranking(ds):
    h, rows_ = table(ds, 'Auto_Fit_Ranking')
    out = []
    for row in rows_:
        d = dict(zip(h, row)); m = str(d['Model']).split('.')[0]
        t = 0 if m in TIERS[ds][0] else (1 if m in TIERS[ds][1] else 2)
        out.append((int(d['Rank']), m, float(d['AIC']), float(d['AIC_penalized']), t))
    return sorted(out)


fig = plt.figure(figsize=(FULL, 138 * MM))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.92], hspace=0.36, wspace=0.5,
                      left=0.1, right=0.94, top=0.955, bottom=0.07)
a = fig.add_subplot(gs[0, 0]); b = fig.add_subplot(gs[0, 1])
for ax, ds, xl, L in ((a, 'A', (-1240, -905), 'a'), (b, 'B', (-1085, -440), 'b')):
    rk = ranking(ds); n = len(rk); y = np.arange(n)[::-1]
    for t in (0, 1):
        ys = [yy for (_, _, _, _, tt), yy in zip(rk, y) if tt == t]
        if ys:
            ax.axhspan(min(ys) - 0.5, max(ys) + 0.5, color='#E8F0FF' if t == 0 else '#FFF1E0', lw=0, zorder=0)
    for t in (0, 1, 2):
        ys = [yy for (_, _, _, _, tt), yy in zip(rk, y) if tt == t]
        if ys:
            ax.text(1.02, (min(ys) + max(ys)) / 2, f'T{t}', transform=ax.get_yaxis_transform(), fontsize=7,
                    va='center', color=TC[t], fontweight='bold')
    for (_, m, a_, p, t), yy in zip(rk, y):
        if p - a_ > 0.05:
            ax.plot([a_, p], [yy, yy], '-', color='#808080', lw=0.7, zorder=1)
        ax.plot(a_, yy, TM[t], mfc='white', mec=TC[t], ms=4.2, mew=1.0, zorder=2)
        ax.plot(p, yy, TM[t], color=TC[t], ms=4.2, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([f'M{m}' + (' (built)' if m == BUILT[ds] else '') for (_, m, _, _, _) in rk])
    for tl, (_, m, _, _, _) in zip(ax.get_yticklabels(), rk):
        if m == BUILT[ds]:
            tl.set_fontweight('bold')
    ax.tick_params(axis='y', which='both', left=False, right=False)
    ax.yaxis.set_minor_locator(plt.NullLocator()); ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_ylim(-0.7, n - 0.3); ax.set_xlim(*xl)
    ax.set_xlabel('AIC or AIC$_{pen}$')
    span = xl[1] - xl[0]
    low = min(rk, key=lambda r_: r_[2]); yl = y[[i for i, r_ in enumerate(rk) if r_ == low][0]]
    ax.annotate('lowest raw AIC', xy=(low[2], yl), xytext=(low[2] + 0.08 * span, yl - 1.8 if ds == 'B' else yl + 2.0),
                fontsize=6.5, arrowprops=dict(arrowstyle='->', lw=0.7, color=BLK), va='center')
    r1 = rk[0]
    ax.annotate('selected', xy=(r1[3], y[0]), xytext=(r1[3] + (0.1 if ds == 'B' else -0.1) * span, y[0] + 0.05),
                fontsize=6.5, arrowprops=dict(arrowstyle='->', lw=0.7, color=BLK), va='center',
                ha='left' if ds == 'B' else 'right', color=RED, fontweight='bold')
    ax.text(0.03, 1.015, f'Dataset {ds}', transform=ax.transAxes, fontsize=7.5, va='bottom', fontweight='bold')
    letter(ax, L, -0.24, 1.015)
from matplotlib.legend_handler import HandlerTuple


def pair(mk, col):
    return (Line2D([], [], ls='', marker=mk, mfc='white', mec=col, ms=4.2, mew=1.0),
            Line2D([], [], ls='', marker=mk, color=col, ms=4.2))


h = [pair('o', BLU), pair('s', ORG), pair('^', '#808080')]
lab = ['Tier 0', 'Tier 1', 'Tier 2']
for ax in (a, b):
    lg = ax.legend(h, lab, handler_map={tuple: HandlerTuple(ndivide=None, pad=0.6)}, loc='lower left', fontsize=6.3,
                   handlelength=2.6, handletextpad=0.4, labelspacing=0.35, borderaxespad=0.4,
                   title='open: AIC   filled: AIC$_{pen}$', title_fontsize=6.0, alignment='left')

import csv
from matplotlib.patches import Rectangle


def corr(ax, labels, path, solid=(), dotted=()):
    rows_ = list(csv.reader(open(path)))[1:]
    Lw = [[float(x) for x in row[1:i + 1]] for i, row in enumerate(rows_)]
    n = len(labels)
    M = np.full((n - 1, n - 1), np.nan)
    for i in range(1, n):
        for j in range(i):
            M[i - 1, j] = Lw[i][j]
    im = ax.pcolormesh(np.arange(n) - 0.5, np.arange(n) - 0.5, np.ma.masked_invalid(M), cmap='RdBu_r', vmin=-1, vmax=1,
                       edgecolors='white', linewidth=0.4, antialiased=False)
    ax.set_xlim(-0.5, n - 1.5); ax.set_ylim(n - 1.5, -0.5); ax.set_aspect('equal')
    fs = 5.8 if n > 6 else 6.6
    for i in range(1, n):
        for j in range(i):
            v = Lw[i][j]
            ax.text(j, i - 1, f'{v:.2f}'.replace('-', '−'), ha='center', va='center', fontsize=fs,
                    color='white' if abs(v) > 0.7 else 'black')
    for (i, j) in solid:
        ax.add_patch(Rectangle((j - .5, i - 1.5), 1, 1, fill=False, lw=1.6, ec='black'))
    for (i, j) in dotted:
        ax.add_patch(Rectangle((j - .5, i - 1.5), 1, 1, fill=False, lw=1.2, ec='black', ls=':'))
    ax.set_xticks(range(n - 1)); ax.set_xticklabels(labels[:-1])
    ax.set_yticks(range(n - 1)); ax.set_yticklabels(labels[1:])
    ax.minorticks_off()
    ax.tick_params(which='both', top=False, right=False, length=2.5)
    return im


lb = ['$R_s$', '$R_1$', '$C_1$', '$R_2$', '$C_2$']
lc = ['$R_s$', '$R_1$', '$Q_1$', '$n_1$', '$R_2$', '$Q_2$', '$n_2$']
sub = gs[1, :].subgridspec(1, 3, width_ratios=[1, 1.25, 0.045], wspace=0.25)
c = fig.add_subplot(sub[0, 0]); corr(c, lb, REL / 'results' / 'correlation_M13_datasetB.csv')
d = fig.add_subplot(sub[0, 1])
im = corr(d, lc, REL / 'results' / 'correlation_M14_datasetB.csv', solid=[(4, 1)], dotted=[(3, 2), (6, 5)])
cax = fig.add_subplot(sub[0, 2])
cb = fig.colorbar(im, cax=cax)
cb.set_label('Correlation coefficient ρ$_{ij}$', fontsize=7.5)
cb.ax.tick_params(labelsize=7, direction='in', length=3); cb.set_ticks([-1, -0.5, 0, 0.5, 1]); cb.outline.set_linewidth(0.9)
c.set_title('M13 (selected), dataset B', fontsize=7.5, fontweight='bold', pad=4)
d.set_title('M14 (Tier 1), dataset B', fontsize=7.5, fontweight='bold', pad=4)
letter(c, 'c', -0.26, 1.03); letter(d, 'd', -0.2, 1.03)
save(fig, 'model_selection_decision_path')

# =============================================================== Fig. 6  ferri/ferrocyanide
cases = [(10, 10, 1e4, BLK, 's'), (15, 30, 1e4, RED, 'o'), (20, 30, 1e4, BLU, '^')]
fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 68 * MM),
                           gridspec_kw=dict(width_ratios=[1.15, 1.2], wspace=0.3, left=0.075, right=0.985,
                                            top=0.93, bottom=0.16))
b.axvspan(30, 1e4, color='#FFFFCC', lw=0, zorder=0)
b.axhline(10, color='#808080', ls='--', lw=0.7)
HC = []
for c, lo, hi, col, mk in cases:
    f, Z = load_measurement(c)
    m = (f >= lo * 0.999) & (f <= hi * 1.001)
    a.plot(Z.real, -Z.imag, mk + '-', ms=3, color=col, mfc=col, lw=0.6, label=f'{c} mmol L$^{{-1}}$')
    rf = kk_test(f, Z, 20); rc = kk_test(f[m], Z[m], 20)
    e = int(np.floor(np.log10(rc['chi2_kk']))); mant = rc['chi2_kk'] / 10 ** e
    b.semilogx(f, 100 * np.hypot(rf['delta_re'], rf['delta_im']), '-', color=col, lw=0.7, alpha=0.4)
    hc, = b.semilogx(f[m], 100 * np.hypot(rc['delta_re'], rc['delta_im']), mk + '-', ms=2.6, lw=0.8, color=col, mfc=col,
                     label=f'{c} mmol L$^{{-1}}$, χ$^2_{{KK}}$ = {mant:.1f}×10$^{{{e}}}$')
    HC.append(hc)
a.set_xlim(-60, 2850); a.set_ylim(-60, 1250); a.set_aspect('equal', adjustable='box')
a.xaxis.set_minor_locator(AutoMinorLocator(2)); a.yaxis.set_minor_locator(AutoMinorLocator(2))
a.set_xlabel("Z' (Ω)"); a.set_ylabel("−Z'' (Ω)")
a.legend(loc='lower right', handlelength=1.6)
b.set_yscale('log'); logminor(b, 'x'); logminor(b, 'y')
b.set_ylim(0.01, 3000); b.set_xlim(7, 1.5e5); b.set_xlabel('Frequency (Hz)'); b.set_ylabel('|Δ| (%)')
b.text(550, 0.013, 'validated window', ha='center', va='bottom', fontsize=6.5, color='#806000')
b.text(9, 13, '10 %', fontsize=6.3, color='#606060', va='bottom')
b.legend(handles=HC + [Line2D([], [], color='#808080', alpha=0.5, lw=0.8, label='full sweep (pale)')],
         loc='upper left', fontsize=6.1, handlelength=1.8, borderaxespad=0.3)
letter(a, 'a', -0.16); letter(b, 'b', -0.15)
save(fig, 'ferri_ferrocyanide_validation')

# =============================================================== Fig. 6  known-answer simulation
import csv as _csv
R = list(_csv.DictReader(open(str(Path(__file__).resolve().parents[1] / 'results' / 'sim_signature.csv'))))
CORRECT = {'A': {'M7', 'M8'}, 'B': {'M13', 'M14'}}
crit = [('chi2', 'χ$^2_ν$'), ('aic', 'AIC'), ('aicc', 'AICc'), ('bic', 'BIC'), ('aicpen_notier', 'AIC$_{pen}$\nno tiers'),
        ('tiered', 'Tiered\nrule')]
cols = {('white', '0.0003'): ('#A6C8FF', 'White noise 0.03 %'), ('white', '0.003'): (BLU, 'White noise 0.3 %'),
        ('signature', '0.0003'): ('#FFB3B3', 'Instrument signature + 0.03 %'), ('signature', '0.003'): (RED, 'Instrument signature + 0.3 %')}
fig, axs = plt.subplots(1, 2, figsize=(FULL, 70 * MM), sharey=True,
                        gridspec_kw=dict(wspace=0.08, left=0.075, right=0.99, top=0.9, bottom=0.17))
x = np.arange(len(crit)); wbar = 0.2
for ax, ds, L in zip(axs, 'AB', 'ab'):
    for i, (key, (col, lab)) in enumerate(cols.items()):
        X = [r for r in R if r['dataset'] == ds and r['model'] == key[0] and r['level'] == key[1]]
        v = [100 * np.mean([r[k] in CORRECT[ds] for r in X]) for k, _ in crit]
        ax.bar(x + (i - 1.5) * wbar, v, wbar, color=col, edgecolor=BLK, lw=0.5, label=lab)
        for xi, vi in zip(x + (i - 1.5) * wbar, v):
            if vi == 0:                       # zero-height bar: draw a thin outlined stub at the baseline
                ax.bar(xi, 1.2, wbar, color=col, edgecolor=BLK, lw=0.5)
    ax.set_xticks(x); ax.set_xticklabels([c[1] for c in crit], fontsize=6.6)
    ax.tick_params(axis='x', which='both', top=False, bottom=False)
    ax.xaxis.set_minor_locator(plt.NullLocator()); ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.set_ylim(0, 150); ax.set_yticks([0, 20, 40, 60, 80, 100]); ax.set_xlim(-0.6, len(crit) - 0.4)
    ax.set_title(f'Network {ds} (built: {"M7" if ds == "A" else "M13"})', fontsize=7.5, fontweight='bold', pad=4)
    ax.legend(loc='upper center', ncol=2, fontsize=6.2, handlelength=1.2, columnspacing=1.0, labelspacing=0.35,
              borderaxespad=0.4)
    letter(ax, L, -0.13 if ds == 'A' else -0.04, 1.02)
axs[0].set_ylabel('Correct topology selected (%)')
save(fig, 'known_answer_simulation')
