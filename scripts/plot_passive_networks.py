"""Passive-network figure: Nyquist plots, fit residuals and Kramers-Kronig residuals of datasets A and B."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from plotstyle import plt, FULL, MM, letter, save
from ecore_io import load_fit_export
from ecore_kk import kk_test

B1 = '#1f5fa8'; R1 = '#c0392b'
fig, axs = plt.subplots(2, 3, figsize=(FULL, 104 * MM),
                        gridspec_kw=dict(width_ratios=[1.45, 1, 1], hspace=0.55, wspace=0.42,
                                         left=0.075, right=0.99, top=0.95, bottom=0.1))
rows = [('A', 'M8', (45e3, 72e3), 'abc'), ('B', 'M13', None, 'def')]
for r, (fn, model, mask, L) in enumerate(rows):
    f, Z, Zf = load_fit_export(fn)
    d1 = 100 * (Z.real - Zf.real) / np.abs(Z); d2 = 100 * (Z.imag - Zf.imag) / np.abs(Z)
    kr = kk_test(f, Z, 20); k1, k2, chi = 100 * kr['delta_re'], 100 * kr['delta_im'], kr['chi2_kk']
    a = axs[r, 0]
    a.plot(Z.real, -Z.imag, 'o', mfc='none', mec=B1, ms=3, mew=0.8, label=f'dataset {fn} ({len(f)} points)')
    a.plot(Zf.real, -Zf.imag, '-', color=R1, lw=1.2, label=f'fit, {model}')
    x0, x1 = Z.real.min(), Z.real.max(); pad = 0.04 * (x1 - x0)
    a.set_xlim(x0 - pad, x1 + pad); a.set_ylim(0, (-Z.imag).max() * 1.2); a.set_aspect('equal', adjustable='box')
    a.set_xlabel("$Z'$ (Ω)"); a.set_ylabel("$-Z''$ (Ω)")
    a.legend(loc='lower center', frameon=True, fontsize=6.2); a.grid(alpha=0.25, lw=0.5)
    lo = min(d1.min(), d2.min(), k1.min(), k2.min(), -2.3) - 0.3
    hi = max(d1.max(), d2.max(), k1.max(), k2.max(), 2.3) + 0.3
    for j, (r1, r2) in enumerate([(d1, d2), (k1, k2)]):
        ax = axs[r, j + 1]
        ax.semilogx(f, r1, 'o', color=B1, ms=2.5, label=r'$\Delta_\mathrm{re}$')
        ax.semilogx(f, r2, 's', mfc='none', mec=R1, ms=2.5, mew=0.8, label=r'$\Delta_\mathrm{im}$')
        ax.axhline(0, color='k', lw=0.6)
        for yv in (-2, -1, 1, 2):
            ax.axhline(yv, color='0.6', ls='--', lw=0.5)
        if mask:
            ax.axvspan(*mask, color='0.85', zorder=0, lw=0)
        ax.set_ylim(lo, hi); ax.set_xlabel('Frequency (Hz)'); ax.grid(alpha=0.25, lw=0.5)
        letter(ax, L[j + 1], -0.27, 1.02)
        if j == 0:
            ax.set_ylabel('Fit residual (%)')
            ax.legend(loc='lower left', ncol=2, frameon=True, fontsize=6.2, handletextpad=0.2, columnspacing=0.8)
        else:
            ax.set_ylabel('KK residual (%)')
            ax.text(0.04, 0.06, r'$\chi^2_\mathrm{KK}$ = %.1f × 10$^{-5}$' % (chi * 1e5), transform=ax.transAxes,
                    fontsize=6.5, bbox=dict(fc='white', ec='0.7', lw=0.5, pad=2))
    print(fn, 'chi2KK %.3e' % chi)
fig.canvas.draw()
for r, L in enumerate(('a', 'd')):
    pa = axs[r, 0].get_position(); pb = axs[r, 1].get_position()
    fig.text(pa.x0 - 0.06, pb.y1 + 0.012, L, fontsize=9, fontweight='bold', va='bottom')
save(fig, 'passive_networks')
