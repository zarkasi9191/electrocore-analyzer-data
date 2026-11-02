"""Ferri/ferrocyanide figure: Nyquist plots and Kramers-Kronig residual magnitude on the full and validated windows."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
from plotstyle import plt, FULL, MM, letter, save
from ecore_io import load_measurement
from ecore_kk import kk_test

cases = [(10, 10, 1e4, '#1f5fa8', 'o'), (15, 30, 1e4, '#2c9c4a', 's'), (20, 30, 1e4, '#c0392b', '^')]
fig, (a, b) = plt.subplots(1, 2, figsize=(FULL, 72 * MM),
                           gridspec_kw=dict(width_ratios=[1.0, 1.3], wspace=0.28, left=0.075, right=0.99,
                                            top=0.92, bottom=0.16))
HF = []; HC = []
for c, lo, hi, col, mk in cases:
    f, Z = load_measurement(c)
    m = (f >= lo * 0.999) & (f <= hi * 1.001)
    a.plot(Z.real, -Z.imag, mk, ms=2.8, color=col, mfc='none', mew=0.8, label='%d mmol L$^{-1}$' % c)
    rf = kk_test(f, Z, 20); rc = kk_test(f[m], Z[m], 20)
    e = int(np.floor(np.log10(rc['chi2_kk']))); mant = rc['chi2_kk'] / 10 ** e
    hf, = b.semilogx(f, 100 * np.hypot(rf['delta_re'], rf['delta_im']), '-', color=col, lw=0.9, alpha=0.45,
                     label='%d mmol L$^{-1}$, full window' % c)
    hc, = b.semilogx(f[m], 100 * np.hypot(rc['delta_re'], rc['delta_im']), mk + '-', ms=2.4, lw=0.9, color=col,
                     mfc='none', mew=0.7,
                     label='%d mmol L$^{-1}$, validated: $\\chi^2_\\mathrm{KK}$ = %.1f × 10$^{%d}$' % (c, mant, e))
    HF.append(hf); HC.append(hc)
    print(c, 'validated chi2 %.3e  full %.3e' % (rc['chi2_kk'], rf['chi2_kk']))
a.set_xlim(-60, 2850); a.set_ylim(-60, 1250); a.set_aspect('equal', adjustable='box')
a.set_xlabel("$Z'$ (Ω)"); a.set_ylabel("$-Z''$ (Ω)")
a.legend(loc='lower right', fontsize=6.2, frameon=True, handletextpad=0.2, borderpad=0.3, labelspacing=0.25)
a.grid(alpha=0.25, lw=0.5)

b.axvspan(30, 1e4, color='0.92', lw=0, zorder=0)
b.axhline(10, color='0.4', ls=':', lw=0.7)
b.text(550, 0.0125, 'validated window (10 mmol L$^{-1}$: from 10 Hz)', ha='center', va='bottom', fontsize=6.2, color='0.3')
b.set_yscale('log'); b.set_ylim(0.01, 3000); b.set_xlabel('Frequency (Hz)'); b.set_ylabel('|Δ| (%)')
b.legend(HF + HC, [h.get_label() for h in HF + HC], ncol=2, loc='upper left', fontsize=5.6, frameon=True,
         columnspacing=0.9, handlelength=1.8)
letter(b, 'b', -0.11, 1.02)
fig.canvas.draw()
pa = a.get_position(); pb = b.get_position()
fig.text(pa.x0 - 0.06, pb.y1 + 0.02, 'a', fontsize=9, fontweight='bold', va='bottom')
save(fig, 'ferri_ferrocyanide')
