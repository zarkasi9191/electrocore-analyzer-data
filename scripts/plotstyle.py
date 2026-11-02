"""Common figure style: sans-serif lettering (Arial metrics), bold lowercase panel letters, no titles inside
the artwork, 174 mm double-column width. Figures are written to figures/ as PNG (600 dpi), PDF and EPS."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ecore_io import ROOT

OUT = ROOT / 'figures'
OUT.mkdir(exist_ok=True)
MM = 1 / 25.4
FULL = 174 * MM
plt.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
    'mathtext.fontset': 'custom', 'mathtext.rm': 'Liberation Sans',
    'mathtext.it': 'Liberation Sans:italic', 'mathtext.bf': 'Liberation Sans:bold',
    'font.size': 7.5, 'axes.labelsize': 7.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'legend.fontsize': 6.5, 'axes.linewidth': 0.6, 'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'lines.linewidth': 1.0, 'savefig.dpi': 600,
})


def letter(ax, s, dx=-0.13, dy=1.03):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='left')


def save(fig, name):
    for ext in ('png', 'pdf', 'eps'):
        fig.savefig(OUT / f'{name}.{ext}', dpi=600)
    print('wrote figures/%s.png/.pdf/.eps' % name)
