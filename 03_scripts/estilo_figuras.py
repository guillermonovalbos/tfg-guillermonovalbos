# -*- coding: utf-8 -*-
"""Estilo común de todas las figuras de Python de la memoria (VLM y optimización).

- Letra con serifa y fórmulas en estilo LaTeX (Computer Modern).
- Coma decimal y signo menos tipográfico en los ejes (memoria en español).
"""
import matplotlib as mpl
from matplotlib.ticker import FuncFormatter

RC = {
    'font.family': 'serif', 'font.serif': ['DejaVu Serif'], 'mathtext.fontset': 'cm',
    'font.size': 14, 'axes.labelsize': 16, 'legend.fontsize': 11,
    'xtick.labelsize': 13, 'ytick.labelsize': 13,
    'axes.grid': True, 'grid.linestyle': '--', 'grid.alpha': 0.5,
    'lines.linewidth': 1.6, 'savefig.dpi': 300, 'axes.unicode_minus': True,
}


def aplicar():
    mpl.rcParams.update(RC)


def num(v, dec=None):
    """Número con coma decimal y signo menos tipográfico."""
    s = ('%g' % v) if dec is None else (f'%.{dec}f' % v)
    if s in ('-0', '-0.0'):
        s = s[1:]
    return s.replace('-', '−').replace('.', ',')


COMA = FuncFormatter(lambda v, p: num(round(v, 10)))


def coma(ax, x=True, y=True):
    if x:
        ax.xaxis.set_major_formatter(COMA)
    if y:
        ax.yaxis.set_major_formatter(COMA)
