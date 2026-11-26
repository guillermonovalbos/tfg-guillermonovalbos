# -*- coding: utf-8 -*-
"""Figuras de VSPAERO de la memoria: barridos univariados (Cap. 4) y convergencia
de la malla de paneles. Lee los resultados ya calculados y guarda las figuras
directamente en la carpeta de figuras de la memoria.

Uso:  python figuras_memoria_vlm.py [carpeta_memoria]
      (por defecto, la carpeta figuras_generadas del repositorio)
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import estilo_figuras as E

TFG = Path(__file__).resolve().parents[1]
MEM = Path(sys.argv[1]) if len(sys.argv) > 1 else TFG / 'figuras_generadas'
FIG = MEM / 'figuras'
RES = TFG / '02_resultados_vspaero'
TAB = TFG / '04_analisis' / 'tablas_csv'
CLD = 0.3713
I1 = 2.0   # calado del ala delantera: alpha (cuerda delantera) = AoA de VSPAERO + 2
E.aplicar()

comp = pd.read_csv(RES / 'barridos_v2' / 'barridos_v2_completo.csv')
comp['alpha'] = comp.AoA + I1


def curva(barrido, caso):
    d = comp[(comp.barrido == barrido) & (comp.caso == caso)].sort_values('alpha')
    return d[d.alpha >= 0]


def colores(n, mapa, base_idx):
    if mapa == 'tab':
        return ['#1f77b4', '#2ca02c', '#ff7f0e', '#d62728', '#9467bd'][:n]
    c = list(plt.cm.coolwarm(np.linspace(0, 1, n))) if mapa == 'coolwarm' \
        else list(plt.cm.viridis(np.linspace(0, 0.9, n)))
    c[base_idx] = 'k'
    return c


def grado(v):
    return E.num(v) if v <= 0 else '+' + E.num(v)


SWEEPS = [
    dict(b='barrido_stagger', pref='stagger', dir='barrido_stagger', mapa='tab',
         keys=[2, 3, 4, 5, 6], base=3, caso=lambda k: f'stagger_{k}',
         lab=lambda k: f'$s/c = {k}$', tab='barrido_stagger_v2_resumen_CLfijo.csv', col='sc',
         xlab=r'$s/c$', ld='stagger_LDi_vs_sc_v2.png', extra=False),
    dict(b='barrido_gap', pref='gap', dir='barrido_gap2', mapa='viridis',
         keys=['0', '0c25', '0c5', '1', '1c5', '2', '2c5'], base='1c5', caso=lambda k: f'gap_{k}',
         lab=lambda k: '$g/c = ' + k.replace('c', '{,}') + '$', tab='barrido_gap_v2_resumen_CLfijo.csv',
         col='gc', xlab=r'$g/c$', ld='gap_LDi_vs_gc_v2.png', extra=False),
    dict(b='barrido_decalage', pref='decalage', dir='barrido_decalage2', mapa='coolwarm',
         keys=['n3', 'n2', 'n1', '0', '1', '2', '3'], base='0', caso=lambda k: f'decalage_{k}',
         lab=lambda k: r'$\Delta i = ' + grado(float(k.replace('n', '-'))) + r'^\circ$',
         tab='barrido_decalage_v2_resumen_CLfijo.csv', col='di', xlab=r'$\Delta i$ [$^\circ$]',
         ld='decalage_LDi_vs_di_v2.png', extra=True, signo=True),
    dict(b='barrido_lambdaS', pref='lambdaS', dir='barrido_lambdaS2', mapa='viridis',
         keys=['0c6', '0c8', '1', '1c2', '1c4'], base='1', caso=lambda k: f'lambdaS_{k}',
         lab=lambda k: r'$\lambda_S = ' + k.replace('c', '{,}') + '$', tab='barrido_lambdaS_v2_resumen_CLfijo.csv',
         col='lS', xlab=r'$\lambda_S$', ld='lambdaS_LDi_vs_lS_v2.png', extra=False),
    dict(b='barrido_RLambda', pref='RLambda', dir='barrido_RLambda2', mapa='viridis',
         keys=['0c7', '0c85', '1', '1c15', '1c3'], base='1', caso=lambda k: f'RLambda_{k}',
         lab=lambda k: r'$R_\Lambda = ' + k.replace('c', '{,}') + '$', tab='barrido_RLambda_v2_resumen_CLfijo.csv',
         col='rL', xlab=r'$R_\Lambda$', ld='RLambda_LDi_vs_RLambda_v2.png', extra=True),
    dict(b='barrido_twist', pref='twist', dir='barrido_twist2', mapa='coolwarm',
         keys=['n4', 'n3', 'n2', 'n1', '0', '1', '2', '3', '4'], base='0', caso=lambda k: f'twist_{k}',
         lab=lambda k: r'$\tau_1 = ' + grado(float(k.replace('n', '-'))) + r'^\circ$',
         tab='barrido_twist_v2_resumen_CLfijo.csv', col='tw', xlab=r'$\tau_1$ [$^\circ$]',
         ld='twist_LDi_vs_tau_v2.png', extra=True, signo=True),
]

MARC = 'osD^v<>ph'


def leyenda_arriba(ax, n):
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), ncol=3 if n <= 7 else 3,
              fontsize=10.5, frameon=False, handlelength=1.8, columnspacing=1.2)


def leyenda_dentro(ax, n):
    ax.legend(loc='upper left', ncol=2 if n > 7 else 1, fontsize=10 if n > 7 else 11)


def linea_diseno(ax):
    ax.axvline(CLD, color='k', ls=':', lw=1.2)
    y0, y1 = ax.get_ylim()
    ax.text(CLD + 0.012, y0 + 0.04 * (y1 - y0), r'$C_L$ de diseño', fontsize=10.5)


comprob = []
for s in SWEEPS:
    out = FIG / s['dir']; out.mkdir(parents=True, exist_ok=True)
    n = len(s['keys']); cols = colores(n, s['mapa'], s['keys'].index(s['base']))
    C = {k: curva(s['b'], s['caso'](k)) for k in s['keys']}
    figs = [('alpha', 'CLtot', r'$\alpha$ [$^\circ$]', r'$C_L$', 'CL_vs_alpha', 'dentro'),
            ('CLtot', 'CDi', r'$C_L$', r'$C_{D,i}$', 'CDi_vs_CL', 'dentro'),
            ('CLtot', 'CMytot', r'$C_L$', r'$C_{M_y}$', 'CMy_vs_CL', 'arriba')]
    if s['extra']:
        figs += [('alpha', 'CDi', r'$\alpha$ [$^\circ$]', r'$C_{D,i}$', 'CDi_vs_alpha', 'dentro'),
                 ('alpha', 'CMytot', r'$\alpha$ [$^\circ$]', r'$C_{M_y}$', 'CMy_vs_alpha', 'arriba')]
    for xv, yv, xl, yl, fn, leg in figs:
        f, a = plt.subplots(figsize=(6.4, 5.2 if leg == 'arriba' else 4.8))
        for k, c, m in zip(s['keys'], cols, MARC):
            d = C[k]
            a.plot(d[xv], d[yv], marker=m, ms=4.5, color=c,
                   label=s['lab'](k) + (' (base)' if k == s['base'] else ''))
        if yv == 'CMytot':
            a.axhline(0, color='k', lw=0.8)
        a.set_xlabel(xl); a.set_ylabel(yl); E.coma(a)
        if xv == 'CLtot':
            linea_diseno(a)
        (leyenda_arriba if leg == 'arriba' else leyenda_dentro)(a, n)
        f.tight_layout(); f.savefig(out / f"{s['pref']}_{fn}_v2.png"); plt.close(f)
    # eficiencia inducida en el CL de diseño con banda de +-3 %
    R = pd.read_csv(TAB / s['tab']).sort_values(s['col'])
    x = R[s['col']].values; y = R.LDi.values
    f, a = plt.subplots(figsize=(6.4, 4.8))
    a.fill_between(x, y * 0.97, y * 1.03, color='gray', alpha=0.2, label=r'$\pm 3\,\%$ (incertidumbre)')
    a.plot(x, y, 'ko-', ms=7)
    a.set_xlabel(s['xlab']); a.set_ylabel(r'$L/D_i$ en $C_L = 0{,}3713$'); E.coma(a)
    a.set_xticks(x); a.set_xticklabels([grado(v) if s.get('signo') else E.num(v) for v in x])
    a.legend(loc='best'); f.tight_layout(); f.savefig(out / s['ld']); plt.close(f)
    # comprobación: CL interpolado en el alpha de diseño del resumen
    for k, row in zip(s['keys'], R.itertuples()):
        d = C[k]; comprob.append((s['pref'], k, float(np.interp(row.alpha, d.alpha, d.CLtot))))

err = max(abs(c[2] - CLD) for c in comprob)
print(f'Comprobación alpha de diseño -> CL: error máximo {err:.4f}')

# ---------- distribución de cl en envergadura (torsión) ----------
B = RES / 'barridos_v2' / 'barrido_twist'
R = pd.read_csv(TAB / 'barrido_twist_v2_resumen_CLfijo.csv')


def bloques(p):
    bl = {}; a = None; rows = []
    for l in Path(p).read_text(errors='ignore').split('\n'):
        s_ = l.strip()
        if s_.startswith('AoA_'):
            if a is not None:
                bl[a] = pd.DataFrame(rows, columns=['comp', 'y', 'Cl'])
            a = float(s_.split()[1]); rows = []
        q = l.split()
        if len(q) > 20 and q[0].isdigit():
            try:
                rows.append([int(q[1]), float(q[4]), float(q[11])])
            except ValueError:
                pass
    bl[a] = pd.DataFrame(rows, columns=['comp', 'y', 'Cl'])
    return bl


plt.rcParams.update({'legend.fontsize': 11})
f, ax = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
keys = ['n4', 'n2', '0', '2', '4']; cols = colores(5, 'coolwarm', 2)
for k, c, m in zip(keys, cols, 'osD^v'):
    tw = float(k.replace('n', '-')); a_ = R[R.tw == tw].alpha.values[0] - I1
    bl = bloques(B / f'twist_{k}' / f'twist_{k}.lod'); A = sorted(bl)
    lo = max(v for v in A if v <= a_); hi = min(v for v in A if v > a_); t = (a_ - lo) / (hi - lo)
    for w, axx in zip((1, 2), ax):
        d0 = bl[lo][bl[lo].comp == w].reset_index(drop=True); d1 = bl[hi][bl[hi].comp == w].reset_index(drop=True)
        cl = d0.Cl + t * (d1.Cl - d0.Cl); yy = d0.y; sel = yy >= 0
        eta = (yy[sel] / yy[sel].max()).values; o = np.argsort(eta)
        lab = r'$\tau_1 = ' + grado(tw) + r'^\circ$' + (' (base)' if tw == 0 else '')
        axx.plot(eta[o], cl[sel].values[o], marker=m, ms=3.5, color=c, label=lab)
ax[0].set_xlabel(r'$2y/b_1$'); ax[1].set_xlabel(r'$2y/b_2$'); ax[0].set_ylabel(r'$c_l$ local')
ax[0].set_title('Ala delantera', fontsize=15); ax[1].set_title('Ala trasera', fontsize=15)
for axx in ax:
    E.coma(axx)
ax[0].legend(loc='lower left', fontsize=12)
f.tight_layout(); f.savefig(FIG / 'barrido_twist2' / 'twist_cl_envergadura_v2.png'); plt.close(f)

# ---------- convergencia de la malla de paneles ----------
P = pd.read_csv(RES / 'panelado_alpha' / 'panelado_alpha.csv'); P['alpha'] = P.AoA + I1
colm = {'M1_grueso': '#d62728', 'M2_medio': '#ff7f0e', 'M3_fino': '#2ca02c',
        'M4_muyfino': '#1f77b4', 'M5_ultrafino': '#000000'}
for mag, yl, fn in [('CLtot', r'$C_L$', 'conv_malla_CL_vs_alpha_v2.png'),
                    ('CDi', r'$C_{D,i}$', 'conv_malla_CDi_vs_alpha_v2.png')]:
    f, a = plt.subplots(figsize=(6.4, 4.8))
    for nom, c in colm.items():
        g = P[(P.nombre == nom) & (P.alpha >= 0)].sort_values('alpha')
        a.plot(g.alpha, g[mag], 'o-', ms=4, color=c, label=nom.split('_')[0])
    a.set_xlabel(r'$\alpha$ [$^\circ$]'); a.set_ylabel(yl); E.coma(a); a.legend(loc='upper left')
    f.tight_layout(); f.savefig(FIG / fn); plt.close(f)
print('Figuras guardadas en', FIG)
