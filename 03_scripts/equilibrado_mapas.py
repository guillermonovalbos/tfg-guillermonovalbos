# -*- coding: utf-8 -*-
"""Configuraciones equilibradas de los mapas 2b y 3 (Capítulo 5).

Para cada combinación de parámetros del mapa, ajusta C_My frente al stagger
con una recta y toma como stagger de equilibrado el corte con C_My = 0. El
resto de magnitudes se interpolan linealmente en ese stagger (o se
extrapolan con un ajuste lineal si el corte cae fuera de la malla). C_M0 es la
media sobre el stagger, porque apenas depende de él.

Entradas: 04_analisis/tablas_csv/mapa3_v4_g2_l0c78_R1c9_completo.csv
          04_analisis/tablas_csv/mapa2b_v4_g2_d0c2_completo.csv
          (de analisis_mapa3_v4.py y analisis_mapa2b_v4.py)
Salidas:  04_analisis/tablas_csv/mapa3_v4_equilibrado.csv
          04_analisis/tablas_csv/mapa2b_v4_equilibrado.csv
"""
from pathlib import Path
import numpy as np, pandas as pd

TAB = Path(__file__).resolve().parents[1] / '04_analisis' / 'tablas_csv'
MREF = 0.0310241   # momento flector normalizado del ala delantera del caso base [m]


def equilibrar(g):
    g = g.sort_values('sc'); s = g.sc.values
    p = np.polyfit(s, g.CMy.values, 1); s_eq = -p[1] / p[0]
    if s.min() <= s_eq <= s.max():
        f = lambda c: np.interp(s_eq, s, g[c].values)
    else:
        f = lambda c: np.polyval(np.polyfit(s, g[c].values, 1), s_eq)
    return s_eq, f, np.abs(np.polyval(p, s) - g.CMy.values).max()


# Mapa 3: decalaje x stagger en el óptimo del mapa 2
r = pd.read_csv(TAB / 'mapa3_v4_g2_l0c78_R1c9_completo.csv'); out = []
for d, g in r.groupby('decalage'):
    s_eq, f, res = equilibrar(g)
    out.append(dict(decalage=d, s_eq=s_eq, SM=f('SM'), LoD_i=f('LoD_i'), LoD=f('LoD'),
                    ratio=f('ratio_perdida'), pico=f('cl_pico2') / f('cl_pico1'),
                    Mf1=f('Mflec_ala1') / MREF, Mf2=f('Mflec_ala2') / MREF,
                    CM0=g.CM0.mean(), CM0_std=g.CM0.std(), AoA=f('AoA_eje'), lin_resid=res))
pd.DataFrame(out).to_csv(TAB / 'mapa3_v4_equilibrado.csv', index=False)

# Mapa 2b: reajuste de la forma en planta con el decalaje de equilibrado
r = pd.read_csv(TAB / 'mapa2b_v4_g2_d0c2_completo.csv'); out = []
for (l, R), g in r.groupby(['lambdaS', 'RLambda']):
    s_eq, f, _ = equilibrar(g)
    out.append(dict(lambdaS=l, RLambda=R, s_eq=s_eq, LoD_i=f('LoD_i'), LoD=f('LoD'), SM=f('SM'),
                    CM0=g.CM0.mean(), ratio=f('ratio_perdida'), Mf1=f('Mflec_ala1') / MREF,
                    Mf2=f('Mflec_ala2') / MREF, c2=g.c_rear.iloc[0], b2=g.b_rear.iloc[0],
                    AoA=f('AoA_eje'), CL1=f('CL1'), CL2=f('CL2')))
pd.DataFrame(out).to_csv(TAB / 'mapa2b_v4_equilibrado.csv', index=False)
print('ok')
