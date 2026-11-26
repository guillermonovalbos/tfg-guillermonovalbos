# -*- coding: utf-8 -*-
"""Sensibilidad de la eficiencia inducida al gap (mapa 1, Capítulo 5).

Para cada gap del mapa 1 (gap x stagger a C_L = 0,3713) busca el stagger de
equilibrado (C_My = 0) interpolando linealmente entre los dos stagger que
cambian de signo, y obtiene ahí L/D_i y el margen estático. La sensibilidad
d(L/D_i)/d(g/c) se calcula con numpy.gradient (diferencias centradas de
segundo orden, válidas también con paso no uniforme, y laterales en los
extremos).

Entrada:  04_analisis/tablas_csv/mapa1_v3_CLfijo.csv  (de relanzar_mapas_v3.py)
Salida:   04_analisis/tablas_csv/sensibilidad_gap_v3.csv
"""
from pathlib import Path
import numpy as np, pandas as pd

TAB = Path(__file__).resolve().parents[1] / '04_analisis' / 'tablas_csv'
m = pd.read_csv(TAB / 'mapa1_v3_CLfijo.csv')
filas = []
for g, d in m.groupby('gc'):
    d = d.sort_values('sc'); s = d.sc.values; cm = d.CMy.values
    i = np.where(np.sign(cm[:-1]) != np.sign(cm[1:]))[0][0]
    t = cm[i] / (cm[i] - cm[i + 1]); s_eq = s[i] + t * (s[i + 1] - s[i])
    f = lambda c: np.interp(s_eq, s, d[c].values)
    filas.append(dict(gc=g, s=s_eq, LDi=f('LoD_i'), LDm=d.LoD_i.mean(), SM=-100 * f('dCMy_dCL')))
r = pd.DataFrame(filas)
r['sens'] = np.gradient(r.LDi.values, r.gc.values)
r['sensm'] = np.gradient(r.LDm.values, r.gc.values)
r[['gc', 's', 'LDi', 'LDm', 'SM', 'sens', 'sensm']].to_csv(TAB / 'sensibilidad_gap_v3.csv', index=False)
print(r.round(3).to_string(index=False))
