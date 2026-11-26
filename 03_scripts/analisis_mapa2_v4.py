"""
analisis_mapa2_v4.py
Une las dos partes del mapa 2 v4, calcula por ala (CL propio, momento
flector en la raiz) a CL = 0.3713 desde los .lod (incluidos los _ext) y
guarda 04_analisis/tablas_csv/mapa2_v4_g2_s3c96_completo.csv
Mflec = sum(|Cl dA| |y|)/Sref (semiala y>0) -> M_raiz/(q Sref) [m]
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analisis_por_ala_v3 as a3

base = a3.ruta_proyecto
tab = base / "04_analisis" / "tablas_csv"
car = base / "02_resultados_vspaero" / "mapas_v4" / "mapa2_g2_s3c96"
df = pd.concat([pd.read_csv(tab / f"mapa2_v4_g2_s3c96_CLfijo_p{k}de2.csv") for k in (1, 2)])
pol = pd.concat([pd.read_csv(tab / f"mapa2_v4_g2_s3c96_polares_p{k}de2.csv") for k in (1, 2)])
filas = []
for caso in df.caso:
    d = car / caso
    p = pol[pol.caso == caso].rename(columns={})
    a = a3.alpha_para_CL(p[["AoA", "CLtot"]], a3.CL_OBJ)
    bl = {}
    for lod in [d / f"{caso}.lod", d / f"{caso}_ext.lod"]:
        if lod.exists():
            bl.update(a3.leer_lod(lod))
    dist = a3.interp(bl, a) if a is not None else None
    if dist is None:
        filas.append(dict(caso=caso)); continue
    c = sorted(dist)
    cl1, m1 = a3.metricas(dist[c[0]]); cl2, m2 = a3.metricas(dist[c[1]])
    # pico de cl local de cada ala
    pk1 = dist[c[0]].Cl.max(); pk2 = dist[c[1]].Cl.max()
    filas.append(dict(caso=caso, CL1=cl1, CL2=cl2, Mflec_ala1=m1, Mflec_ala2=m2,
                      cl_pico1=pk1, cl_pico2=pk2))
r = df.merge(pd.DataFrame(filas), on="caso")
r["S2"] = r.b_rear * r.c_rear
r["CL1_propio"] = r.CL1 * a3.SREF / 0.26
r["CL2_propio"] = r.CL2 * a3.SREF / r.S2
r.to_csv(tab / "mapa2_v4_g2_s3c96_completo.csv", index=False)
print(len(r), r.CL.isna().sum(), r.Mflec_ala1.isna().sum())
