"""
analisis_mapa3_v4.py
Une las dos partes del mapa 3 v4 (decalaje x stagger en el optimo del mapa 2)
y calcula por ala, a CL = 0.3713 (desde los .lod, incluidos los _ext):
  CL1, CL2 (sobre Sref), CL propio de cada ala (sobre su superficie),
  cl local maximo de cada ala y momento flector en la raiz adimensional
  Mflec = sum(|Cl dA| |y|)/Sref (semiala y>0) -> M_raiz/(q Sref) [m].
Ademas calcula CM0 = CMy - (dCMy/dCL) CL (momento a sustentacion nula).
Salida: 04_analisis/tablas_csv/mapa3_v4_g2_l0c78_R1c9_completo.csv
Las funciones de lectura se toman de analisis_por_ala_v3.py (sin ejecutar su bucle).
"""
from pathlib import Path
import numpy as np, pandas as pd

aqui = Path(__file__).resolve().parent
src = (aqui / "analisis_por_ala_v3.py").read_text(encoding="utf-8")
ns = {"__file__": str(aqui / "analisis_por_ala_v3.py")}
exec(src.split("\nfilas = []")[0], ns)

base = ns["ruta_proyecto"] if "ruta_proyecto" in ns else aqui.parent
tab = aqui.parent / "04_analisis" / "tablas_csv"
car = aqui.parent / "02_resultados_vspaero" / "mapas_v4" / "mapa3_g2_l0c78_R1c9"
et = "mapa3_v4_g2_l0c78_R1c9"
df = pd.concat([pd.read_csv(tab / f"{et}_CLfijo_p{k}de2.csv") for k in (1, 2)])
pol = pd.concat([pd.read_csv(tab / f"{et}_polares_p{k}de2.csv") for k in (1, 2)])
filas = []
for caso in df.caso:
    d = car / caso
    p = pol[pol.caso == caso]
    a = ns["alpha_para_CL"](p[["AoA", "CLtot"]], ns["CL_OBJ"])
    bl = {}
    for lod in [d / f"{caso}.lod", d / f"{caso}_ext.lod"]:
        if lod.exists():
            bl.update(ns["leer_lod"](lod))
    dist = ns["interp"](bl, a) if a is not None else None
    if dist is None:
        filas.append(dict(caso=caso)); continue
    c = sorted(dist)
    cl1, m1 = ns["metricas"](dist[c[0]]); cl2, m2 = ns["metricas"](dist[c[1]])
    filas.append(dict(caso=caso, CL1=cl1, CL2=cl2, Mflec_ala1=m1, Mflec_ala2=m2,
                      cl_pico1=dist[c[0]].Cl.max(), cl_pico2=dist[c[1]].Cl.max()))
r = df.merge(pd.DataFrame(filas), on="caso")
SREF = ns["SREF"]
r["S1"] = r.b_front * r.c_front
r["S2"] = r.b_rear * r.c_rear
r["CL1_propio"] = r.CL1 * SREF / r.S1
r["CL2_propio"] = r.CL2 * SREF / r.S2
r["ratio_perdida"] = r.CL2_propio / r.CL1_propio
r["SM"] = -r.dCMy_dCL
r["CM0"] = r.CMy - r.dCMy_dCL * r.CL
r.to_csv(tab / f"{et}_completo.csv", index=False)
print(len(r), r.CL1.isna().sum())
