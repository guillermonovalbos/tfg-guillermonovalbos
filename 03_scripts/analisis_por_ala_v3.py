"""
analisis_por_ala_v3.py
Analisis por ala (CL de cada ala, momento flector en la raiz) de los casos
de mapas_v3 a CL total = 0.3713. Mismo metodo que
analisis_por_ala_lambdaS_RLambda_v2_CLfijo.py (lectura de .lod e
interpolacion lineal de la distribucion entre los dos alpha que rodean el
de crucero).

Mflec = sum(|Cl_i dA_i| |y_i|) / Sref  (semiala y>0)  ->  M_raiz/(q Sref) [m]
Uso: python analisis_por_ala_v3.py   (desde 03_scripts o cualquier carpeta)
"""
from pathlib import Path
import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parents[2] if "06_memoria" in str(Path(__file__)) else Path.cwd()
ruta_proyecto = Path(__file__).resolve().parents[1]   # raíz del repositorio
carpeta = ruta_proyecto / "02_resultados_vspaero" / "mapas_v3"
salida = ruta_proyecto / "04_analisis" / "tablas_csv"
SREF, CREF, CL_OBJ = 0.52, 0.20, 0.3713


def leer_polar(p):
    return pd.read_csv(p, sep=r"\s+", skiprows=2, header=0)


def alpha_para_CL(df, cl):
    df = df.sort_values("AoA")
    if not (df.CLtot.min() <= cl <= df.CLtot.max()):
        return None
    return float(np.interp(cl, df.CLtot, df.AoA))


def leer_lod_bloque(lineas, i0, i1):
    filas = []
    for l in lineas[i0 + 1:i1]:
        s = l.strip()
        if not s or s[0] in "*#" or s.startswith("Sref"):
            continue
        p = l.split()
        if len(p) < 32:
            continue
        try:
            filas.append([int(p[1]), float(p[3]), float(p[4]), float(p[9]),
                          float(p[11]), float(p[30])])
        except ValueError:
            continue
    return pd.DataFrame(filas, columns=["comp", "Xavg", "Yavg", "dArea", "Cl", "Cmy"])


def leer_lod(p):
    lineas = Path(p).read_text().split("\n")
    heads = []
    for i, l in enumerate(lineas):
        if l.strip().startswith("Iter") and "VortexSheet" in l:
            a = None
            for j in range(i, max(0, i - 25), -1):
                if lineas[j].strip().startswith("AoA_"):
                    a = float(lineas[j].split()[1]); break
            heads.append((a, i))
    bloques = {}
    for a, hi in heads:
        sig = [i for _, i in heads if i > hi]
        df = leer_lod_bloque(lineas, hi, min(sig) if sig else len(lineas))
        bloques[a] = {c: df[df.comp == c].sort_values("Yavg").reset_index(drop=True)
                      for c in sorted(df.comp.unique())}
    return bloques


def interp(bloques, a):
    al = sorted(bloques)
    if a < al[0] or a > al[-1]:
        return None
    lo = max(x for x in al if x <= a); hi = min(x for x in al if x >= a)
    if lo == hi:
        return bloques[lo]
    t = (a - lo) / (hi - lo); out = {}
    for c in bloques[lo]:
        d0, d1 = bloques[lo][c], bloques[hi][c]
        if len(d0) != len(d1):
            return None
        d = d0.copy()
        for col in ["Xavg", "Yavg", "dArea", "Cl", "Cmy"]:
            d[col] = d0[col].values + t * (d1[col].values - d0[col].values)
        out[c] = d
    return out


def metricas(d):
    Lp = d.Cl.values * d.dArea.values; y = d.Yavg.values; m = y > 0
    return Lp.sum() / SREF, (np.abs(Lp[m]) * np.abs(y[m])).sum() / SREF


if __name__ == "__main__":   # al importarlo solo se usan las funciones
    filas = []
    for fase in ["mapa1", "mapa2", "verif_stagger", "verif_decalage"]:
        for d in sorted((carpeta / fase).iterdir()):
            pol, lod = d / f"{d.name}.polar", d / f"{d.name}.lod"
            if not (pol.exists() and lod.exists()):
                continue
            a = alpha_para_CL(leer_polar(pol), CL_OBJ)
            if a is None:
                continue
            dist = interp(leer_lod(lod), a)
            if dist is None or len(dist) < 2:
                continue
            comps = sorted(dist)
            cl1, m1 = metricas(dist[comps[0]]); cl2, m2 = metricas(dist[comps[1]])
            filas.append(dict(fase=fase, caso=d.name, AoA_eje=a, CL1=cl1, CL2=cl2,
                              Mflec_ala1=m1, Mflec_ala2=m2))
    df = pd.DataFrame(filas)
    df.to_csv(salida / "por_ala_v3_CLfijo.csv", index=False)
    print(df.groupby("fase").size())
    print(df.head())
