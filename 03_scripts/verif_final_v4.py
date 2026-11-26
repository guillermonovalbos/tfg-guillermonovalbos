"""
verif_final_v4.py
Verifica con VSPAero la configuracion final elegida a partir del mapa 3
(interpolada del mapa 2b): g/c = 2.0, lambdaS = 0.82, R_Lambda = 1.82,
decalaje 0.2 deg, s/c = 4.15. Comprueba CMy ~ 0 y SM ~ 10 % a CL = 0.3713.
Uso:  python verif_final_v4.py --omp 8
Salida: 02_resultados_vspaero/mapas_v4/verif_final/<caso>/ y
        04_analisis/tablas_csv/verif_final_v4.csv
"""
import sys, argparse
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import relanzar_mapas_v3 as v3
from relanzar_mapa2_v4 import correr, alphas_extra, ALPHAS_1

ap = argparse.ArgumentParser()
ap.add_argument("--omp", type=int, default=v3.NUM_CPU)
ap.add_argument("--dec", type=float, default=0.2)
ap.add_argument("--sc", type=float, default=4.15)
ap.add_argument("--lS", type=float, default=0.82)
ap.add_argument("--RL", type=float, default=1.82)
a = ap.parse_args(); v3.NUM_CPU = a.omp
c = dict(v3.cfg(a.sc, 2.0, a.lS, a.RL), decalage=a.dec)
nombre = v3.nom(("l", a.lS), ("R", a.RL), ("d", a.dec), ("s", a.sc))
car = v3.ruta_proyecto / "02_resultados_vspaero" / "mapas_v4" / "verif_final"
tmp = Path(r"C:\vsp_temp_verif_final")
destino = car / nombre; tmp.mkdir(parents=True, exist_ok=True)
p1 = destino / f"{nombre}.polar"
d = v3.leer_polar(p1) if p1.exists() else correr(nombre, c, [2, 3, 4], destino, tmp)
if not (d.CLtot.min() <= v3.CL_OBJ <= d.CLtot.max()):
    extra, _ = alphas_extra(d, v3.CL_OBJ)
    d = pd.concat([d, correr(nombre + "_ext", c, extra, destino, tmp)])
d = d.drop_duplicates(subset="AoA").sort_values("AoA").reset_index(drop=True)
res = v3.a_CL_fijo(d)
print(nombre, res)
pd.DataFrame([dict(caso=nombre, **c, **(res or {}))]).to_csv(
    v3.carpeta_csv / "verif_final_v4.csv", index=False)
