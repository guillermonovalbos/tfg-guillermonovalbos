"""
Script: relanzar_mapa2_v4.py
Descripcion: Relanza el MAPA 2 (lambdaS x R_Lambda) con la configuracion
             numerica validada, a partir del gap y del stagger que se elijan
             con el mapa 1 (no con los valores antiguos g/c = 3.25,
             s/c = 3.72 que uso mapas_v3).

             Usa las funciones de relanzar_mapas_v3.py (geometria, plantilla
             .vspaero, ejecucion), por lo que la configuracion de VSPAero es
             identica: ReCref = 3.71e5, FarDist = 5, WakeIters = 16,
             NumWakeNodes = 128, malla M4.

             ANGULOS ADAPTATIVOS. Cada caso se calcula primero a
             AoA = 1..5 deg. Si CL = 0.3713 queda fuera del rango obtenido,
             se estima el angulo necesario con un ajuste lineal CL(AoA) y se
             lanza una segunda corrida (<caso>_ext) con angulos enteros
             alrededor de ese valor. Asi TODOS los casos llegan al CL
             objetivo.

             METRICA. Se guardan CDi, CDo y CDtot, pero la eficiencia que se
             usa en la optimizacion es L/D_i = CL/CDi (solo resistencia
             inducida). La resistencia viscosa se estudia con CFD.

Uso (valores por defecto: g/c = 2.0 y s/c = 3.96, elegidos con el mapa 1):
    python relanzar_mapa2_v4.py --parte 1/2 --omp 4
    Dos terminales con 4 nucleos cada una:
    python relanzar_mapa2_v4.py --gc 3.5 --sc 3.75 --omp 4 --parte 1/2
    python relanzar_mapa2_v4.py --gc 3.5 --sc 3.75 --omp 4 --parte 2/2
    (--solo-admisible: calcula solo lambdaS <= 1.0)
Reanudacion: los casos con .polar guardado no se recalculan.

Salidas:
    02_resultados_vspaero/mapas_v4/mapa2_g<gc>_s<sc>/<caso>/
    04_analisis/tablas_csv/mapa2_v4_g<gc>_s<sc>_polares.csv
    04_analisis/tablas_csv/mapa2_v4_g<gc>_s<sc>_CLfijo.csv
"""

import sys
import time
import shutil
import argparse
import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import relanzar_mapas_v3 as v3          # noqa: E402  (no ejecuta main)

LAMBDAS  = [0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
RLAMBDAS = [0.70, 0.85, 1.00, 1.15, 1.30, 1.45, 1.60, 1.75, 1.90,
            2.05, 2.20, 2.35, 2.50, 2.65]
ALPHAS_1 = [1, 2, 3, 4, 5]


def log(msg, ruta_log):
    linea = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S}  {msg}"
    print(linea, flush=True)
    try:
        with open(ruta_log, "a", encoding="utf-8") as f:
            f.write(linea + "\n")
    except OSError:
        pass


def correr(nombre, c, alphas, destino, tmp):
    """Lanza VSPAero para un caso y copia los ficheros a 'destino'."""
    d_caso = tmp / nombre
    d_caso.mkdir(parents=True, exist_ok=True)
    base = d_caso / nombre
    v3.escribir_vspgeom(base.with_suffix(".vsp3"), c)
    v3.escribir_vspaero(base.with_suffix(".vspaero"), alphas)
    v3.lanzar_vspaero(base)
    destino.mkdir(parents=True, exist_ok=True)
    for ext in (".polar", ".vspaero", ".lod", ".history", ".vsp3"):
        f = base.with_suffix(ext)
        if f.exists():
            shutil.copy(f, destino / f.name)
    shutil.rmtree(d_caso, ignore_errors=True)
    return v3.leer_polar(destino / f"{nombre}.polar")


def alphas_extra(d, cl_obj):
    """Angulos enteros alrededor del AoA estimado para cl_obj."""
    p = np.polyfit(d.AoA, d.CLtot, 1)
    a_est = (cl_obj - p[1]) / p[0]
    a0 = int(np.floor(a_est))
    cand = [a0 - 1, a0, a0 + 1, a0 + 2]
    return [a for a in cand if a not in set(d.AoA.round(6))], a_est


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gc", type=float, default=2.0)
    ap.add_argument("--sc", type=float, default=3.96)
    ap.add_argument("--omp", type=int, default=v3.NUM_CPU)
    ap.add_argument("--solo-admisible", action="store_true",
                    help="calcular solo lambdaS <= 1.0")
    ap.add_argument("--parte", default="1/1",
                    help="k/N: reparte los casos entre N terminales "
                         "(caso i -> terminal i mod N). Ej.: --parte 1/2")
    args = ap.parse_args()
    v3.NUM_CPU = args.omp

    etiq = v3.nom(("g", args.gc), ("s", args.sc))
    carpeta = v3.ruta_proyecto / "02_resultados_vspaero" / "mapas_v4" / f"mapa2_{etiq}"
    tmp = Path(r"C:\vsp_temp_mapa2_v4") / etiq
    carpeta.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)
    v3.carpeta_csv.mkdir(parents=True, exist_ok=True)
    k, N = (int(x) for x in args.parte.split("/"))
    suf = "" if N == 1 else f"_p{k}de{N}"
    ruta_log = carpeta / f"registro{suf}.log"
    csv_pol = v3.carpeta_csv / f"mapa2_v4_{etiq}_polares{suf}.csv"
    csv_cl = v3.carpeta_csv / f"mapa2_v4_{etiq}_CLfijo{suf}.csv"

    casos = [(v3.nom(("l", l), ("R", R)), v3.cfg(args.sc, args.gc, l, R))
             for l in LAMBDAS for R in RLAMBDAS]
    casos = ([c for c in casos if c[1]["lambdaS"] <= 1.0]
             + ([] if args.solo_admisible
                else [c for c in casos if c[1]["lambdaS"] > 1.0]))
    casos = [c for i, c in enumerate(casos) if i % N == k - 1]

    log("=" * 70, ruta_log)
    log(f"MAPA 2 v4: g/c={args.gc} s/c={args.sc}, parte {k}/{N}, "
        f"{len(casos)} casos, "
        f"-omp {v3.NUM_CPU}", ruta_log)
    log("=" * 70, ruta_log)

    filas_pol, filas_cl, tiempos = [], [], []
    for n, (nombre, c) in enumerate(casos, 1):
        destino = carpeta / nombre
        t0 = time.time()
        try:
            p1 = destino / f"{nombre}.polar"
            d = (v3.leer_polar(p1) if p1.exists()
                 else correr(nombre, c, ALPHAS_1, destino, tmp))
            # Segunda corrida si el CL objetivo no queda dentro del rango
            n_ext = f"{nombre}_ext"
            p2 = destino / f"{n_ext}.polar"
            if p2.exists():
                d = pd.concat([d, v3.leer_polar(p2)])
            elif not (d.CLtot.min() <= v3.CL_OBJ <= d.CLtot.max()):
                extra, a_est = alphas_extra(d, v3.CL_OBJ)
                log(f"   CL fuera de rango ({d.CLtot.min():.3f}-"
                    f"{d.CLtot.max():.3f}); AoA estimado {a_est:.2f}, "
                    f"se lanzan {extra}", ruta_log)
                d = pd.concat([d, correr(n_ext, c, extra, destino, tmp)])
        except (RuntimeError, ValueError, OSError) as e:
            log(f"[{n}/{len(casos)}] {nombre} [FALLO] {e}", ruta_log)
            continue
        d = (d.drop_duplicates(subset="AoA").sort_values("AoA")
              .reset_index(drop=True))

        g = v3.geometria_de(c)
        g_extra = {k: v for k, v in g.items() if k not in c}
        for _, r in d.iterrows():
            filas_pol.append(dict(caso=nombre, **c, **g_extra, AoA=r["AoA"],
                                  CLtot=r["CLtot"], CDi=r["CDi"],
                                  CDo=r["CDo"], CDtot=r["CDtot"],
                                  CMytot=r["CMytot"]))
        res = v3.a_CL_fijo(d)
        if res is None:
            log(f"[{n}/{len(casos)}] {nombre} [AVISO] CL sigue fuera de "
                f"rango", ruta_log)
            res = {}
        else:
            dt = time.time() - t0
            if dt > 30:
                tiempos.append(dt)
            eta = ""
            if tiempos:
                fin = datetime.datetime.now() + datetime.timedelta(
                    seconds=(len(casos) - n) * float(np.mean(tiempos[-10:])))
                eta = f" | fin estimado {fin:%a %H:%M}"
            log(f"[{n}/{len(casos)}] {nombre}: AoA={res['AoA_eje']:.2f} "
                f"L/D_i={res['LoD_i']:.2f} CMy={res['CMy']:+.4f} "
                f"dCMy/dCL={res['dCMy_dCL']:+.4f}{eta}", ruta_log)
        filas_cl.append(dict(caso=nombre, **c, **g_extra, **res))
        pd.DataFrame(filas_pol).to_csv(csv_pol, index=False)
        pd.DataFrame(filas_cl).to_csv(csv_cl, index=False)

    log("COMPLETADO", ruta_log)


if __name__ == "__main__":
    main()
