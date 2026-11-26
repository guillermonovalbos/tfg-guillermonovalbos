"""
Script: relanzar_mapa3_v4.py
Descripcion: MAPA 3 (decalaje x stagger) en el optimo del mapa 2.

             Objetivo: equilibrar la configuracion (CMy = 0 a CL = 0.3713)
             con margen estatico >= 10 % y con el ala delantera entrando en
             perdida antes que la trasera, perdiendo la menor eficiencia
             inducida posible.
               - El decalaje (i_delantera - i_trasera > 0) carga mas el ala
                 delantera: da margen estatico y adelanta su perdida, pero
                 aleja el reparto de carga del optimo de resistencia inducida.
               - El stagger desplaza el punto de equilibrio.

             Usa las mismas funciones y configuracion de VSPAero que
             relanzar_mapas_v3.py y relanzar_mapa2_v4.py (angulos
             adaptativos incluidos: todos los casos llegan a CL = 0.3713).

Uso (lambdaS y R_Lambda del optimo del mapa 2; g/c = 2.0 por defecto):
    Terminal 1: python relanzar_mapa3_v4.py --lambdaS 0.78 --RLambda 1.9 --omp 4 --parte 1/2
    Terminal 2: python relanzar_mapa3_v4.py --lambdaS 0.78 --RLambda 1.9 --omp 4 --parte 2/2
Reanudacion: los casos con .polar guardado no se recalculan.

Salidas:
    02_resultados_vspaero/mapas_v4/mapa3_<etiqueta>/<caso>/
    04_analisis/tablas_csv/mapa3_v4_<etiqueta>_polares[_pkdeN].csv
    04_analisis/tablas_csv/mapa3_v4_<etiqueta>_CLfijo[_pkdeN].csv
"""

import sys
import time
import argparse
import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import relanzar_mapas_v3 as v3                       # noqa: E402
from relanzar_mapa2_v4 import correr, alphas_extra, log, ALPHAS_1  # noqa: E402

DECALAJES = [0.0, 0.5, 1.0, 1.5, 2.0]                      # grados
STAGGERS  = [3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0, 5.2, 5.4]  # s/c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--lambdaS", type=float, required=True)
    ap.add_argument("--RLambda", type=float, required=True)
    ap.add_argument("--gc", type=float, default=2.0)
    ap.add_argument("--omp", type=int, default=v3.NUM_CPU)
    ap.add_argument("--parte", default="1/1")
    args = ap.parse_args()
    v3.NUM_CPU = args.omp
    k, N = (int(x) for x in args.parte.split("/"))
    suf = "" if N == 1 else f"_p{k}de{N}"

    etiq = v3.nom(("g", args.gc), ("l", args.lambdaS), ("R", args.RLambda))
    carpeta = v3.ruta_proyecto / "02_resultados_vspaero" / "mapas_v4" / f"mapa3_{etiq}"
    tmp = Path(r"C:\vsp_temp_mapa3_v4") / etiq
    carpeta.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)
    ruta_log = carpeta / f"registro{suf}.log"
    csv_pol = v3.carpeta_csv / f"mapa3_v4_{etiq}_polares{suf}.csv"
    csv_cl = v3.carpeta_csv / f"mapa3_v4_{etiq}_CLfijo{suf}.csv"

    casos = [(v3.nom(("d", d), ("s", s)),
              dict(v3.cfg(s, args.gc, args.lambdaS, args.RLambda), decalage=d))
             for d in DECALAJES for s in STAGGERS]
    casos = [c for i, c in enumerate(casos) if i % N == k - 1]

    log("=" * 70, ruta_log)
    log(f"MAPA 3 v4: g/c={args.gc} lambdaS={args.lambdaS} "
        f"RLambda={args.RLambda}, parte {k}/{N}, {len(casos)} casos, "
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
            n_ext = f"{nombre}_ext"
            p2 = destino / f"{n_ext}.polar"
            if p2.exists():
                d = pd.concat([d, v3.leer_polar(p2)])
            elif not (d.CLtot.min() <= v3.CL_OBJ <= d.CLtot.max()):
                extra, a_est = alphas_extra(d, v3.CL_OBJ)
                log(f"   CL fuera de rango; AoA estimado {a_est:.2f}, "
                    f"se lanzan {extra}", ruta_log)
                d = pd.concat([d, correr(n_ext, c, extra, destino, tmp)])
        except (RuntimeError, ValueError, OSError) as e:
            log(f"[{n}/{len(casos)}] {nombre} [FALLO] {e}", ruta_log)
            continue
        d = (d.drop_duplicates(subset="AoA").sort_values("AoA")
              .reset_index(drop=True))
        g = v3.geometria_de(c)
        g_extra = {kk: v for kk, v in g.items() if kk not in c}
        for _, r in d.iterrows():
            filas_pol.append(dict(caso=nombre, **c, **g_extra, AoA=r["AoA"],
                                  CLtot=r["CLtot"], CDi=r["CDi"],
                                  CDo=r["CDo"], CDtot=r["CDtot"],
                                  CMytot=r["CMytot"]))
        res = v3.a_CL_fijo(d) or {}
        dt = time.time() - t0
        if dt > 30:
            tiempos.append(dt)
        eta = ""
        if tiempos:
            fin = datetime.datetime.now() + datetime.timedelta(
                seconds=(len(casos) - n) * float(np.mean(tiempos[-10:])))
            eta = f" | fin estimado {fin:%a %H:%M}"
        if res:
            log(f"[{n}/{len(casos)}] {nombre}: L/D_i={res['LoD_i']:.2f} "
                f"CMy={res['CMy']:+.4f} dCMy/dCL={res['dCMy_dCL']:+.4f}{eta}",
                ruta_log)
        else:
            log(f"[{n}/{len(casos)}] {nombre} [AVISO] CL fuera de rango", ruta_log)
        filas_cl.append(dict(caso=nombre, **c, **g_extra, **res))
        pd.DataFrame(filas_pol).to_csv(csv_pol, index=False)
        pd.DataFrame(filas_cl).to_csv(csv_cl, index=False)

    log("COMPLETADO", ruta_log)


if __name__ == "__main__":
    main()
