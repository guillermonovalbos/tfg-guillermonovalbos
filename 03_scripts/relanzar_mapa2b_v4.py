"""
Script: relanzar_mapa2b_v4.py
Descripcion: MAPA 2b. Relanza la zona del optimo del mapa 2 YA CON EL
             DECALAJE DE EQUILIBRADO (Delta i = 0.2 deg) para que la
             restriccion estructural se cumpla con margen en la
             configuracion final.

             Motivo: el optimo del mapa 2 (lambdaS 0.78, RLambda 1.91, sin
             decalaje) toca los dos limites estructurales; al anadir el
             decalaje necesario para SM = 10 % (mapa 3), el ala delantera
             se carga mas y su momento flector supera la referencia
             (+1.7 %), mientras que el de la trasera baja (-2.3 %).
             La estimacion con los datos de los mapas 2 y 3 situa el nuevo
             optimo hacia lambdaS ~ 0.82, RLambda ~ 1.83.

             Malla: lambdaS {0.78, 0.81, 0.84, 0.87}
                    RLambda {1.70, 1.78, 1.86, 1.94}
                    s/c {4.15, 4.35} (dos valores para interpolar CMy = 0
                                      y el margen estatico)
                    g/c = 2.0, Delta i = 0.2 deg  -> 32 casos
             Misma configuracion de VSPAero y angulos adaptativos que los
             mapas 2 y 3 (todos los casos llegan a CL = 0.3713).

Uso (dos ventanas de Simbolo del sistema, 4 nucleos cada una):
    python relanzar_mapa2b_v4.py --parte 1/2 --omp 4
    python relanzar_mapa2b_v4.py --parte 2/2 --omp 4
Reanudacion: los casos con .polar guardado no se recalculan.

Salidas:
    02_resultados_vspaero/mapas_v4/mapa2b_g2_d0c2/<caso>/
    04_analisis/tablas_csv/mapa2b_v4_g2_d0c2_{polares,CLfijo}_pkdeN.csv
"""
import sys, time, argparse, datetime
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import relanzar_mapas_v3 as v3                                  # noqa: E402
from relanzar_mapa2_v4 import correr, alphas_extra, log, ALPHAS_1  # noqa: E402

LAMBDAS  = [0.78, 0.81, 0.84, 0.87]
RLAMBDAS = [1.70, 1.78, 1.86, 1.94]
STAGGERS = [4.15, 4.35]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gc", type=float, default=2.0)
    ap.add_argument("--dec", type=float, default=0.2)
    ap.add_argument("--omp", type=int, default=v3.NUM_CPU)
    ap.add_argument("--parte", default="1/1")
    args = ap.parse_args()
    v3.NUM_CPU = args.omp
    k, N = (int(x) for x in args.parte.split("/"))
    suf = "" if N == 1 else f"_p{k}de{N}"

    etiq = v3.nom(("g", args.gc), ("d", args.dec))
    carpeta = v3.ruta_proyecto / "02_resultados_vspaero" / "mapas_v4" / f"mapa2b_{etiq}"
    tmp = Path(r"C:\vsp_temp_mapa2b_v4") / etiq
    carpeta.mkdir(parents=True, exist_ok=True)
    tmp.mkdir(parents=True, exist_ok=True)
    ruta_log = carpeta / f"registro{suf}.log"
    csv_pol = v3.carpeta_csv / f"mapa2b_v4_{etiq}_polares{suf}.csv"
    csv_cl = v3.carpeta_csv / f"mapa2b_v4_{etiq}_CLfijo{suf}.csv"

    casos = [(v3.nom(("l", l), ("R", R), ("s", s)),
              dict(v3.cfg(s, args.gc, l, R), decalage=args.dec))
             for l in LAMBDAS for R in RLAMBDAS for s in STAGGERS]
    casos = [c for i, c in enumerate(casos) if i % N == k - 1]

    log("=" * 70, ruta_log)
    log(f"MAPA 2b v4: g/c={args.gc} decalaje={args.dec}, parte {k}/{N}, "
        f"{len(casos)} casos, -omp {v3.NUM_CPU}", ruta_log)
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
