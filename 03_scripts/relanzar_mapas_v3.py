"""
Script: relanzar_mapas_v3.py
Descripcion: Relanza los DOS MAPAS PARAMETRICOS del Capitulo 4 (optimizacion)
             y la verificacion del stagger de equilibrio con la configuracion
             numerica VALIDADA de VSPAero (la misma de relanzar_barridos.py):

                 ReCref = 3.71e5, FarDist = 5.0 m, WakeIters = 16,
                 NumWakeNodes = 128, malla M4 (SectTess_U = 30, Tess_W = 41)

             MOTIVO. Los mapas originales (mapa2D_gap_stagger*.py y
             mapa2D_lambdaS_RLambda_v2*.py, 1-2 sep 2026) y
             verificar_stagger_equilibrio.py usaban caso_base.vsp3 sin tocar
             los parametros de VSPAero, es decir, con ReCref = 1e7,
             FarDist = -1 (estela corta automatica) y WakeIters = 3, que el
             estudio de convergencia demostro incorrectos.

             ANGULOS. Toda la optimizacion se evalua a CL = 0.3713 (crucero),
             que cae en AoA_eje ~ 3.3 deg. Basta con AoA_eje = 1..5 deg
             (5 puntos) para interpolar en CL fijo, en lugar de los 15 de los
             barridos univariados. Con esos puntos tambien se obtiene la
             pendiente dCMy/dCL en crucero (estabilidad estatica).

             FASES (en este orden):
               1) verif_stagger: configuracion final (g/c=3.25, lambdaS=0.8,
                  R_Lambda=1.58) con s/c = 3.4, 3.7, 3.95, 4.0, 4.3, 4.6
                  -> 6 casos (resultado rapido del punto de diseno)
               1b) verif_decalage: mismo punto con decalage 0.5..2 deg y
                  s/c 3.4..4.0 -> 12 casos (equilibrado con margen estatico)
               2) mapa1: gap x stagger, mismos niveles que la memoria
                  (base + extension + refino) -> 20 x 5 = 100 casos
               3) mapa2: lambdaS x R_Lambda a g/c=3.25, s/c=3.72, mismos
                  niveles que la memoria (v2 + extension + refino)
                  -> 10 x 14 = 140 casos, empezando por lambdaS <= 1.0
                  (region admisible) y despues el resto.

             REANUDACION. Si el ordenador se apaga o se corta el script,
             basta con volver a lanzarlo: los casos que ya tengan .polar en
             la carpeta de resultados se leen y NO se recalculan.

             SALIDAS:
               02_resultados_vspaero/mapas_v3/<fase>/<caso>/  (.polar .lod
                                                        .vspaero .vsp3 .history)
               04_analisis/tablas_csv/<fase>_v3_polares.csv  (todas las filas)
               04_analisis/tablas_csv/<fase>_v3_CLfijo.csv   (resumen a CL fijo)
               02_resultados_vspaero/mapas_v3/registro_v3.log (tiempos)

Autor: TFG tandem wing
"""

import re
import shutil
import subprocess
import math
import time
import datetime
from pathlib import Path

import numpy as np
import pandas as pd

# =============================================================================
# CONFIGURACION
# =============================================================================

ruta_proyecto = Path(__file__).resolve().parents[1]   # raíz del repositorio
ruta_openvsp  = Path(r"C:\Users\usuario\Desktop\OpenVSP-3.49.0-win64")   # CAMBIAR: carpeta de instalación de OpenVSP

ruta_vspscript = ruta_openvsp / "vspscript.exe"
ruta_vspaero   = ruta_openvsp / "vspaero.exe"

# Misma plantilla y mismo .vspaero de partida que relanzar_barridos.py; los
# parametros numericos se SOBRESCRIBEN mas abajo, no se heredan.
plantilla_vsp3    = ruta_proyecto / "01_modelos" / "caso_base.vsp3"
plantilla_vspaero = ruta_proyecto / "02_resultados_vspaero" / "barrido_stagger" \
                    / "stagger_3c0" / "stagger_3c0.vspaero"

carpeta_temp = Path(r"C:\vsp_temp_mapas_v3")
carpeta_out  = ruta_proyecto / "02_resultados_vspaero" / "mapas_v3"
carpeta_csv  = ruta_proyecto / "04_analisis" / "tablas_csv"
ruta_log     = carpeta_out / "registro_v3.log"

SET_TANDEM = 4
NUM_CPU    = 4          # por proceso; se lanzan 2 procesos en paralelo

# Fases a ejecutar (se pueden quitar para lanzar solo una parte)
FASES = ["verif_stagger", "verif_decalage", "mapa1", "mapa2"]
# Fases que se lanzan solo si se piden por linea de comandos
FASES_EXTRA = ["mapa2_bajo"]

# --- Geometria de referencia (identica a relanzar_barridos.py) --------------
B_ALA   = 1.3
C_ALA   = 0.20
S_ALA   = 0.26
AR_BASE = 6.5
Z_BASE  = 0.04
I_FRONT = 2.0

# --- Malla M4 ----------------------------------------------------------------
NU_M4 = 30
NW_M4 = 41

# --- Estela validada ---------------------------------------------------------
RECREF     = 3.71e5
FARDIST    = 5.0
WAKE_ITERS = 16
NUM_NODOS  = 128

# --- Angulos (eje del modelo) y CL de crucero ------------------------------
ALPHAS = [1, 2, 3, 4, 5]
# Angulos propios de algunas fases. mapa2_bajo: casos de lambdaS = 2.0 con
# R_Lambda >= 1.9, que ya a AoA = 1 deg superan CL = 0.3713 (5 nov 2026).
ALPHAS_FASE = {"mapa2_bajo": [-1, 0, 1, 2]}
CL_OBJ = 0.3713

ID_TESS = {"front_U": "KPRHVJLHERG", "front_W": "SZXNFIATFQD",
           "rear_U":  "GAFYHPABXGF", "rear_W":  "FXDPZLRWHGZ"}


# =============================================================================
# DEFINICION DE LOS CASOS
# =============================================================================

def cfg(sc, gc, lambdaS=1.0, RLambda=1.0):
    return dict(sc=sc, gc=gc, decalage=0.0, lambdaS=lambdaS,
                AR=AR_BASE, RLambda=RLambda, twist=0.0)


def nom(*pares):
    s = "_".join(f"{p}{v:g}" for p, v in pares)
    return s.replace(".", "c").replace("-", "n")


CASOS = {}

# --- Fase 1: verificacion del stagger en el punto de diseno ----------------
CASOS["verif_stagger"] = [
    (nom(("s", sc)), cfg(sc, 3.25, 0.8, 1.58))
    for sc in [3.4, 3.7, 3.95, 4.0, 4.3, 4.6]
]

# --- Fase 1b: decalage x stagger en el punto de diseno ----------------------
# Con placas planas y decalage = 0, Cm(CL=0) ~ 0, por lo que equilibrar
# (Cm = 0 a CL de crucero) obliga a dCm/dCL ~ 0: estabilidad NEUTRA. Para
# equilibrar con margen estatico positivo hace falta Cm0 > 0, es decir,
# decalage > 0 (ala delantera con mas incidencia: i_rear = i_front - decalage).
# Esta fase da los datos para elegir el par (decalage, s/c) que equilibra con
# el margen estatico deseado.
CASOS["verif_decalage"] = [
    (nom(("d", dec), ("s", sc)),
     dict(cfg(sc, 3.25, 0.8, 1.58), decalage=dec))
    for dec in [0.5, 1.0, 1.5, 2.0] for sc in [3.4, 3.7, 4.0]
]

# --- Fase 2: mapa 1, gap x stagger -----------------------------------------
GAPS_M1 = sorted(set(
    [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]          # mapa original
    + [5.0, 6.0, 7.0, 8.0]                                  # extension
    + [2.25, 2.75, 3.25, 3.75, 4.25, 4.5, 4.75]))           # refino
STAGGERS_M1 = [2.0, 3.0, 4.0, 5.0, 6.0]
CASOS["mapa1"] = [
    (nom(("g", gc), ("s", sc)), cfg(sc, gc))
    for gc in GAPS_M1 for sc in STAGGERS_M1
]

# --- Fase 3: mapa 2, lambdaS x R_Lambda ------------------------------------
GC_M2, SC_M2 = 3.25, 3.72
LAMBDAS_M2  = [0.6, 0.7, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0]
RLAMBDAS_M2 = [0.70, 0.85, 1.00, 1.15, 1.30, 1.45, 1.60, 1.75, 1.90,
               2.05, 2.20, 2.35, 2.50, 2.65]
_m2 = [(nom(("l", l), ("R", R)), cfg(SC_M2, GC_M2, l, R))
       for l in LAMBDAS_M2 for R in RLAMBDAS_M2]
# Primero la region admisible (lambdaS <= 1.0), despues el resto
CASOS["mapa2"] = ([c for c in _m2 if c[1]["lambdaS"] <= 1.0]
                  + [c for c in _m2 if c[1]["lambdaS"] > 1.0])
# Casos de mapa2 que no alcanzaron CL = 0.3713 con AoA = 1..5 deg
CASOS["mapa2_bajo"] = [c for c in _m2 if c[1]["lambdaS"] == 2.0
                       and c[1]["RLambda"] >= 1.9]


# =============================================================================
# GEOMETRIA Y EJECUCION (identico a relanzar_barridos.py)
# =============================================================================

def geometria_de(c):
    AR = c["AR"]
    b_front = math.sqrt(AR * S_ALA)
    c_front = b_front / AR
    f = math.sqrt(c["lambdaS"])
    b_rear = b_front * f
    c_rear = c_front * f
    if c["RLambda"] != 1.0:
        S_rear = b_rear * c_rear
        AR_rear = AR * c["RLambda"]
        b_rear = math.sqrt(AR_rear * S_rear)
        c_rear = math.sqrt(S_rear / AR_rear)
    return dict(b_front=b_front, c_front=c_front, b_rear=b_rear,
                c_rear=c_rear, i_rear=I_FRONT - c["decalage"],
                x_rear=c["sc"] * C_ALA, z_rear=Z_BASE + c["gc"] * C_ALA,
                twist=c["twist"])


def sub_id(txt, idp, valor):
    patron = rf'Value="[^"]+"\s+ID="{idp}"'
    nuevo, n = re.subn(patron, f'Value="{valor:.18e}" ID="{idp}"', txt)
    if n != 1:
        raise ValueError(f"Se esperaba 1 sustitucion para ID={idp}, hubo {n}")
    return nuevo


def escribir_vspgeom(ruta_vsp3, c):
    g = geometria_de(c)
    txt = plantilla_vsp3.read_text(encoding="utf-8")
    for k in ("front_U", "rear_U"):
        txt = sub_id(txt, ID_TESS[k], NU_M4)
    for k in ("front_W", "rear_W"):
        txt = sub_id(txt, ID_TESS[k], NW_M4)
    ruta_vsp3.write_text(txt, encoding="utf-8")

    base_str = str(ruta_vsp3.with_suffix("")).replace("\\", "/")
    ruta_str = str(ruta_vsp3).replace("\\", "/")
    script = f'''
void main()
{{
    ReadVSPFile( "{ruta_str}" );
    Update();
    string wf = FindGeom( "WingFront", 0 );
    string wr = FindGeom( "WingRear", 0 );
    SetParmVal( GetParm( wf, "TotalSpan",  "WingGeom" ), {g["b_front"]:.10f} );
    SetParmVal( GetParm( wf, "TotalChord", "WingGeom" ), {g["c_front"]:.10f} );
    SetParmVal( GetParm( wr, "TotalSpan",  "WingGeom" ), {g["b_rear"]:.10f} );
    SetParmVal( GetParm( wr, "TotalChord", "WingGeom" ), {g["c_rear"]:.10f} );
    Update();
    SetParmVal( GetParm( wr, "X_Rel_Location", "XForm" ), {g["x_rear"]:.10f} );
    SetParmVal( GetParm( wr, "Z_Rel_Location", "XForm" ), {g["z_rear"]:.10f} );
    SetParmVal( GetParm( wr, "Y_Rel_Rotation", "XForm" ), {g["i_rear"]:.10f} );
    Update();
    SetParmVal( GetParm( wf, "Twist", "XSec_0" ), 0.0 );
    SetParmVal( GetParm( wf, "Twist", "XSec_1" ), {g["twist"]:.10f} );
    Update();
    Print( "  b_r=" + GetParmVal( GetParm( wr, "TotalSpan",  "WingGeom" ) )
         + " c_r=" + GetParmVal( GetParm( wr, "TotalChord", "WingGeom" ) )
         + " x_r=" + GetParmVal( GetParm( wr, "X_Rel_Location", "XForm" ) )
         + " z_r=" + GetParmVal( GetParm( wr, "Z_Rel_Location", "XForm" ) ) );
    SetComputationFileName( VSPAERO_VSPGEOM_TYPE, "{base_str}.vspgeom" );
    ComputeDegenGeom( {SET_TANDEM}, VSPAERO_VSPGEOM_TYPE );
    string geom_analysis = "VSPAEROComputeGeometry";
    SetAnalysisInputDefaults( geom_analysis );
    string geom_results = ExecAnalysis( geom_analysis );
    Print( "Geometria escrita" );
}}
'''
    ruta_script = ruta_vsp3.with_suffix(".vspscript")
    ruta_script.write_text(script, encoding="utf-8")
    r = subprocess.run([str(ruta_vspscript), "-script", str(ruta_script)],
                       capture_output=True, text=True, cwd=str(ruta_vsp3.parent))
    geom = ruta_vsp3.with_suffix(".vspgeom")
    if not geom.exists():
        print(r.stdout[-2500:]); print(r.stderr[-2500:])
        raise RuntimeError("No se genero el .vspgeom")
    ruta_script.unlink()
    for linea in r.stdout.splitlines():
        if linea.strip().startswith("b_r="):
            print(f"   {linea.strip()}")
    return g


def escribir_vspaero(destino, alphas=None):
    alphas = ALPHAS if alphas is None else alphas
    sref = 2 * S_ALA          # area de referencia comun (0.52 m2)
    txt = plantilla_vspaero.read_text(encoding="utf-8", errors="ignore")
    sust = {"AoA":            ", ".join(f"{a:g}" for a in alphas),
            "ReCref":         f"{RECREF:g}",
            "NumWakeNodes":   f"{NUM_NODOS}",
            "WakeIters":      f"{WAKE_ITERS}",
            "ImplicitWake":   "0",
            "CoreSizeFactor": "1",
            "FarDist":        f"{FARDIST:g}",
            "Sref":           f"{sref:.6f}",
            "Cref":           f"{C_ALA:.6f}",
            "Bref":           f"{B_ALA:.6f}"}
    for clave, valor in sust.items():
        txt, n = re.subn(rf"^{clave}\s*=.*$", f"{clave} = {valor} ", txt,
                         flags=re.MULTILINE)
        if n != 1:
            raise ValueError(f"'{clave}' aparece {n} veces en la plantilla")
    destino.write_text(txt, encoding="utf-8")
    return sref


def lanzar_vspaero(base):
    r = subprocess.run([str(ruta_vspaero), "-omp", str(NUM_CPU), str(base)],
                       capture_output=True, text=True, cwd=str(base.parent))
    polar = base.with_suffix(".polar")
    if not polar.exists():
        print(r.stdout[-3000:]); print(r.stderr[-3000:])
        raise RuntimeError("VSPAero no genero .polar")
    return polar


def leer_polar(polar):
    return pd.read_csv(polar, sep=r"\s+", skiprows=2, header=0)


# =============================================================================
# POSTPROCESO A CL FIJO
# =============================================================================

def a_CL_fijo(d, cl_obj=CL_OBJ):
    """Interpola linealmente en CL entre los dos angulos que rodean cl_obj.
    Devuelve tambien las pendientes locales dCL/dAoA y dCMy/dCL (estabilidad:
    margen estatico = -dCMy/dCL, en fraccion de Cref, respecto a X_cg)."""
    d = d.sort_values("AoA").reset_index(drop=True)
    CL = d["CLtot"].to_numpy()
    if not (CL.min() <= cl_obj <= CL.max()):
        return None
    i = int(np.searchsorted(CL, cl_obj))
    i = min(max(i, 1), len(CL) - 1)
    a, b = d.iloc[i - 1], d.iloc[i]
    t = (cl_obj - a.CLtot) / (b.CLtot - a.CLtot)
    lin = lambda col: a[col] + t * (b[col] - a[col])
    cd = lin("CDtot")
    cdi = lin("CDi")
    return dict(AoA_eje=lin("AoA"), CL=cl_obj, CDtot=cd, CDi=cdi,
                CDo=lin("CDo"), CMy=lin("CMytot"),
                LoD=cl_obj / cd, LoD_i=cl_obj / cdi,
                dCL_dAoA=(b.CLtot - a.CLtot) / (b.AoA - a.AoA),
                dCMy_dCL=(b.CMytot - a.CMytot) / (b.CLtot - a.CLtot))


# =============================================================================
# PRINCIPAL
# =============================================================================

def log(msg):
    linea = f"{datetime.datetime.now():%Y-%m-%d %H:%M:%S}  {msg}"
    print(linea)
    try:
        with open(ruta_log, "a", encoding="utf-8") as f:
            f.write(linea + "\n")
    except OSError:
        pass   # dos procesos escribiendo a la vez: no es critico


def main():
    # Uso: python relanzar_mapas_v3.py [fase ...] [--omp N]
    #   sin fases -> todas, en el orden de FASES
    import sys
    global FASES, NUM_CPU
    args = sys.argv[1:]
    if "--omp" in args:
        i = args.index("--omp")
        NUM_CPU = int(args[i + 1])
        del args[i:i + 2]
    if args:
        desconocidas = [a for a in args if a not in CASOS]
        if desconocidas:
            raise SystemExit(f"Fases desconocidas: {desconocidas}. "
                             f"Validas: {list(CASOS)}")
        FASES = args
    carpeta_temp.mkdir(parents=True, exist_ok=True)
    carpeta_out.mkdir(parents=True, exist_ok=True)
    carpeta_csv.mkdir(parents=True, exist_ok=True)

    total = sum(len(CASOS[f]) for f in FASES)
    log("=" * 70)
    log(f"MAPAS v3 -- fases {FASES}: {total} casos x {len(ALPHAS)} angulos, "
        f"-omp {NUM_CPU}")
    log(f"ReCref={RECREF:g} FarDist={FARDIST} WakeIters={WAKE_ITERS} "
        f"NumWakeNodes={NUM_NODOS} M4={NU_M4}/{NW_M4}")
    log("=" * 70)

    n, tiempos = 0, []
    for fase in FASES:
        casos = CASOS[fase]
        log(f"### FASE {fase}: {len(casos)} casos")
        filas_pol, filas_cl = [], []

        for nombre, c in casos:
            n += 1
            destino = carpeta_out / fase / nombre
            polar_guardada = destino / f"{nombre}.polar"
            g = geometria_de(c)
            info = (f"sc={c['sc']} gc={c['gc']} lambdaS={c['lambdaS']} "
                    f"RLambda={c['RLambda']}")

            if polar_guardada.exists():
                d = leer_polar(polar_guardada)
                log(f"[{n}/{total}] {fase}/{nombre} ya calculado, se lee")
            else:
                d_caso = carpeta_temp / fase / nombre
                d_caso.mkdir(parents=True, exist_ok=True)
                base = d_caso / nombre
                t0 = time.time()
                log(f"[{n}/{total}] {fase}/{nombre}  {info}")
                try:
                    escribir_vspgeom(base.with_suffix(".vsp3"), c)
                    escribir_vspaero(base.with_suffix(".vspaero"),
                                     ALPHAS_FASE.get(fase))
                    polar = lanzar_vspaero(base)
                except (RuntimeError, ValueError, OSError) as e:
                    log(f"   [FALLO] {e}")
                    continue
                destino.mkdir(parents=True, exist_ok=True)
                for ext in (".polar", ".vspaero", ".lod", ".history", ".vsp3"):
                    f = base.with_suffix(ext)
                    if f.exists():
                        shutil.copy(f, destino / f.name)
                shutil.rmtree(d_caso, ignore_errors=True)
                d = leer_polar(destino / f"{nombre}.polar")
                dt = time.time() - t0
                tiempos.append(dt)
                restantes = total - n
                eta = datetime.datetime.now() + datetime.timedelta(
                    seconds=restantes * float(np.mean(tiempos[-10:])))
                log(f"   {dt/60:.1f} min  | quedan {restantes} casos, "
                    f"fin estimado {eta:%a %H:%M}")

            g_extra = {k: v for k, v in g.items() if k not in c}
            for _, r in d.iterrows():
                filas_pol.append(dict(fase=fase, caso=nombre, **c, **g_extra,
                                      AoA=r["AoA"], CLtot=r["CLtot"],
                                      CDi=r["CDi"], CDo=r["CDo"],
                                      CDtot=r["CDtot"], CMytot=r["CMytot"]))
            res = a_CL_fijo(d)
            if res is None:
                log(f"   [AVISO] CL={CL_OBJ} fuera del rango simulado "
                    f"({d.CLtot.min():.3f}-{d.CLtot.max():.3f})")
                res = {}
            else:
                log(f"   CL={CL_OBJ}: AoA={res['AoA_eje']:.2f} "
                    f"L/D={res['LoD']:.2f} L/D_i={res['LoD_i']:.2f} "
                    f"CMy={res['CMy']:+.4f} dCMy/dCL={res['dCMy_dCL']:+.4f}")
            filas_cl.append(dict(fase=fase, caso=nombre, **c, **g_extra, **res))

            # Guardado incremental
            pd.DataFrame(filas_pol).to_csv(
                carpeta_csv / f"{fase}_v3_polares.csv", index=False)
            pd.DataFrame(filas_cl).to_csv(
                carpeta_csv / f"{fase}_v3_CLfijo.csv", index=False)

        log(f">>> FASE {fase} terminada")

    log("COMPLETADO")


if __name__ == "__main__":
    main()
