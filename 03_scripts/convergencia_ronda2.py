"""
Script: convergencia_ronda2.py
Descripcion: Segunda ronda del estudio de convergencia.

             CAMBIO DE METODO respecto a la ronda 1: las fases ya NO parten
             todas del mismo punto de referencia, sino que se ENCADENAN. Cada
             fase arranca con los valores que la fase anterior ha declarado
             convergidos. En la ronda 1 las series espaciales se corrieron con
             WakeIters=3 y NumWakeNodes=8, valores que resultaron no
             convergidos, lo que invalido esas series.

             El script se ejecuta por ETAPAS. Tras cada etapa hay que mirar el
             resultado, fijar el valor convergido en la constante indicada y
             lanzar la siguiente. No se puede automatizar: la decision de
             "esto ya converge" es un juicio, no un umbral ciego.

Etapas:
   1  NumWakeNodes = 32, 64, 128, 256   con WakeIters = 16
      -> fijar NODOS_CONV y pasar a la etapa 2
   2  WakeIters = 8, 12, 16, 24         con NumWakeNodes = NODOS_CONV
      -> fijar ITERS_CONV y pasar a la etapa 3
   3  A1 (envergadura) + F (Richardson) con la estela convergida
      -> fijar FU_CONV y pasar a la etapa 4
   4  E (staggers 3, 4, 5 x 3 mallas)   con todo convergido
      -> comprobar si el orden relativo se estabiliza

Uso:
   Cambiar ETAPA = 1, ejecutar, mirar resultados, fijar NODOS_CONV,
   cambiar ETAPA = 2, ejecutar... y asi sucesivamente.

Autor: TFG tandem wing
"""

import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

# =============================================================================
# QUE ETAPA LANZAR  ---  CAMBIAR ESTO EN CADA PASADA
# =============================================================================

ETAPA = 1
SUFIJO = "cd"   # etiqueta del CSV de salida, para no sobrescribir

# Valores que se van fijando al terminar cada etapa.
# Etapa 1 -> rellenar NODOS_CONV
# Etapa 2 -> rellenar ITERS_CONV
# Etapa 3 -> rellenar FU_CONV
FARDIST_CONV = 5.0    # longitud de estela [m]. La etapa 1a la confirma.
NODOS_CONV   = None   # p.ej. 128
ITERS_CONV   = None   # p.ej. 16
FU_CONV      = None   # p.ej. 1.5

# =============================================================================
# CONFIGURACION  ---  MISMAS RUTAS QUE EL SCRIPT DE LA RONDA 1
# =============================================================================

ruta_proyecto = Path(__file__).resolve().parents[1]   # raíz del repositorio
ruta_openvsp  = Path(r"C:\Users\usuario\Desktop\OpenVSP-3.49.0-win64")   # CAMBIAR: carpeta de instalación de OpenVSP

ruta_vspscript = ruta_openvsp / "vspscript.exe"
ruta_vspaero   = ruta_openvsp / "vspaero.exe"

plantilla_vsp3    = ruta_proyecto / "01_modelos" / "caso_base.vsp3"
plantilla_vspaero = ruta_proyecto / "02_resultados_vspaero" / "barrido_stagger" \
                    / "stagger_3c0" / "stagger_3c0.vspaero"

carpeta_temp = Path(r"C:\vsp_temp_conv2")
carpeta_out  = ruta_proyecto / "02_resultados_vspaero" / "convergencia_r2"

ID_STAGGER = "ENHJNEGGEXV"
ID_X_ABS   = "GMVOMNETQQH"
ID_GAP     = "LDCLOLUJNVP"
ID_Z_ABS   = "WGVKFLMHUVV"
Z_BASE     = 0.04

ID_TESS = {"front_U": "KPRHVJLHERG", "front_W": "SZXNFIATFQD",
           "rear_U":  "GAFYHPABXGF", "rear_W":  "FXDPZLRWHGZ"}

U_REF, W_REF = 30, 41
SET_TANDEM   = 4
CUERDA_REF   = 0.20
NUM_CPU      = 4

ALPHAS = [4.0, 10.0]
RECREF = 3.71e5

# Teselacion en cuerda: la ronda 1 demostro que Tess_W=41 converge de sobra
# (variacion de CL < 0.3 % en todo el barrido), asi que se deja fija.
FW_FIJO = 1.0

# =============================================================================
# MATRIZ SEGUN ETAPA
# =============================================================================

def caso(nombre, sc=3.0, gc=0.0, fU=1.0, fW=FW_FIJO,
         WakeIters=16, NumWakeNodes=64, FarDist=FARDIST_CONV):
    return dict(nombre=nombre, sc=sc, gc=gc, fU=fU, fW=fW,
                WakeIters=WakeIters, NumWakeNodes=NumWakeNodes,
                ImplicitWake=0, CoreSizeFactor=1.0, FarDist=FarDist,
                alphas=ALPHAS)


def construir_matriz():
    M = []

    if ETAPA == 1:
        # Las series 1a (longitud de estela) y 1b (resolucion) ya se corrieron.
        # 1a fijo FarDist = 5 m. 1b no convergio, asi que ahora hay que
        # distinguir entre dos causas posibles:
        #
        # 1c: barrido de nodos con las ALAS SEPARADAS (g/c = 1.5). Si aqui
        #     converge y a g/c = 0 no, la configuracion coplanar es singular:
        #     el ala trasera yace sobre la lamina de torbellinos del ala
        #     delantera y la velocidad inducida sobre ella no esta definida.
        for nn in [32, 64, 128]:
            M.append(caso(f"R2_E1c_g1c5_NN{nn}", gc=1.5, FarDist=5.0,
                          NumWakeNodes=nn, WakeIters=16))
        # 1d: 128 nodos con relajacion creciente. Mas nodos dan a la estela mas
        #     grados de libertad y pueden exigir mas iteraciones. Si el
        #     resultado se estabiliza al subir WakeIters, el problema era
        #     simplemente falta de relajacion.
        for it in [16, 32, 48]:
            M.append(caso(f"R2_E1d_IT{it}", FarDist=5.0,
                          NumWakeNodes=128, WakeIters=it))

    elif ETAPA == 2:
        _check(NODOS_CONV, "NODOS_CONV")
        for it in [8, 12, 16, 24]:
            M.append(caso(f"R2_E2_IT{it}", WakeIters=it,
                          NumWakeNodes=NODOS_CONV))

    elif ETAPA == 3:
        _check(NODOS_CONV, "NODOS_CONV"); _check(ITERS_CONV, "ITERS_CONV")
        # A1: envergadura, ahora con la estela convergida
        for fU in [0.5, 0.67, 1.0, 1.5, 2.0, 3.0]:
            M.append(caso(f"R2_E3_fU{fU:g}".replace(".", "p"), fU=fU,
                          WakeIters=ITERS_CONV, NumWakeNodes=NODOS_CONV))
        # F: triplete de Richardson con r = 2 sobre la envergadura
        for niv, f in [("gruesa", 0.5), ("media", 1.0), ("fina", 2.0)]:
            M.append(caso(f"R2_E3_F_{niv}", fU=f,
                          WakeIters=ITERS_CONV, NumWakeNodes=NODOS_CONV))

    elif ETAPA == 4:
        _check(NODOS_CONV, "NODOS_CONV"); _check(ITERS_CONV, "ITERS_CONV")
        _check(FU_CONV, "FU_CONV")
        # E: tres staggers x tres mallas, con todo lo demas convergido
        for sc in [3.0, 4.0, 5.0]:
            for niv, mult in [("gruesa", 0.5), ("media", 1.0), ("fina", 2.0)]:
                M.append(caso(f"R2_E4_s{sc:g}_{niv}".replace(".", "c"),
                              sc=sc, fU=FU_CONV * mult,
                              WakeIters=ITERS_CONV, NumWakeNodes=NODOS_CONV))
        # Control: el mismo triplete con las alas separadas, para ver si el
        # requisito se relaja cuando la interferencia se debilita.
        for niv, mult in [("gruesa", 0.5), ("media", 1.0), ("fina", 2.0)]:
            M.append(caso(f"R2_E4_g1c5_{niv}", gc=1.5, fU=FU_CONV * mult,
                          WakeIters=ITERS_CONV, NumWakeNodes=NODOS_CONV))
    else:
        raise ValueError("ETAPA debe ser 1, 2, 3 o 4")

    return M


def _check(valor, nombre):
    if valor is None:
        raise ValueError(f"Fija {nombre} con el resultado de la etapa anterior "
                         f"antes de lanzar la etapa {ETAPA}")


# =============================================================================
# FUNCIONES (identicas a la ronda 1)
# =============================================================================

def sub_id(txt, idp, valor):
    patron = rf'Value="[^"]+"\s+ID="{idp}"'
    nuevo, n = re.subn(patron, f'Value="{valor:.18e}" ID="{idp}"', txt)
    if n != 1:
        raise ValueError(f"Se esperaba 1 sustitucion para ID={idp}, hubo {n}")
    return nuevo


def escribir_vspgeom(ruta_vsp3, cfg):
    txt = plantilla_vsp3.read_text(encoding="utf-8")

    nU = max(2, round(U_REF * cfg["fU"]))
    nW = max(5, round(W_REF * cfg["fW"]))
    for k in ("front_U", "rear_U"):
        txt = sub_id(txt, ID_TESS[k], nU)
    for k in ("front_W", "rear_W"):
        txt = sub_id(txt, ID_TESS[k], nW)

    txt = sub_id(txt, ID_STAGGER, cfg["sc"] * CUERDA_REF)
    txt = sub_id(txt, ID_X_ABS,   cfg["sc"] * CUERDA_REF)
    if cfg["gc"] != 0.0:
        txt = sub_id(txt, ID_GAP,   Z_BASE + cfg["gc"] * CUERDA_REF)
        txt = sub_id(txt, ID_Z_ABS, Z_BASE + cfg["gc"] * CUERDA_REF)

    ruta_vsp3.write_text(txt, encoding="utf-8")

    base_str = str(ruta_vsp3.with_suffix("")).replace("\\", "/")
    ruta_str = str(ruta_vsp3).replace("\\", "/")
    script = f'''
void main()
{{
    ReadVSPFile( "{ruta_str}" );
    Update();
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
        print(r.stdout[-2000:]); print(r.stderr[-2000:])
        raise RuntimeError("No se genero el .vspgeom")
    ruta_script.unlink()
    return geom, nU, nW


def escribir_vspaero(destino, cfg):
    txt = plantilla_vspaero.read_text(encoding="utf-8", errors="ignore")
    sust = {"AoA":            ", ".join(f"{a:g}" for a in cfg["alphas"]),
            "ReCref":         f"{RECREF:g}",
            "NumWakeNodes":   f"{int(cfg['NumWakeNodes'])}",
            "WakeIters":      f"{int(cfg['WakeIters'])}",
            "ImplicitWake":   f"{int(cfg['ImplicitWake'])}",
            "CoreSizeFactor": f"{cfg['CoreSizeFactor']:g}",
            "FarDist":        f"{cfg['FarDist']:g}"}
    for clave, valor in sust.items():
        txt, n = re.subn(rf"^{clave}\s*=.*$", f"{clave} = {valor} ", txt,
                         flags=re.MULTILINE)
        if n != 1:
            raise ValueError(f"'{clave}' aparece {n} veces en la plantilla")
    destino.write_text(txt, encoding="utf-8")


def lanzar_vspaero(base):
    r = subprocess.run([str(ruta_vspaero), "-omp", str(NUM_CPU), str(base)],
                       capture_output=True, text=True, cwd=str(base.parent))
    polar = base.with_suffix(".polar")
    if not polar.exists():
        print(r.stdout[-3000:]); print(r.stderr[-3000:])
        raise RuntimeError("VSPAero no genero .polar")
    return polar


def contar_paneles(geom):
    try:
        with open(geom, errors="ignore") as f:
            for l in f:
                p = l.split()
                if len(p) >= 2 and all(x.isdigit() for x in p[:2]):
                    return int(p[1])
    except Exception:
        pass
    return None


# =============================================================================
# RESUMEN EN PANTALLA AL TERMINAR LA ETAPA
# =============================================================================

def resumen(df):
    t = df[df.AoA == 4.0].copy()
    if t.empty:
        return
    if ETAPA == 1:
        # la etapa 1 tiene dos series: 1a (FarDist) y 1b (NumWakeNodes)
        for sub, eje_s in [("R2_E1c", "NumWakeNodes"), ("R2_E1d", "WakeIters")]:
            s = t[t.nombre.str.startswith(sub)].sort_values(eje_s)
            if s.empty:
                continue
            titulo = ("1c - Nodos con ALAS SEPARADAS (g/c = 1.5)"
                      if sub == "R2_E1c"
                      else "1d - Relajacion con 128 nodos, g/c = 0")
            print(f"\n{'=' * 72}\nETAPA {titulo}\n{'=' * 72}")
            o = s[[eje_s, "CLtot", "CDi", "CMytot"]].copy()
            o["dCL_%"] = 100 * s.CLtot.pct_change().values
            o["dCDi_%"] = 100 * s.CDi.pct_change().values
            o["dCMy"] = s.CMytot.diff().values
            print(o.to_string(index=False, float_format=lambda x: f"{x:.6f}"))
        print("\nCriterios:  CL < 0.5 %   CDi < 1 %   CMy < 0.005 (absoluto)")
        print("Si 1c converge y 1d no, la configuracion coplanar es singular.")
        print("Si 1d se estabiliza, bastaba con mas relajacion.")
        return

    eje = {2: "WakeIters", 3: "fU", 4: "sc"}[ETAPA]
    t = t.sort_values(eje)

    print(f"\n{'=' * 72}\nRESUMEN ETAPA {ETAPA}  (alpha = 4 deg)\n{'=' * 72}")
    cols = [eje, "paneles", "CLtot", "CDi", "CMytot"]
    if ETAPA == 4:
        cols = ["nombre", "sc", "fU", "CLtot", "CDi", "CMytot"]
    out = t[cols].copy()

    if ETAPA in (2, 3):
        out["dCL_%"] = 100 * t.CLtot.pct_change().values
        out["dCDi_%"] = 100 * t.CDi.pct_change().values
        out["dCMy"] = t.CMytot.diff().values
    print(out.to_string(index=False, float_format=lambda x: f"{x:.6f}"))

    if ETAPA in (2, 3) and len(t) >= 3:
        print("\nCriterios:  CL < 0.5 %   CDi < 1 %   CMy < 0.005 (absoluto)")
        print("Fija el valor a partir del cual las TRES columnas cumplen,")
        print("y usalo en la etapa siguiente.")

    if ETAPA == 3 and len(t[t.nombre.str.contains("_F_")]) == 3:
        f = t[t.nombre.str.contains("_F_")].sort_values("fU")
        print(f"\n{'-' * 72}\nRichardson (r = 2) sobre el triplete F:")
        for m in ["CLtot", "CDi", "CMytot"]:
            f1, f2, f3 = f[m].values
            e21, e32 = f2 - f1, f3 - f2
            if e32 != 0 and e21 / e32 > 0:
                p = np.log(e21 / e32) / np.log(2.0)
                gci = 1.25 * abs(e32 / f3) / (2.0**p - 1) * 100
                print(f"  {m:7s}  p = {p:+.3f}   GCI_fina = {gci:.2f} %")
            else:
                print(f"  {m:7s}  p = NaN  (convergencia OSCILATORIA)")

    if ETAPA == 4:
        piv = t[t.gc == 0].pivot_table(index="fU", columns="sc", values="CDi")
        print(f"\n{'-' * 72}\nCDi por malla y stagger:")
        print(piv.to_string(float_format=lambda x: f"{x:.6f}"))
        print("\nOrden relativo (de menor a mayor CDi):")
        for niv, fila in piv.iterrows():
            print(f"  fU={niv:<5g}: " + "  <  ".join(f"s/c={c:g}"
                  for c in fila.sort_values().index))
        print("\nSi el orden se conserva en los tres niveles, las diferencias")
        print("son fisicas. Si se reordena, estan dentro del ruido numerico.")


# =============================================================================
# PRINCIPAL
# =============================================================================

def main():
    M = construir_matriz()
    carpeta_temp.mkdir(parents=True, exist_ok=True)
    carpeta_out.mkdir(parents=True, exist_ok=True)

    print("=" * 72)
    print(f"CONVERGENCIA RONDA 2 - ETAPA {ETAPA}  --  {len(M)} simulaciones")
    print(f"  FarDist                 = {FARDIST_CONV} m")
    if NODOS_CONV: print(f"  NumWakeNodes convergido = {NODOS_CONV}")
    if ITERS_CONV: print(f"  WakeIters convergido    = {ITERS_CONV}")
    if FU_CONV:    print(f"  Factor envergadura      = {FU_CONV}")
    print("=" * 72)

    salida = carpeta_out / f"ronda2_etapa{ETAPA}_{SUFIJO}.csv"
    print(f"  Guardado incremental en: {salida}")

    filas = []
    for i, cfg in enumerate(M, 1):
        n = cfg["nombre"]
        print(f"\n[{i}/{len(M)}] {n}  fU={cfg['fU']} it={cfg['WakeIters']} "
              f"nodos={cfg['NumWakeNodes']} s/c={cfg['sc']} g/c={cfg['gc']}")

        d_caso = carpeta_temp / n
        d_caso.mkdir(parents=True, exist_ok=True)
        base = d_caso / n

        try:
            geom, nU, nW = escribir_vspgeom(base.with_suffix(".vsp3"), cfg)
            npan = contar_paneles(geom)
            print(f"   malla: SectTess_U={nU} Tess_W={nW} -> {npan} paneles")
            escribir_vspaero(base.with_suffix(".vspaero"), cfg)
            polar = lanzar_vspaero(base)
        except (RuntimeError, ValueError) as e:
            print(f"   [FALLO] {e}")
            continue

        d = pd.read_csv(polar, sep=r"\s+", skiprows=2, header=0)
        for _, r in d.iterrows():
            filas.append(dict(etapa=ETAPA, nombre=n, fU=cfg["fU"],
                              fW=cfg["fW"], sc=cfg["sc"], gc=cfg["gc"],
                              WakeIters=cfg["WakeIters"],
                              NumWakeNodes=cfg["NumWakeNodes"],
                              FarDist=cfg["FarDist"], paneles=npan, AoA=r["AoA"], CLtot=r["CLtot"],
                              CDi=r["CDi"], CDo=r["CDo"], CDtot=r["CDtot"],
                              CMytot=r["CMytot"]))
            if r["AoA"] == 4.0:
                print(f"   a=4  CL={r['CLtot']:.6f}  CDi={r['CDi']:.6f}  "
                      f"CMy={r['CMytot']:+.6f}")

        destino = carpeta_out / n
        destino.mkdir(parents=True, exist_ok=True)
        for ext in (".polar", ".vspaero", ".lod", ".history"):
            f = base.with_suffix(ext)
            if f.exists():
                shutil.copy(f, destino / f.name)

        # Guardado INCREMENTAL: el CSV se reescribe tras cada simulacion, de
        # modo que interrumpir el script con Ctrl+C no pierde lo ya calculado.
        pd.DataFrame(filas).to_csv(salida, index=False)

    df = pd.DataFrame(filas)
    df.to_csv(salida, index=False)
    resumen(df)
    print(f"\nGuardado: {salida}")


if __name__ == "__main__":
    main()