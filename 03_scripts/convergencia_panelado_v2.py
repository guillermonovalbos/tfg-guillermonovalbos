"""
Script: convergencia_panelado_v2.py
Descripcion: Repite la tabla de convergencia de panelado de mayo 2026
             (NU, NW variados JUNTOS en 4 niveles: 6/17, 12/25, 20/33, 30/41),
             pero con dos cambios:

               1) La estela ya NO se deja en los valores por defecto de mayo
                  (ReCref=1e7, FarDist=-1, WakeIters=3, NumWakeNodes=8), que
                  probablemente eran tan cortos/gruesos que la estela nunca
                  llegaba a interactuar de verdad con el ala trasera. Eso
                  explicaria por que aquella tabla convergia limpio (Delta CL
                  -2.51/-1.55/-0.67 %) mientras que, con estela bien resuelta,
                  el CL del mismo caso NO converge al refinar NumWakeNodes.

               2) El caso base pasa a g/c = 0.5 (el coplanar es singular,
                  ver hallazgos de esta sesion).

             Estela fijada con los valores ya validados: ReCref=3.71e5,
             FarDist=5.0, WakeIters=16, NumWakeNodes=128.

             Dos desenlaces posibles:
               - Si converge igual de limpio -> el panelado del ala nunca fue
                 el problema, se puede cerrar este eje del estudio con esta
                 tabla sencilla.
               - Si deja de converger -> la convergencia de mayo era un
                 artefacto de estela corta, no un resultado real.

Autor: TFG tandem wing
"""

import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd

# =============================================================================
# CONFIGURACION
# =============================================================================

ruta_proyecto = Path(__file__).resolve().parents[1]   # raíz del repositorio
ruta_openvsp  = Path(r"C:\Users\usuario\Desktop\OpenVSP-3.49.0-win64")   # CAMBIAR: carpeta de instalación de OpenVSP

ruta_vspscript = ruta_openvsp / "vspscript.exe"
ruta_vspaero   = ruta_openvsp / "vspaero.exe"

plantilla_vsp3    = ruta_proyecto / "01_modelos" / "caso_base.vsp3"
plantilla_vspaero = ruta_proyecto / "02_resultados_vspaero" / "barrido_stagger" \
                    / "stagger_3c0" / "stagger_3c0.vspaero"

carpeta_temp = Path(r"C:\vsp_temp_panel")
carpeta_out  = ruta_proyecto / "02_resultados_vspaero" / "panelado_v2"

ID_STAGGER = "ENHJNEGGEXV"
ID_X_ABS   = "GMVOMNETQQH"
ID_GAP     = "LDCLOLUJNVP"
ID_Z_ABS   = "WGVKFLMHUVV"
Z_BASE     = 0.04

ID_TESS = {"front_U": "KPRHVJLHERG", "front_W": "SZXNFIATFQD",
           "rear_U":  "GAFYHPABXGF", "rear_W":  "FXDPZLRWHGZ"}

SET_TANDEM = 4
CUERDA_REF = 0.20
NUM_CPU    = 4

SC_BASE = 3.0     # stagger del caso base, sin cambios
GC_BASE = 1.5     # gap del caso base DEFINITIVO (ver hallazgos de esta sesion:
                  # a g/c=0.5 el panelado tampoco converge; a g/c=1.5 la serie
                  # decrece de forma limpia, con incertidumbre residual ~2 %)

ALPHAS = [4.0, 10.0]

# --- Estela ya validada esta sesion, FIJA en las 4 simulaciones -------------
RECREF     = 3.71e5   # antes 1e7 (defecto, erroneo)
FARDIST    = 5.0      # antes -1 (automatico, probablemente corto)
WAKE_ITERS = 16        # antes 3 (insuficiente)
NUM_NODOS  = 128       # antes 8 (muy grueso)

# --- Los 4 niveles de la tabla de mayo, mas un 5o nivel para confirmar que
#     la serie sigue bajando (o no) mas alla de la malla ya usada en todos
#     los barridos hasta ahora (M4, 30/41) -----------------------------------
NIVELES = [
    ("M1_grueso",    6, 17),
    ("M2_medio",    12, 25),
    ("M3_fino",     20, 33),
    ("M4_muyfino",  30, 41),
    ("M5_ultrafino", 45, 55),   # ~4700 paneles totales, factor ~2 sobre M4
]

# =============================================================================
# FUNCIONES
# =============================================================================

def sub_id(txt, idp, valor):
    patron = rf'Value="[^"]+"\s+ID="{idp}"'
    nuevo, n = re.subn(patron, f'Value="{valor:.18e}" ID="{idp}"', txt)
    if n != 1:
        raise ValueError(f"Se esperaba 1 sustitucion para ID={idp}, hubo {n}")
    return nuevo


def escribir_vspgeom(ruta_vsp3, nU, nW):
    txt = plantilla_vsp3.read_text(encoding="utf-8")

    for k in ("front_U", "rear_U"):
        txt = sub_id(txt, ID_TESS[k], nU)
    for k in ("front_W", "rear_W"):
        txt = sub_id(txt, ID_TESS[k], nW)

    txt = sub_id(txt, ID_STAGGER, SC_BASE * CUERDA_REF)
    txt = sub_id(txt, ID_X_ABS,   SC_BASE * CUERDA_REF)
    txt = sub_id(txt, ID_GAP,   Z_BASE + GC_BASE * CUERDA_REF)
    txt = sub_id(txt, ID_Z_ABS, Z_BASE + GC_BASE * CUERDA_REF)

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
    return geom


def escribir_vspaero(destino):
    txt = plantilla_vspaero.read_text(encoding="utf-8", errors="ignore")
    sust = {"AoA":            ", ".join(f"{a:g}" for a in ALPHAS),
            "ReCref":         f"{RECREF:g}",
            "NumWakeNodes":   f"{NUM_NODOS}",
            "WakeIters":      f"{WAKE_ITERS}",
            "ImplicitWake":   "0",
            "CoreSizeFactor": "1",
            "FarDist":        f"{FARDIST:g}"}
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


def resumen(df):
    t = df[df.AoA == 4.0].sort_values("orden")
    if t.empty:
        return

    print(f"\n{'=' * 78}")
    print(f"CONVERGENCIA DE PANELADO DEFINITIVA (g/c = {GC_BASE}, estela validada)")
    print(f"{'=' * 78}")
    o = t[["nombre", "nU", "nW", "paneles_formula", "CLtot", "CDi",
          "CMytot"]].copy()
    o["dCL_%"] = 100 * t.CLtot.pct_change().values
    o["dCDi_%"] = 100 * t.CDi.pct_change().values
    print(o.to_string(index=False, float_format=lambda x: f"{x:.6f}"))

    print("\nPara comparar con tu tabla de mayo (Delta CL: -2.51 / -1.55 / "
          "-0.67 %):")
    print("  - Si esta serie tambien decrece de forma limpia y del mismo")
    print("    orden, el panelado del ala converge de verdad y no era el")
    print("    origen del problema.")
    print("  - Si los incrementos NO decrecen, o son mucho mayores, la")
    print("    convergencia de mayo era un artefacto de la estela corta de")
    print("    entonces (FarDist=-1, NumWakeNodes=8), no un resultado real.")


# =============================================================================
# PRINCIPAL
# =============================================================================

def main():
    carpeta_temp.mkdir(parents=True, exist_ok=True)
    carpeta_out.mkdir(parents=True, exist_ok=True)
    salida = carpeta_out / "panelado_v2.csv"

    print("=" * 78)
    print(f"CONVERGENCIA DE PANELADO (NU, NW juntos) -- {len(NIVELES)} niveles")
    print(f"  g/c = {GC_BASE}   ReCref = {RECREF:g}   FarDist = {FARDIST}   "
          f"WakeIters = {WAKE_ITERS}   NumWakeNodes = {NUM_NODOS}")
    print(f"  Guardado incremental en: {salida}")
    print("=" * 78)

    filas = []
    for i, (nombre, nU, nW) in enumerate(NIVELES, 1):
        print(f"\n[{i}/{len(NIVELES)}] {nombre}  NU={nU} NW={nW}")

        d_caso = carpeta_temp / nombre
        d_caso.mkdir(parents=True, exist_ok=True)
        base = d_caso / nombre

        try:
            geom = escribir_vspgeom(base.with_suffix(".vsp3"), nU, nW)
            npan = contar_paneles(geom)
            paneles_formula = nU * (nW - 1) // 2
            print(f"   malla: NU={nU} NW={nW} -> paneles(.vspgeom)={npan}  "
                  f"paneles(formula tabla mayo)={paneles_formula}")
            escribir_vspaero(base.with_suffix(".vspaero"))
            polar = lanzar_vspaero(base)
        except (RuntimeError, ValueError) as e:
            print(f"   [FALLO] {e}")
            continue

        d = pd.read_csv(polar, sep=r"\s+", skiprows=2, header=0)
        for _, r in d.iterrows():
            filas.append(dict(orden=i, nombre=nombre, nU=nU, nW=nW,
                              paneles_vspgeom=npan,
                              paneles_formula=paneles_formula,
                              AoA=r["AoA"], CLtot=r["CLtot"], CDi=r["CDi"],
                              CDo=r["CDo"], CDtot=r["CDtot"],
                              CMytot=r["CMytot"]))
            if r["AoA"] == 4.0:
                print(f"   a=4  CL={r['CLtot']:.6f}  CDi={r['CDi']:.6f}  "
                      f"CMy={r['CMytot']:+.6f}")

        destino = carpeta_out / nombre
        destino.mkdir(parents=True, exist_ok=True)
        for ext in (".polar", ".vspaero", ".lod", ".history"):
            f = base.with_suffix(ext)
            if f.exists():
                shutil.copy(f, destino / f.name)

        pd.DataFrame(filas).to_csv(salida, index=False)

    df = pd.DataFrame(filas)
    df.to_csv(salida, index=False)
    resumen(df)
    print(f"\nGuardado: {salida}")


if __name__ == "__main__":
    main()