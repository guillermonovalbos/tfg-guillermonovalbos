"""
Script: convergencia_panelado_alpha.py
Descripcion: Extiende el estudio de convergencia de panelado (M1-M5, g/c=1.5,
             estela ya validada) a TODO el barrido angular del proyecto
             (alpha en [-2, 12], paso 1 grado, 15 puntos), en lugar de un
             unico punto (alpha=4). Motivo: la intensidad del downwash que el
             ala delantera induce sobre la trasera crece con la circulacion,
             y por tanto con CL, asi que el error numerico de proximidad a la
             estela podria no ser uniforme en todo el rango de alpha.

             Genera:
               - CSV completo (los 15 alphas x 5 mallas)
               - Tabla de variacion M4->M5 en CADA angulo, para ver si el 2 %
                 de incertidumbre medido a alpha=4 se mantiene o empeora
               - Dos figuras tipo "CL vs alpha" y "CDi vs alpha" con las 5
                 mallas superpuestas, al estilo de la validacion del TFG de
                 referencia

AVISO DE COSTE: en VLM la estela se relaja de forma no lineal para CADA
angulo por separado, asi que el coste no crece "gratis" con el numero de
alphas: son 15 relajaciones de estela completas por malla. La malla M5
(~4900 paneles) puede tardar bastante por si sola. Si una noche no basta,
interrumpe con Ctrl+C: el CSV se guarda de forma incremental tras cada
malla completa (no tras cada angulo individual, porque VSPAero resuelve
todo el barrido de un caso en una sola llamada).

Autor: TFG tandem wing
"""

import re
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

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

carpeta_temp = Path(r"C:\vsp_temp_panel_alpha")
carpeta_out  = ruta_proyecto / "02_resultados_vspaero" / "panelado_alpha"
carpeta_fig  = ruta_proyecto / "04_analisis" / "graficas" / "convergencia"
carpeta_fig.mkdir(parents=True, exist_ok=True)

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

SC_BASE = 3.0     # stagger del caso base
GC_BASE = 1.5     # gap del caso base DEFINITIVO

# --- Barrido angular ESTANDAR del proyecto (el mismo de todos los barridos) -
ALPHAS = list(range(-2, 13))   # -2, -1, 0, ..., 12  (15 puntos)

# --- Estela ya validada esta sesion, FIJA en las 5 simulaciones -------------
RECREF     = 3.71e5
FARDIST    = 5.0
WAKE_ITERS = 16
NUM_NODOS  = 128

NIVELES = [
    ("M1_grueso",    6, 17),
    ("M2_medio",    12, 25),
    ("M3_fino",     20, 33),
    ("M4_muyfino",  30, 41),
    ("M5_ultrafino", 45, 55),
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


# =============================================================================
# RESUMEN Y FIGURAS
# =============================================================================

def resumen_y_figuras(df):
    if df.empty:
        return

    print(f"\n{'=' * 78}")
    print("VARIACION M4 -> M5 EN CADA ANGULO (confirma o desmiente el 2 % "
          "medido solo a alpha=4)")
    print(f"{'=' * 78}")

    m4 = df[df.nombre == "M4_muyfino"].set_index("AoA")
    m5 = df[df.nombre == "M5_ultrafino"].set_index("AoA")
    comunes = sorted(set(m4.index) & set(m5.index))
    if comunes:
        filas = []
        for a in comunes:
            dcl = 100 * (m5.loc[a, "CLtot"] / m4.loc[a, "CLtot"] - 1)
            dcdi = 100 * (m5.loc[a, "CDi"] / m4.loc[a, "CDi"] - 1)
            filas.append(dict(AoA=a, CL_M4=m4.loc[a, "CLtot"],
                              CL_M5=m5.loc[a, "CLtot"], dCL_pct=dcl,
                              CDi_M4=m4.loc[a, "CDi"], CDi_M5=m5.loc[a, "CDi"],
                              dCDi_pct=dcdi))
        t = pd.DataFrame(filas)
        print(t.to_string(index=False, float_format=lambda x: f"{x:.5f}"))
        print(f"\n  |dCL| maximo en el barrido:  {t.dCL_pct.abs().max():.2f} %  "
              f"(en alpha = {t.loc[t.dCL_pct.abs().idxmax(), 'AoA']:g} deg)")
        print(f"  |dCDi| maximo en el barrido: {t.dCDi_pct.abs().max():.2f} %  "
              f"(en alpha = {t.loc[t.dCDi_pct.abs().idxmax(), 'AoA']:g} deg)")
        print("\n  Si estos maximos son del mismo orden que el 2 % medido a "
              "alpha=4,")
        print("  la incertidumbre declarada en el capitulo es valida para "
              "todo el barrido.")
        print("  Si son mucho mayores en algun tramo, hay que acotar el "
              "capitulo a ese rango.")

    print(f"\n{'=' * 78}\nGenerando figuras tipo 'CL vs alpha' y 'CDi vs alpha' "
          f"con las 5 mallas\n{'=' * 78}")

    colores = {"M1_grueso": "#d62728", "M2_medio": "#ff7f0e",
               "M3_fino": "#2ca02c", "M4_muyfino": "#1f77b4",
               "M5_ultrafino": "#000000"}

    for magnitud, etiqueta, nombre_fig in [
            ("CLtot", r"$C_L$", "conv_malla_CL_vs_alpha.png"),
            ("CDi", r"$C_{D_i}$", "conv_malla_CDi_vs_alpha.png")]:
        fig, ax = plt.subplots(figsize=(6.5, 5))
        for nombre, _, _ in NIVELES:
            g = df[df.nombre == nombre].sort_values("AoA")
            if g.empty:
                continue
            ax.plot(g.AoA, g[magnitud], "o-", ms=4, lw=1.3,
                   color=colores.get(nombre), label=nombre.split("_")[0])
        ax.set_xlabel(r"$\alpha$ [$^\circ$]")
        ax.set_ylabel(etiqueta)
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(carpeta_fig / nombre_fig, dpi=200)
        plt.close(fig)
        print(f"[OK] {carpeta_fig / nombre_fig}")


# =============================================================================
# PRINCIPAL
# =============================================================================

def main():
    carpeta_temp.mkdir(parents=True, exist_ok=True)
    carpeta_out.mkdir(parents=True, exist_ok=True)
    salida = carpeta_out / "panelado_alpha.csv"

    print("=" * 78)
    print(f"CONVERGENCIA DE PANELADO EN TODO EL BARRIDO ANGULAR -- "
          f"{len(NIVELES)} mallas x {len(ALPHAS)} angulos")
    print(f"  g/c = {GC_BASE}   alpha in [{min(ALPHAS)}, {max(ALPHAS)}] "
          f"deg   ReCref = {RECREF:g}   FarDist = {FARDIST}   "
          f"WakeIters = {WAKE_ITERS}   NumWakeNodes = {NUM_NODOS}")
    print(f"  Guardado incremental (tras cada malla): {salida}")
    print("  AVISO: cada malla resuelve los 15 angulos con relajacion de")
    print("  estela completa en cada uno. M5 puede tardar bastante.")
    print("=" * 78)

    filas = []
    for i, (nombre, nU, nW) in enumerate(NIVELES, 1):
        print(f"\n[{i}/{len(NIVELES)}] {nombre}  NU={nU} NW={nW}  "
              f"({len(ALPHAS)} angulos)")

        d_caso = carpeta_temp / nombre
        d_caso.mkdir(parents=True, exist_ok=True)
        base = d_caso / nombre

        try:
            geom = escribir_vspgeom(base.with_suffix(".vsp3"), nU, nW)
            npan = contar_paneles(geom)
            paneles_formula = nU * (nW - 1) // 2
            print(f"   malla: NU={nU} NW={nW} -> paneles(.vspgeom)={npan}  "
                  f"paneles(formula)={paneles_formula}")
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

        r4 = d[d.AoA == 4.0]
        if len(r4):
            print(f"   a=4  CL={r4.CLtot.iloc[0]:.6f}  "
                  f"CDi={r4.CDi.iloc[0]:.6f}  "
                  f"CMy={r4.CMytot.iloc[0]:+.6f}   "
                  f"(15 angulos completos: {sorted(d.AoA.unique())})")

        destino = carpeta_out / nombre
        destino.mkdir(parents=True, exist_ok=True)
        for ext in (".polar", ".vspaero", ".lod", ".history"):
            f = base.with_suffix(ext)
            if f.exists():
                shutil.copy(f, destino / f.name)

        # Guardado incremental tras cada MALLA completa (no tras cada angulo,
        # porque VSPAero resuelve todo el barrido en una sola llamada)
        pd.DataFrame(filas).to_csv(salida, index=False)
        print(f"   Guardado parcial ({i}/{len(NIVELES)} mallas): {salida}")

    df = pd.DataFrame(filas)
    df.to_csv(salida, index=False)
    resumen_y_figuras(df)
    print(f"\nGuardado final: {salida}")


if __name__ == "__main__":
    main()