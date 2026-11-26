"""
Script: relanzar_barridos.py
Descripcion: Relanza TODOS los barridos univariados con la configuracion
             numerica validada en el estudio de convergencia, sustituyendo a
             los resultados de mayo 2026.

             MOTIVO DEL RELANZAMIENTO. Los barridos originales se corrieron
             con cuatro parametros incorrectos o sin verificar:
               - ReCref = 1e7        (valor por defecto; el real es 3.71e5)
               - FarDist = -1        (longitud de estela automatica y corta)
               - WakeIters = 3       (insuficiente; converge en 16)
               - NumWakeNodes = 8    (muy grueso; se adopta 128)
             Ademas, el caso base era coplanar (g/c = 0), configuracion que el
             estudio de convergencia demostro singular para un metodo de
             vortices: el ala trasera yace sobre la lamina de torbellinos del
             ala delantera y el resultado no converge al refinar. El caso base
             pasa a g/c = 1.5.

             MALLA: M4 (SectTess_U = 30, Tess_W = 41), fijada en el estudio de
             convergencia. Incertidumbre numerica residual declarada: ~1.3 %
             en CL, ~1.8 % en CDi, ~3 % en (L/D)_i.

             RANGOS: identicos a los scripts originales de cada barrido, salvo
             el gap, ampliado hacia arriba para que el nuevo caso base
             (g/c = 1.5) quede en una posicion central del barrido. Se
             conserva g/c = 0 como punto extremo, cuyo resultado debe
             reportarse con la salvedad de la singularidad documentada.

             IMPLEMENTACION: se usa GetParm(geom, nombre, grupo) por NOMBRE en
             lugar de IDs fijos extraidos del XML. Los scripts originales
             mezclaban ambos estilos; el acceso por nombre es robusto frente a
             cambios de ID entre ficheros.

Autor: TFG tandem wing
"""

import re
import shutil
import subprocess
import math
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

carpeta_temp = Path(r"C:\vsp_temp_barridos")
carpeta_out  = ruta_proyecto / "02_resultados_vspaero" / "barridos_v2"

SET_TANDEM = 4
NUM_CPU    = 4

# --- Geometria de referencia -------------------------------------------------
B_ALA   = 1.3     # m, envergadura de cada ala en el caso base
C_ALA   = 0.20    # m, cuerda de cada ala en el caso base
S_ALA   = 0.26    # m2, superficie de cada ala (= B_ALA * C_ALA)
AR_BASE = 6.5     # alargamiento del caso base
Z_BASE  = 0.04    # m, altura base de las alas
I_FRONT = 2.0     # deg, incidencia fija del ala delantera

# --- Caso base NUEVO ---------------------------------------------------------
SC_BASE = 3.0     # stagger adimensional
GC_BASE = 1.5     # gap adimensional (antes 0.0, coplanar y singular)

# --- Malla fijada en el estudio de convergencia (nivel M4) -------------------
NU_M4 = 30
NW_M4 = 41

# --- Estela validada ---------------------------------------------------------
RECREF     = 3.71e5
FARDIST    = 5.0
WAKE_ITERS = 16
NUM_NODOS  = 128

# --- Barrido angular estandar ------------------------------------------------
ALPHAS = list(range(-2, 13))   # -2 .. 12, 15 puntos

# --- Teselacion: se fija por ID porque son parametros de seccion -------------
ID_TESS = {"front_U": "KPRHVJLHERG", "front_W": "SZXNFIATFQD",
           "rear_U":  "GAFYHPABXGF", "rear_W":  "FXDPZLRWHGZ"}

# =============================================================================
# DEFINICION DE LOS BARRIDOS
# =============================================================================
# Cada caso es un dict con los valores de los 7 parametros. Los que no se
# barren toman el valor del caso base, de modo que cada barrido es
# estrictamente univariado.

def caso_base(**kw):
    d = dict(sc=SC_BASE, gc=GC_BASE, decalage=0.0,
             lambdaS=1.0, AR=AR_BASE, RLambda=1.0, twist=0.0)
    d.update(kw)
    return d


def nom(prefijo, valor):
    """Nombre de caso con el punto sustituido por 'c' (convencion original)."""
    return f"{prefijo}_{valor:g}".replace(".", "c").replace("-", "n")


BARRIDOS = {}

# --- Stagger: rango original -------------------------------------------------
BARRIDOS["barrido_stagger"] = [
    (nom("stagger", v), caso_base(sc=v)) for v in [2.0, 3.0, 4.0, 5.0, 6.0]
]

# --- Gap: rango original AMPLIADO hacia arriba -------------------------------
# El original llegaba a 1.5, que ahora es el caso base. Se amplia para que el
# caso base quede centrado. Se conserva g/c = 0 como extremo documentado.
BARRIDOS["barrido_gap"] = [
    (nom("gap", v), caso_base(gc=v))
    for v in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5]
]

# --- Decalage: rango original ------------------------------------------------
BARRIDOS["barrido_decalage"] = [
    (nom("decalage", v), caso_base(decalage=v))
    for v in [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0]
]

# --- lambda_S: rango original ------------------------------------------------
BARRIDOS["barrido_lambdaS"] = [
    (nom("lambdaS", v), caso_base(lambdaS=v))
    for v in [0.6, 0.8, 1.0, 1.2, 1.4]
]

# --- AR: rango original ------------------------------------------------------
BARRIDOS["barrido_AR"] = [
    (nom("AR", v), caso_base(AR=v)) for v in [5.0, 6.5, 8.0, 9.5, 11.0]
]

# --- R_Lambda: rango original ------------------------------------------------
BARRIDOS["barrido_RLambda"] = [
    (nom("RLambda", v), caso_base(RLambda=v))
    for v in [0.7, 0.85, 1.0, 1.15, 1.3]
]

# --- Torsion: rango original -------------------------------------------------
BARRIDOS["barrido_twist"] = [
    (nom("twist", v), caso_base(twist=v))
    for v in [-4.0, -3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]
]


# =============================================================================
# GEOMETRIA
# =============================================================================

def geometria_de(cfg):
    """
    Traduce los parametros adimensionales del caso a dimensiones fisicas,
    replicando la logica de los scripts originales de cada barrido.
    """
    AR = cfg["AR"]

    # AR: ambas alas cambian de forma en planta, S constante (= S_ALA)
    b_front = math.sqrt(AR * S_ALA)
    c_front = b_front / AR

    # lambda_S: el ala trasera escala su AREA por lambda_S manteniendo su AR
    #           -> Span y Chord escalan por sqrt(lambda_S)
    f = math.sqrt(cfg["lambdaS"])
    b_rear = b_front * f
    c_rear = c_front * f

    # R_Lambda: cambia el ALARGAMIENTO del ala trasera manteniendo su area
    #           S_2 = b_rear * c_rear (la que ya tiene tras lambda_S)
    if cfg["RLambda"] != 1.0:
        S_rear = b_rear * c_rear
        AR_rear = AR * cfg["RLambda"]
        b_rear = math.sqrt(AR_rear * S_rear)
        c_rear = math.sqrt(S_rear / AR_rear)

    # Incidencia del ala trasera: i_r = i_f - decalage  (convenio original)
    i_rear = I_FRONT - cfg["decalage"]

    # Posicion del ala trasera: el stagger se adimensionaliza con la cuerda
    # del caso base (C_ALA), no con la cuerda variable, para que el barrido de
    # AR no altere implicitamente el stagger.
    x_rear = cfg["sc"] * C_ALA
    z_rear = Z_BASE + cfg["gc"] * C_ALA

    return dict(b_front=b_front, c_front=c_front,
                b_rear=b_rear, c_rear=c_rear,
                i_rear=i_rear, x_rear=x_rear, z_rear=z_rear,
                twist=cfg["twist"])


def sub_id(txt, idp, valor):
    patron = rf'Value="[^"]+"\s+ID="{idp}"'
    nuevo, n = re.subn(patron, f'Value="{valor:.18e}" ID="{idp}"', txt)
    if n != 1:
        raise ValueError(f"Se esperaba 1 sustitucion para ID={idp}, hubo {n}")
    return nuevo


def escribir_vspgeom(ruta_vsp3, cfg):
    g = geometria_de(cfg)

    # Teselacion M4 por ID (parametros de seccion, no accesibles por nombre)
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

    // --- Forma en planta de ambas alas (AR, lambda_S, R_Lambda) ------------
    SetParmVal( GetParm( wf, "TotalSpan",  "WingGeom" ), {g["b_front"]:.10f} );
    SetParmVal( GetParm( wf, "TotalChord", "WingGeom" ), {g["c_front"]:.10f} );
    SetParmVal( GetParm( wr, "TotalSpan",  "WingGeom" ), {g["b_rear"]:.10f} );
    SetParmVal( GetParm( wr, "TotalChord", "WingGeom" ), {g["c_rear"]:.10f} );
    Update();

    // --- Posicion del ala trasera (stagger y gap) --------------------------
    SetParmVal( GetParm( wr, "X_Rel_Location", "XForm" ), {g["x_rear"]:.10f} );
    SetParmVal( GetParm( wr, "Z_Rel_Location", "XForm" ), {g["z_rear"]:.10f} );

    // --- Incidencia del ala trasera (decalage) -----------------------------
    SetParmVal( GetParm( wr, "Y_Rel_Rotation", "XForm" ), {g["i_rear"]:.10f} );
    Update();

    // --- Torsion del ala delantera: raiz a 0, punta variable ---------------
    SetParmVal( GetParm( wf, "Twist", "XSec_0" ), 0.0 );
    SetParmVal( GetParm( wf, "Twist", "XSec_1" ), {g["twist"]:.10f} );
    Update();

    // --- Verificacion en consola -------------------------------------------
    Print( "  b_f=" + GetParmVal( GetParm( wf, "TotalSpan",  "WingGeom" ) )
         + " c_f=" + GetParmVal( GetParm( wf, "TotalChord", "WingGeom" ) ) );
    Print( "  b_r=" + GetParmVal( GetParm( wr, "TotalSpan",  "WingGeom" ) )
         + " c_r=" + GetParmVal( GetParm( wr, "TotalChord", "WingGeom" ) ) );
    Print( "  x_r=" + GetParmVal( GetParm( wr, "X_Rel_Location", "XForm" ) )
         + " z_r=" + GetParmVal( GetParm( wr, "Z_Rel_Location", "XForm" ) )
         + " i_r=" + GetParmVal( GetParm( wr, "Y_Rel_Rotation", "XForm" ) ) );
    Print( "  twist_punta=" + GetParmVal( GetParm( wf, "Twist", "XSec_1" ) ) );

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
    return geom, r.stdout, g


def escribir_vspaero(destino, cfg, g):
    """
    Sref / Cref / Bref se recalculan para cada caso: al variar AR, lambda_S o
    R_Lambda cambia la superficie total, y dejar la Sref de la plantilla daria
    coeficientes referidos a un area que no es la del modelo.

    NOTA: se adopta Sref = superficie del CASO BASE (2 * S_ALA = 0.52), fija
    para todos los casos, de modo que los coeficientes sean directamente
    comparables entre configuraciones (criterio de area de referencia comun).
    Si se prefiriese el area real de cada caso, cambiar SREF_FIJA a False.
    """
    SREF_FIJA = True

    if SREF_FIJA:
        sref = 2 * S_ALA
    else:
        sref = g["b_front"] * g["c_front"] + g["b_rear"] * g["c_rear"]

    txt = plantilla_vspaero.read_text(encoding="utf-8", errors="ignore")
    sust = {"AoA":            ", ".join(f"{a:g}" for a in ALPHAS),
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
# PRINCIPAL
# =============================================================================

def main():
    carpeta_temp.mkdir(parents=True, exist_ok=True)
    carpeta_out.mkdir(parents=True, exist_ok=True)

    total = sum(len(v) for v in BARRIDOS.values())
    print("=" * 78)
    print(f"RELANZAMIENTO DE LOS BARRIDOS UNIVARIADOS -- {total} casos "
          f"x {len(ALPHAS)} angulos")
    print(f"  Caso base: s/c = {SC_BASE}, g/c = {GC_BASE}")
    print(f"  Malla M4: SectTess_U = {NU_M4}, Tess_W = {NW_M4}")
    print(f"  Estela: ReCref = {RECREF:g}, FarDist = {FARDIST}, "
          f"WakeIters = {WAKE_ITERS}, NumWakeNodes = {NUM_NODOS}")
    print(f"  Salida: {carpeta_out}")
    print("=" * 78)

    n = 0
    for barrido, casos in BARRIDOS.items():
        print(f"\n{'#' * 78}\n# {barrido}  ({len(casos)} casos)\n{'#' * 78}")
        salida = carpeta_out / f"{barrido}.csv"
        filas = []

        for nombre, cfg in casos:
            n += 1
            print(f"\n[{n}/{total}] {barrido} / {nombre}")
            print(f"   sc={cfg['sc']} gc={cfg['gc']} decalage={cfg['decalage']} "
                  f"lambdaS={cfg['lambdaS']} AR={cfg['AR']} "
                  f"RLambda={cfg['RLambda']} twist={cfg['twist']}")

            d_caso = carpeta_temp / barrido / nombre
            d_caso.mkdir(parents=True, exist_ok=True)
            base = d_caso / nombre

            try:
                geom, log, g = escribir_vspgeom(base.with_suffix(".vsp3"), cfg)
                npan = contar_paneles(geom)
                for linea in log.splitlines():
                    if linea.strip().startswith(("b_f=", "b_r=", "x_r=",
                                                 "twist_punta=")):
                        print(f"   {linea.strip()}")
                print(f"   paneles: {npan}")
                sref = escribir_vspaero(base.with_suffix(".vspaero"), cfg, g)
                print(f"   Sref = {sref:.5f}")
                polar = lanzar_vspaero(base)
            except (RuntimeError, ValueError) as e:
                print(f"   [FALLO] {e}")
                continue

            d = pd.read_csv(polar, sep=r"\s+", skiprows=2, header=0)
            for _, r in d.iterrows():
                filas.append(dict(barrido=barrido, caso=nombre, **cfg,
                                  b_front=g["b_front"], c_front=g["c_front"],
                                  b_rear=g["b_rear"], c_rear=g["c_rear"],
                                  i_rear=g["i_rear"], sref=sref,
                                  paneles=npan, AoA=r["AoA"],
                                  CLtot=r["CLtot"], CDi=r["CDi"],
                                  CDo=r["CDo"], CDtot=r["CDtot"],
                                  CMytot=r["CMytot"]))

            r4 = d[d.AoA == 4.0]
            if len(r4):
                print(f"   a=4  CL={r4.CLtot.iloc[0]:.6f}  "
                      f"CDi={r4.CDi.iloc[0]:.6f}  "
                      f"CMy={r4.CMytot.iloc[0]:+.6f}")

            destino = carpeta_out / barrido / nombre
            destino.mkdir(parents=True, exist_ok=True)
            for ext in (".polar", ".vspaero", ".lod", ".history", ".vsp3"):
                f = base.with_suffix(ext)
                if f.exists():
                    shutil.copy(f, destino / f.name)

            # Guardado incremental tras cada caso
            pd.DataFrame(filas).to_csv(salida, index=False)

        print(f"\n>>> {barrido} completado: {salida}")

    # --- CSV unico con todo ---------------------------------------------------
    todos = []
    for barrido in BARRIDOS:
        f = carpeta_out / f"{barrido}.csv"
        if f.exists():
            todos.append(pd.read_csv(f))
    if todos:
        global_csv = carpeta_out / "barridos_v2_completo.csv"
        pd.concat(todos, ignore_index=True).to_csv(global_csv, index=False)
        print(f"\nCSV global: {global_csv}")

    print("\nCompletado.")


if __name__ == "__main__":
    main()