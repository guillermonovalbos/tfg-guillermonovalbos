# Análisis paramétrico y optimización de una configuración alar para un UAV tipo "tandem wing"

Scripts del Trabajo de Fin de Grado de **Guillermo Novalbos Cachazo** (Grado en Ingeniería Aeroespacial en Vehículos Aeroespaciales, Escuela de Ingeniería de Fuenlabrada, Universidad Rey Juan Carlos, curso 2026/2027). Tutor: Pablo Solano López.

El repositorio contiene únicamente los scripts con los que se obtuvieron los resultados que se presentan en la memoria, junto con el modelo de OpenVSP del caso base y las tablas de resultados que leen los scripts de figuras.

## Herramientas

| Herramienta | Versión | Uso |
|---|---|---|
| OpenVSP / VSPAERO | 3.49.0 (Windows) | Geometría y método de red de torbellinos (VLM) |
| Python | 3.10 o superior | Automatización, análisis y figuras |

Paquetes de Python: ver `requirements.txt` (`pip install -r requirements.txt`).

## Estructura

```
01_modelos/                 Modelo OpenVSP del caso base (caso_base.vsp3)
02_resultados_vspaero/      Resultados de VSPAERO necesarios para las figuras
                            (tabla completa de los barridos, convergencia, .lod de la torsión,
                            plantilla .vspaero con la configuración de estela validada)
03_scripts/                 Scripts de VSPAERO, análisis y figuras
04_analisis/tablas_csv/     Tablas de resultados a C_L = 0,3713 que leen las figuras
```

Los resultados brutos de VSPAERO de los mapas de optimización (unos 360 MB) no se incluyen por su tamaño. Los scripts que los generan sí están, y las tablas que se obtienen de ellos están en `04_analisis/tablas_csv`.

## Correspondencia con la memoria

| Memoria | Scripts (orden de ejecución) |
|---|---|
| Cap. 4, convergencia de la estela | `convergencia_ronda2.py` |
| Cap. 4, convergencia de la malla de paneles | `convergencia_panelado_v2.py`, `convergencia_panelado_alpha.py` |
| Cap. 4, barridos univariados (*stagger*, *gap*, decalaje, λ_S, R_Λ, torsión) | `relanzar_barridos.py` → `analisis_barrido_<parámetro>_v2.py` |
| Cap. 5, mapa 1 (*gap* × *stagger*) y sensibilidad al *gap* | `relanzar_mapas_v3.py` → `sensibilidad_gap.py` |
| Cap. 5, mapa 2 (λ_S × R_Λ) | `relanzar_mapa2_v4.py` → `analisis_mapa2_v4.py` |
| Cap. 5, mapa 3 (decalaje × *stagger*) | `relanzar_mapa3_v4.py` → `analisis_mapa3_v4.py` → `equilibrado_mapas.py` |
| Cap. 5, reajuste de la forma en planta | `relanzar_mapa2b_v4.py` → `analisis_mapa2b_v4.py` → `equilibrado_mapas.py` |
| Cap. 5, verificación de la configuración óptima | `verif_final_v4.py` |
| Figuras de los Cap. 4 y 5 | `figuras_memoria_vlm.py`, `figuras_optimizacion_v4.py` (estilo común en `estilo_figuras.py`) |

`analisis_por_ala_v3.py` contiene las funciones de lectura de los archivos `.lod` (sustentación y momento flector de cada ala) que usan los análisis de los mapas.

## Cómo reproducir las figuras

Las figuras se pueden regenerar directamente con los datos incluidos:

```
cd 03_scripts
python figuras_memoria_vlm.py
python figuras_optimizacion_v4.py
```

Se guardan en `figuras_generadas/`.

Para relanzar los cálculos de VSPAERO hay que indicar la carpeta de instalación de OpenVSP en la variable `ruta_openvsp` de los scripts `relanzar_*.py` y `convergencia_*.py`. Los cálculos de los mapas tardan varios días en un ordenador personal.

## Licencia

MIT (ver `LICENSE`).
