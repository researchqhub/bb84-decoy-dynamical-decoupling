# Figura 8 — recursos estadísticos (versión corregida)

PDF vectorial compilado con LaTeX/PGFPlots, ancho 88.6 mm (una columna). Paleta E, tipografía Latin Modern, marco completo, leyenda con centros geométricos alineados. Curvas empíricas continuas, límites inferiores discontinuos y guías de referencia con segmentos separados. Las bandas son IC puntuales; no son decorativas. Los cuadrados se leen del CSV de umbrales, no de valores aproximados incrustados en el dibujo.

## Reproducción en Windows / VS Code
Abrir esta carpeta como proyecto y ejecutar en PowerShell:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_08_statistics.py
pdflatex -interaction=nonstopmode -halt-on-error fig_statistics.tex
```

El PDF para el manuscrito es `fig_statistics.pdf`. El código usa `dd_style.tex` y los CSV en `data/`. El notebook contiene el cálculo completo y no depende del script externo: en Colab se puede cargar el `.ipynb` y ejecutarlo para generar los CSV. La compilación de PGFPlots requiere una distribución LaTeX (por ejemplo MiKTeX o TeX Live). El notebook no se ha probado en Colab. Para la guía: desde `teoria/`, ejecutar `pdflatex -interaction=nonstopmode -halt-on-error Guia_Figura08.tex`.

## Datos y comprobación
- 22 tamaños por control, 2 controles, 4000 bloques por configuración: 176000 bloques.
- Semilla 2026121208. Los CSV de referencia de la entrega anterior se conservan en `reference/`.
- El script repite el cálculo y verifica coincidencia de los conteos originales y tolerancia 1e-12 relativa / 1e-14 absoluta de las columnas numéricas. El registro de ejecución está en `execution.txt`.
- Los umbrales son 4691173 y 1638819 ventanas; reducción 65.066%. No son cruces interpolados ni mínimos continuos.
- 99% de cobertura dentro de cada bloque (iid), IC puntuales 95% para frecuencias y límite unilateral simultáneo 95% sobre 44 configuraciones. No es una prueba componible de clave finita.

`caption.txt` contiene la leyenda científica en inglés. `teoria/` contiene el PDF y la fuente LaTeX de la guía en español. Los segmentos unen los puntos simulados sin suavizado.
