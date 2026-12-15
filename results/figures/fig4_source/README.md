# Figura 4 — Optimización de la intensidad señal

Versión gráfica de V11-Eve. Paleta E de las Figuras 2 y 3. Líneas continuas de color uniforme para las cuatro secuencias, según la última indicación editorial del usuario. Esta elección sustituye los patrones diferenciados de F4: cuando coinciden los óptimos, una curva puede ocultar a otra. Se conserva la nota de coincidencias en el caption. Los dos trazos grises indican la configuración común (49 km, tau_c/tau=1), no umbrales. No se cambian ni la malla ni los datos originales. Se actualiza la unidad a photons per pulse. Esta revisión es exclusivamente gráfica: se reutilizan los resultados de la ejecución anterior y no se repite la optimización. El caption actualizado está en caption.txt.

## Reproducción en VS Code (PowerShell, Windows)

Desde esta carpeta:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_04_source.py
pdflatex -interaction=nonstopmode -halt-on-error fig_source.tex
ii .\fig_source.pdf
```

Para sólo recompilar el dibujo, se puede omitir Python si se conservan los CSV suministrados. Subir fig_source.pdf como images/fig_source.pdf. El notebook contiene el mismo cálculo; la compilación LaTeX se realiza por separado. El notebook no se ha ejecutado en Google Colab.

## Cálculos

241 valores de correlación y 321 distancias, cada uno con 4 secuencias; 2248 búsquedas de 600 candidatos en el borde nu/mu=0.002. Son 1,348,800 evaluaciones de tasa para las curvas. Sólo 2198 óptimos positivos se representan (50 configuraciones omitidas). No hay Monte Carlo.

Además se ejecutan 36 búsquedas de comprobación de 600 candidatos, 36 comparaciones con la malla completa de 600 x 109 candidatos y 36 comprobaciones con 1200 intensidades en el mismo borde. Los resultados están en data/source_checks.json y data/grid_refinement.csv. Se reproducen los tres CSV originales de V10 sin cambio de bytes en el entorno utilizado; en otro entorno se exige coincidencia numérica dentro de tolerancia. Refinar a 1200 intensidades no sustituye una prueba de óptimo continuo.

## Datos

- selected_source_x.csv: panel (a), 241 filas.
- selected_source_L.csv: panel (b), 321 filas, NaN si el óptimo no es positivo.
- selected_source_points.csv: 36 casos de control, incluyendo la aproximación de Lambert W.
- grid_refinement.csv: comparación de las 600 y 1200 intensidades.
- source_checks.json: resultados y versiones del entorno.
- reference/: CSV extraídos de BB84_V10_Repositorio.zip, para reproducibilidad.

## Interpretación

Las intensidades maximizan el funcional asintótico sobre una malla nominal; no son óptimos de clave finita. No se ha cambiado el modelo físico, ni el paper. Las coincidencias de las curvas y los escalones no se eliminan artificialmente. Los extremos del panel (b) son las últimas muestras con tasa estrictamente positiva, no raíces exactas de la tasa.
