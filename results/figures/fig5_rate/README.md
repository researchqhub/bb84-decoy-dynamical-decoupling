# BB84 — Figura 5, tasa y alcance

Paquete reproducible de la figura de V11-Eve. Datos originales del repositorio V10. Sin cambios en la física, parámetros, malla óptica o puntos numéricos.

## Entregables
- `fig_rate.pdf`: PDF vectorial para `images/fig_rate.pdf`.
- `fig_rate.tex`, `dd_style.tex`: fuente PGFPlots y paleta E.
- `fig_rate.png`: vista previa renderizada desde el PDF, no generada por IA.
- `calculate_05_rates.py`, `figure_05_rates.ipynb`, `requirements.txt`: cálculo y notebook.
- `data/F4_rates.csv`: malla de distancias y cuatro tasas; columnas `raw_*` conservan el funcional firmado en bits por ventana; las otras cuatro están expresadas por millón, con `nan` si la tasa firmada no es positiva.
- `data/F4_reach.csv`: alcances para cada fuente, meta y restricción.
- `data/F4_points.csv`: tasas e intensidades en 49, 100 y 140 km.
- `data/F4_perfect_phase_sensitivity.csv`: sensibilidad a restricciones ópticas a 140 km.
- `data/rate_crossings.csv`: cuatro cruces optimizados (dos metas por dos controles) extraídos de F4_reach.
- `data/rate_checks.json`, `execution.txt`: auditoría ejecutada. `reference/` contiene los cuatro CSV originales.
- `teoria/Guia_Figura05.pdf` y `.tex`: guía de estudio y defensa. Para recompilar la guía, entrar en `teoria/` y ejecutar `pdflatex Guia_Figura05.tex` dos veces.
- `caption.txt`: caption actualizado en inglés. Es necesario actualizar la mención de líneas discontinuas del caption de V11.

## Windows / VS Code
Abrir la carpeta raíz (no la carpeta data). Ejecutar en PowerShell:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_05_rates.py
pdflatex -interaction=nonstopmode -halt-on-error fig_rate.tex
ii .\fig_rate.pdf
```
El cálculo vuelve a evaluar la malla completa; al finalizar aparece `PASS: Figure 5 numerical checks.`. Si sólo se cambia el diseño, se puede omitir Python y compilar con los CSV suministrados. El registro JSON distingue las evaluaciones de tasa de las comprobaciones y la ausencia de Monte Carlo. Las huellas SHA-256 pueden variar según la plataforma sin afectar la comparación numérica dentro de tolerancias.

## Colab / Jupyter
El notebook contiene el código completo. Puede ejecutarse por sí solo; para contrastar las referencias, descomprimir el ZIP en el directorio de trabajo y ejecutar allí. Para generar la figura LaTeX se necesitan también fig_rate.tex, dd_style.tex y un motor pdfLaTeX con PGFPlots, standalone y Latin Modern. No se ha ejecutado el notebook en Colab. El script Python equivalente se ejecutó localmente.

## Decisión editorial
Todas las cuatro curvas son continuas, por solicitud expresa. Los colores base de la paleta E son grafito (`#252525`) y azul (`#007EBB`); se utiliza una variante aclarada y más fina para las intensidades iniciales. Esta distinción sustituye el requisito F5 del PI de usar trazos continuos/discontinuos. Requiere confirmar con el PI el cambio editorial. Las líneas objetivo de 10 y 100 permanecen punteadas. Los círculos marcan igualdad, no cumplimiento estricto de la meta; no se modifican ni se suavizan datos.
