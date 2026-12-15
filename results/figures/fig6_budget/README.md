# BB84 — Figura 6: presupuesto de fase

Versión refinada en PGFPlots, paleta E para controles, tres colores independientes para metas (verde petróleo, rojo frambuesa y violeta). Líneas continuas para las curvas, punteadas para referencias, círculos abiertos para cruces y rombo abierto para el ejemplo de 140 km. Se conservan escalas y parámetros de V11.

## Archivos
- `fig_budget.pdf`: figura vectorial lista para `images/fig_budget.pdf` en Overleaf.
- `fig_budget.tex`, `dd_style.tex`: fuentes LaTeX editables.
- `calculate_06_budget.py`: cálculo nominal autónomo y comprobaciones.
- `figure_06_budget.ipynb`: mismo cálculo en Jupyter/Colab.
- `data/`: curvas, seis cruces, datos auxiliares de marcadores, ejemplo de 140 km y auditoría JSON.
- `reference/`: CSV originales de V10 (no se sobrescriben).
- `teoria/Guia_Figura06.pdf` y `.tex`: guía didáctica.
- `caption.txt`: caption propuesto para sincronizar con el manuscrito.
- `execution.txt`: registro de la ejecución del script.

## Windows / VS Code
Descomprimir, abrir esta carpeta y ejecutar en PowerShell:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_06_budget.py
pdflatex -interaction=nonstopmode -halt-on-error fig_budget.tex
ii .\fig_budget.pdf
```

El script debe acabar con `PASS: Figure 6 numerical checks.` Consultar `data/budget_checks.json`. Si sólo se desea compilar los datos suministrados, omitir Python. Para compilar la guía, entrar en `teoria/` y ejecutar `pdflatex -interaction=nonstopmode -halt-on-error Guia_Figura06.tex` dos veces.

## Jupyter / Colab
Abrir el notebook. Ejecutar la celda de instalación si faltan dependencias y luego la celda de cálculo. Para comparación con V10, mantener la carpeta `reference` al lado del notebook; si no está, el cálculo y sus controles se ejecutan, pero no se realiza esa comparación. Para el PDF vectorial se necesita una distribución LaTeX con PGFPlots (por ejemplo MiKTeX local), el `.tex`, el estilo y los CSV generados. No se ha probado el notebook en Colab.

## Auditoría y alcance
La interpolación de h2 inversa sólo se usa para seleccionar candidatos. Las raíces se resuelven con Brent y se comprueban los signos en la malla completa. Se usa el funcional directo cuando el signo está cerca del límite; si queda indeterminado, no se declara factible. El ejemplo de Astra se verifica con 65 dígitos en el candidato ganador de la malla decimal. Esta implementación es nominal, no un validador para observables arbitrarios. Los contadores de la ejecución están en el JSON. No se utilizan realizaciones Monte Carlo. Los cruces reproducidos coinciden con V10 dentro de 1.5e-14 km; los presupuestos se ajustan sólo en dígitos no visibles (máximo 6.87e-10 puntos porcentuales).
