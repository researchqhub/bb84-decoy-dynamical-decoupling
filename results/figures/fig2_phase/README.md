# Figura 2 — Opción E definitiva

La figura tiene la paleta E, líneas continuas, recuadros individuales en la leyenda y una guía vertical discontinua en tau_c/tau=1 en ambos paneles. La salida para Overleaf es `images/fig_phase.pdf`.

## Colab
1. Abre https://colab.research.google.com/ y sube `figure_02_phase.ipynb`.
2. Ejecuta las celdas en orden. El notebook contiene también los archivos de referencia, el estilo y el código LaTeX.
3. Descarga `fig_phase.pdf` mediante la última celda. La instalación de LaTeX depende del entorno y la conexión de Colab.

## VS Code / Windows (PowerShell)
Abre esta carpeta y ejecuta:
```
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_02_phase.py
pdflatex -interaction=nonstopmode -halt-on-error fig_phase.tex
pdflatex -interaction=nonstopmode -halt-on-error fig_phase.tex
```
Si sólo necesitas el gráfico, el PDF compilado ya está incluido.

## Conteos
2410 evaluaciones representadas, 305 comparaciones de la integral OU, 610 comparaciones de probabilidades, 0 bloques Monte Carlo. El JSON documenta la auditoría del cálculo. La guía vertical no altera el CSV.

Paleta E: No DD #252525; Hahn #E44935; CPMG-2 #8145B8; CPMG-4 #007EBB; CPMG-8 #599C24. Las áreas ordinales podrán usar escalas discretas propias, con leyendas explícitas.
