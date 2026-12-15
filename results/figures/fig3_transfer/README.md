# Figura 3 — transferencia física–criptográfica (V11-Eve)

## Reproducción en Windows / VS Code
Abre esta carpeta (no la carpeta data). En PowerShell:
```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_03_transfer.py
pdflatex -interaction=nonstopmode -halt-on-error fig_transfer.tex
ii .\fig_transfer.pdf
```
Se espera `PASS: Figure 3 numerical checks.`. Si tu versión de Python no admite las versiones fijadas, instala versiones compatibles de numpy, pandas y scipy; registra las versiones y exige coincidencia numérica según las tolerancias del código, no identidad de bytes entre entornos distintos. El entorno verificado está en `data/transfer_checks.json`. El script no necesita Stim ni Matplotlib.

El notebook es autocontenido (incluye referencias y fuentes LaTeX). En Colab, ejecuta las celdas en orden; para el PDF se requiere pdfLaTeX. No se ha probado la instalación en Colab. El cálculo y la compilación se ejecutaron localmente en el entorno registrado.

## Datos y verificación
- `selected_transfer.csv`: 241 puntos x 4 controles, dos magnitudes por punto = 1928 valores de curva.
- `selected_transfer_mc.csv`: 36 configuraciones, 2000 bloques por configuración; medias plug-in y cuantiles 0.025 y 0.975.
- Los cuatro CSV por control añaden distancias asimétricas de las barras.
- `block_counts.npz`: matrices n,D,M de forma (36,2000,6), orden de configuraciones secuencia exterior y x interior. Contiene las seis clases concordantes de intensidad/base, no la clase de bases distintas. Cada bloque representa 2e8 ventanas; se muestrean conteos agregados, no circuitos ni fotones individuales.
- `transfer_checks.json`: comparación de los seis CSV con las referencias, 964 contrastes afines y 36 comprobaciones ODE + Poisson independientes de ambas magnitudes. Los 72 valores analíticos de los puntos muestreados caen dentro de sus respectivos intervalos empíricos. Esto no certifica cobertura ni seguridad de clave finita.
- Los CSV de `reference/` proceden de BB84_V10_Repositorio.zip; son los datos usados por V11-Eve. No se modificaron.
- Semilla 2026121203, PCG64. La estimación por bloques conserva el procedimiento histórico. No se añade CPMG-8: no estaba en la campaña original de la Figura 3.

## Archivos de la figura
Para compilar por separado conserva `fig_transfer.tex`, `dd_style.tex` y la carpeta `data/` en su estructura.

## Caption propuesto (inglés)
Decoy-state performance at $L=49$ km, $(\mu,\nu)=(0.1,0.02)$, and fixed free dephasing $\chi_{\mathrm{ref}}=0.1$. (a) Entropy argument $\bar e_1^{X,U}$. (b) Predicted asymptotic key-rate lower bound per million emitted gates. Solid lines are deterministic evaluations of the analytical model; open markers denote means of plug-in estimates from 2000 independently sampled count-level blocks of $2\times10^8$ emitted gates per configuration. Error bars show empirical 2.5th and 97.5th percentiles across blocks, not confidence intervals on the means or finite-key security bounds. The vertical dashed guide marks $\tau_c/\tau=1$. Overlapping markers and intervals are retained at their true coordinates.

## Decisiones editoriales
Se retiró exclusivamente la nota inferior sobre líneas, marcadores y barras del gráfico; la explicación permanece en el caption propuesto. No se repitió Monte Carlo: se conservan los datos y los registros originales.

Paleta E de Figura 2, líneas continuas, marcadores abiertos por secuencia, barras finas, recuadros de leyenda, ejes logarítmicos y referencia vertical en x=1. Se mantienen las magnitudes y los datos. CPMG-4 ahora es azul (#007EBB); revisar el acento de CPMG-4 en Fig. 1 al cierre del artículo. No se modificó V11.

## Fuentes de las correcciones
QuantumHub_BB84_Tareas_Finales_Submission_14dic2026.pdf, F3 (p. 8 del PDF, sección Figuras 3 y 4); BB84_Dictamen_V11.pdf, sección 10, p. 10 (conteos e intervalos); BB84_V11_Eve.tex, secciones III.C-D y V.B.

## Guía teórica incluida
`teoria/Guia_Figura03.pdf` y su fuente LaTeX incluyen la figura actualizada y precisiones sobre el peso de señal en bases Z,Z, el recorte entrópico y los percentiles. La revisión es editorial: no modifica las ecuaciones del programa ni los resultados. Se verificaron las seis tablas CSV por SHA-256 y se recompilaron ambos PDF; no se repitió la campaña Monte Carlo.
