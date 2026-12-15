# Figura 9 — perfiles adversariales (V11-Eve)

Figura vectorial compilada con PGFPlots a partir de los tres CSV originales de `BB84_V11_Eve_Codigos.zip`. Paleta E (No DD grafito, CPMG-4 azul); señal verde petróleo y señuelo rojo son observables, no secuencias DD. Curvas continuas sin suavizado, marco completo, leyendas con alineación geométrica, región de factibilidad diferencial. El eje izquierdo es logarítmico; ambos pesos son parámetros efectivos, no fracciones inferidas de ataques.

## Ejecución local (Windows / VS Code)
Abrir esta carpeta. En PowerShell, ejecutar en orden:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_pns.py
.\.venv\Scripts\python.exe calculate_intercept.py
.\.venv\Scripts\python.exe prepare_annotations.py
.\.venv\Scripts\python.exe verify_eve.py
pdflatex -interaction=nonstopmode -halt-on-error fig_eve_tests.tex
```

En Linux/macOS usar `python3 -m venv .venv` y `.venv/bin/python`. Los dos notebooks originales son autocontenidos para el cálculo numérico; no generan por sí solos el PDF LaTeX. Para compilar en Overleaf usar `fig_eve_tests.tex`, `dd_style.tex` y `data/` juntos. El PDF listo para el manuscrito se llama `images/fig_eve_tests.pdf` al copiarlo a la carpeta de imágenes. Para compilar la guía, entrar a `teoria/` y ejecutar `pdflatex Guia_Figura09.tex`.

## Datos y verificación
- `data/pns.csv`: 201 puntos; `data/intercept_0.csv` y `data/intercept_4.csv`: 402 filas cada uno, incluyendo la raíz (f=0.25 está en la malla). Total 1005 filas deterministas; no son bloques Monte Carlo.
- `reference/`: CSV y JSON originales sin modificar. `data/reproduction.json`: igualdad byte por byte verificada en esta ejecución.
- `data/eve_checks.json`, `data/verification.log`: 201 sumas Poisson, 402 configuraciones de matrices de densidad, 10000 perfiles comunes aleatorios, dos raíces verificadas, dos diagnósticos binomiales ilustrativos (no usados en curvas). No hay seguridad de clave finita demostrada aquí.
- `execution.txt`: registro de recálculo. `caption.txt`: caption del manuscrito. `teoria/`: guía española en PDF y TeX.
- Los notebooks se incluyen desde el paquete V11-Eve; se ejecutaron los scripts Python, no los notebooks en Colab. Las versiones fijadas son las originales, consultar `environment.txt` para las de esta ejecución.

No se modificaron las ecuaciones ni los datos del manuscrito ni las otras ocho figuras. La figura no es una simulación de un ataque óptico completo ni una prueba de seguridad general.
