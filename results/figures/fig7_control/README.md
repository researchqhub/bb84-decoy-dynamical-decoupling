# Figura 7 — Selección del control suficiente

Manuscrito V11-Eve, `images/fig_control.pdf`. Meta estricta: 10 bits por millón de ventanas emitidas. Familia ensayada: {0,1,2,4,8}. Los colores ordinales (azules) no son los colores categóricos de las curvas DD. Las dos tramas distinguen insuficiencia del menú de controles e inviabilidad incluso con coherencia de fase perfecta.

## Reproducción local en Windows / VS Code
Descomprime el ZIP y abre esta carpeta. Ejecuta en PowerShell:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe calculate_07_control.py
pdflatex -interaction=nonstopmode -halt-on-error fig_control.tex
```

La ejecución termina con `PASS: Figure 7 numerical checks.` Comprueba `data/control_checks.json`. Para abrir el PDF: `ii .\fig_control.pdf`. El notebook usa los mismos archivos y debe ejecutarse desde la carpeta del paquete. En Colab, sube el ZIP, extráelo, cambia a la carpeta extraída e instala las dependencias antes de correr las celdas. Para compilar el PDF allí hace falta instalar una distribución TeX con PGFPlots; esta instalación no se ensayó en Colab.

## Datos
- `F5_grid_10.csv` y `F5_grid_11.csv`: malla de 301 distancias × 161 correlaciones para cada calibración. Códigos ordinales 0,1,2,3,4 → 0,1,2,4,8 pulsos; 5 → ningún control ensayado suficiente; 6 → ni p_Z=0 suficiente.
- `F5_reach_10.csv`, `F5_reach_11.csv`: raíces de alcance en km, una por secuencia y correlación; columna `ideal` es la frontera con p_Z=0.
- `region_*`: polígonos vectoriales construidos a partir de dichas fronteras. No son simulaciones adicionales ni interpolaciones del color de la matriz.
- `control_budgets.csv`: presupuesto corregido por distancia y margen ideal firmado.
- `control_140km.csv`: tasas de las cinco secuencias para ambas calibraciones, cinco correlaciones representativas, y mínimo ensayado (vacío si ninguno).
- `control_checks.json`: registro de las comprobaciones y entorno. `reference/` guarda los cuatro CSV originales de V10, extraídos del repositorio archivado.

## Método y alcance
El cálculo de la Figura 7 utiliza 96 922 nodos (2 × 301 × 161), 484 610 comparaciones control-presupuesto y 1 610 valores físicos de probabilidad. Las 1 610 raíces de alcance se encuentran con búsqueda reducida y se verifican con la tasa directa sobre los 65 400 pares de la malla óptica completa a ambos lados (±10⁻⁶ km); ninguna requirió recurrir a la raíz de malla completa. Los nodos próximos al presupuesto (tolerancia 10⁻¹⁰ en probabilidad) se decidirían con el funcional firmado; si su signo fuera indeterminado, se detiene la ejecución. Se verificó además el contraejemplo de Astra en el punto de 140 km. No es una prueba global de exactitud en aritmética real ni una validación experimental. 60 nodos se contrastan directamente con la malla completa y las dos clasificaciones por alcance y por presupuesto se comparan en todos los nodos. No se añadió CPMG-3 a la familia; se registra por separado a 140 km. No hay Monte Carlo. El recorte visible de distancia es 120–142 km, no toda la malla calculada (90–165 km).

Se mantuvieron todas las categorías de los mapas originales. La raíz ideal es 140.597134672 km. Las fronteras se conectan mediante segmentos en coordenadas del gráfico, no se presentan como curvas continuas exactas fuera de los puntos evaluados. No se modificó el manuscrito. El código y la compilación PDF se comprobaron localmente; el notebook no se ejecutó en Colab. `caption.txt` contiene el caption propuesto en inglés.

## Guía teórica
`teoria/Guia_Figura07.pdf` y `.tex`, compilable desde `teoria/` con `pdflatex Guia_Figura07.tex` dos veces. La figura se lee de `../fig_control.pdf`.
