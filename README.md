# Optimizacion de Solucionadores FBA mediante Matrices Dispersas CSC en AraGEM

**Autores:** William Campos, Eduardo Olivos  
**Curso:** Ciencia Computacional - Universidad de O'Higgins

## Estructura del Proyecto
* `src/`: Motor Simplex Revisado de Dos Fases y algebra matricial (CSC vs. Densa) en C11 (`fba_matrix.c`, `simplex.c`, `main.c`).
* `scripts/`: Preprocesamiento, auditoria de oraculo (HiGHS), analisis genetico PCA y simulacion de estres hidrico (`preprocess.py`, `advanced_bio_analysis.py`, `plot_*.py`).
* `data/raw/`: Modelos metabolicos originales (`aragem_fba.json` y `e_coli_core.json`).
* `results/`: Tablas CSV de benchmarks (`benchmarks/`) y figuras en 300 DPI (`figures/`).
* `docs/`: Documentacion tecnica (`bitacora_decisiones.md` e `historial_iteraciones_y_errores.md`).

## Instrucciones Rapidas de Ejecucion (Linux / WSL2)

1. Crear entorno virtual e instalar dependencias de Python:

    python3 -m venv .venv
    source .venv/bin/activate
    pip install numpy scipy matplotlib

2. Generar archivos binarios (.bin) desde los modelos JSON:

    python3 scripts/preprocess.py

3. Compilar y ejecutar el Benchmark Estadistico en C:

    make clean && make run

4. Ejecutar auditoria de memoria con Valgrind:

    make memcheck

5. Generar todos los graficos (Benchmarks, Log-normalizacion, PCA Genetico y Estres Hidrico):

    python3 scripts/plot_benchmarks.py
    python3 scripts/plot_simplex_results.py
    python3 scripts/advanced_bio_analysis.py
