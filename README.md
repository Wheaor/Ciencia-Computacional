# Optimización de Solucionadores FBA mediante Matrices Dispersas CSC en AraGEM

Implementación en C11 de un solucionador Simplex Revisado de Dos Fases para variables acotadas comparando almacenamiento **Denso** vs. **CSC (Compressed Sparse Column)** sobre `E_coli_core` (control) y `AraGEM` (objetivo), junto con análisis multivariado (PCA) y priorización de ortólogos en *Solanum lycopersicum*.

## Estructura del Proyecto
* `src/`: Motor Simplex Revisado de Dos Fases y estructuras matriciales Densa/CSC en C11 (`fba_matrix.c`, `simplex.c`, `main.c`).
* `scripts/`: Preprocesamiento binario (`preprocess.py`), verificación con SciPy HiGHS (`verify_ground_truth.py`), gráficos del solver (`plot_simplex_results.py`), búsqueda en 12D (`find_novel_candidates.py`) y análisis bioinformático (`advanced_bio_analysis.py`).
* `data/raw/`: Modelos metabólicos originales (`e_coli_core.json` y `aragem_fba.json`).
* `results/`: Benchmarks CSV (`benchmarks/`) y figuras en 300 DPI (`figures/`).
* `docs/`: Bitácora de decisiones, historial de iteraciones y tabla de ortólogos en tomate.

## Reproducción Completa (Linux / WSL2)

Requisitos: `gcc` (C11), `make`, `valgrind` y Python 3.10+.

1. Crear entorno virtual e instalar dependencias:

    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt

2. Generar los arreglos binarios (`.bin`) y verificar el oráculo SciPy HiGHS:

    python3 scripts/preprocess.py
    python3 scripts/verify_ground_truth.py

3. Compilar y ejecutar el benchmark estadístico en C11 (`E_coli_core` N=30, `AraGEM` N=5):

    make clean && make run

4. Ejecutar la auditoría de memoria dinámica con Valgrind:

    make memcheck

5. Regenerar los gráficos del solver, tabla de candidatos 12D y figuras bioinformáticas:

    python3 scripts/plot_simplex_results.py
    python3 scripts/find_novel_candidates.py
    python3 scripts/advanced_bio_analysis.py

*(Nota: `scripts/plot_benchmarks.py` reproduce únicamente la figura preliminar histórica del kernel S*v a partir del archivo archivado `results/benchmarks/preliminary_benchmark.csv`.)*
