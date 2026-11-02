# Estructura y Guion de la Presentación de Avance (10 Minutos)
**Proyecto:** Optimización de Solucionadores FBA mediante Matrices Dispersas CSC y Análisis Multivariado del Modelo Metabólico *AraGEM*  
**Autores:** William Campos, Eduardo Olivos  
**Formato:** 9 Diapositivas (10 min exposición + 5 min preguntas)

---

## Distribución de Tiempos Sugerida (Nota Individual)
* **Expositor 1 (0:00 – 5:15 | Láminas 1 a 5):** Problema, Relevancia, Hipótesis, Objetivos y Metodología (Criterios 1 al 4 = 60 puntos).
* **Expositor 2 (5:15 – 10:00 | Láminas 6 a 9):** Plan de Evaluación, Resultados Parciales (Preprocesamiento/PCA y Motor C), Resultados Esperados y Próximos Pasos (Criterios 5 al 7 = 40 puntos).

---

## Lámina 1: Portada e Identificación (0:00 – 0:30)
* **Título:** Optimización de Solucionadores FBA mediante Matrices Dispersas CSC y Análisis Multivariado del Modelo Metabólico *AraGEM*
* **Subtítulo:** Presentación de Avance — Ciencia e Ingeniería Computacional
* **Integrantes:** William Campos y Eduardo Olivos

---

## Lámina 2: Criterio 1 — Propósito y Relevancia del Proyecto (10 pts | 0:30 – 1:45)

### Contenido en la Diapositiva (Izquierda: Texto + Tabla | Derecha: Figura)
* **Problema y Contexto:** El Análisis de Balance de Flujos (FBA) permite predecir tasas de crecimiento vegetal y respuestas metabólicas ante estrés abiótico (como el estrés hídrico e hipoxia radicular por lluvias intensas en la Región de O'Higgins). Sin embargo, evaluar perturbaciones genéticas a escala genómica exige resolver miles de problemas de programación lineal sobre matrices estequiométricas $S$ altamente dispersas.
* **Brecha Computacional y de Datos:**
  1. Operar *AraGEM* como matriz densa desperdicia el **99,77 %** de la memoria en ceros, desbordando la caché del procesador.
  2. La presencia de metabolitos ubicuos (*hubs*) y reacciones artificiales de frontera introduce ruido estadístico al analizar los **1.404 genes** asociados a la red.
* **Elemento Visual Derecho:** Incluir figura `results/figures/aragem_spy_plot.png`.

### Tabla de Alcance e Instancias de Estudio (Colocar abajo o a la izquierda)
| Parámetro Estructural | `E_coli_core` (Control) | `AraGEM` (Objetivo) | Impacto Computacional |
| :--- | :--- | :--- | :--- |
| **Organismo** | *Escherichia coli* | *Arabidopsis thaliana* | Escala bacteriana vs. planta vascular |
| **Metabolitos (Filas $M$)** | 72 | 1.737 | Restricciones de balance ($S \cdot v = 0$) |
| **Reacciones (Columnas $N$)** | 95 | 1.601 | Variables acotadas ($65$ de frontera) |
| **Celdas Totales ($M \times N$)** | 6.840 | 2.780.937 | Huella densa de $21,22\text{ MB}$ en RAM |
| **No Nulos ($nnz$ / Esparcidad)** | 360 ($94,74\%$) | 6.385 ($99,77\%$) | $99,77\%$ de operaciones densas son por $0$ |

---

## Lámina 3: Criterio 2 — Planteamiento de la Hipótesis (15 pts | 1:45 – 3:00)

### Contenido en la Diapositiva
* **Hipótesis Central:**
  *"Bajo el mismo conjunto de instancias metabólicas (`E_coli_core` y `AraGEM`), la implementación de un solucionador Simplex Revisado de Dos Fases en C11 operando sobre la estructura dispersa **CSC (Compressed Sparse Column)** reducirá en al menos un orden de magnitud ($>10\text{x}$) el consumo de memoria RAM y el tiempo de ejecución en la fase de Pricing respecto a una representación **Densa**, manteniendo una calidad de solución equivalente ($\Delta z^* < 10^{-7}$ respecto al oráculo HiGHS y residuo $\|S \cdot v\|_\infty < 10^{-9}$), lo que permitirá caracterizar eficientemente los clústeres génicos identificados mediante PCA log-normalizado."*
* **Variables del Diseño Experimental:**
  * **Variables Independientes:** Representación matricial (CSC vs. Densa) y esquema de normalización estequiométrica ($\log_{10}$ vs. grado génico).
  * **Variables Dependientes:** Memoria reservada en RAM (bytes), tiempo de CPU en *Pricing* y ciclo total (ms), error numérico del óptimo ($|z_{\text{C}}^* - z_{\text{HiGHS}}^*|$) y varianza explicada en PCA (%).
* **Condición de Refutación:** La hipótesis se rechazará si la compresión CSC degrada la precisión numérica del vértice óptimo o no logra superar estadísticamente el rendimiento temporal del formato denso.

---

## Lámina 4: Criterio 3 — Objetivos del Trabajo (15 pts | 3:00 – 4:00)

### Contenido en la Diapositiva
* **Objetivo General:**
  Desarrollar y validar un motor de optimización FBA de alto rendimiento en C11 basado en matrices dispersas CSC para el modelo *AraGEM*, integrando reducción de dimensionalidad (PCA) sobre su red génica para el análisis de respuestas frente a estrés hídrico agrícola.
* **Objetivos Específicos:**
  1. **Preprocesar y depurar** la matriz estequiométrica de *AraGEM*, filtrando el ruido de reacciones de frontera y aplicando normalización logarítmica y PCA sobre sus $1.404$ genes para identificar clústeres de alta pleiotropía.
  2. **Implementar desde cero en C11** las estructuras matriciales Densa y CSC junto con un algoritmo Simplex Revisado de Dos Fases para variables acotadas ($LB \le v \le UB$).
  3. **Evaluar estadísticamente** la compresión en RAM, el tiempo de *Pricing* y el tiempo de resolución total entre CSC y Densa utilizando `E_coli_core` como caso de control y `AraGEM` como modelo objetivo.
  4. **Simular escenarios de hipoxia/anegamiento radicular** en *AraGEM* y vincular los genes críticos del PCA con sus ortólogos en cultivos relevantes de la VI Región (tomate y palto).

---

## Lámina 5: Criterio 4 — Metodología Propuesta (20 pts | 4:00 – 5:15)

### Contenido en la Diapositiva (Diagrama de Flujo en 3 Etapas)
1. **Etapa 1: Ingesta, Filtrado y Preprocesamiento Binario (Python)**
   * Lectura de `e_coli_core.json` y `aragem_fba.json`.
   * Identificación y filtrado de las 65 columnas de frontera (`Bc1..Bc38`, `BIO_L`, `V0001..V0008`, `Ex1..Ex18`) y detección de metabolitos *hub*.
   * Ordenamiento canónico de índices de fila por columna (localidad espacial en caché) y exportación directa a arreglos binarios (`.bin`) para eliminar el *overhead* de parseo de texto en C.
2. **Etapa 2: Motor Algebraico y Simplex Revisado de Dos Fases (C11 — `gcc -O3`)**
   * Carga directa al *heap* mediante `fread()`. Estructura CSC de tres vectores contiguos: `values` (`double`), `row_indices` (`int32_t`) y `col_pointers` (`int32_t`).
   * **Simplex Revisado de Dos Fases con Variables Acotadas:** Fase I indispensable para hallar factibilidad inicial ante restricciones de mantenimiento no nulas (`ATPM = 8.39` en *E. coli*); Fase II para maximizar flujo de biomasa (`BIO_L`).
3. **Etapa 3: Análisis Multivariado de Genes (SVD / PCA)**
   * Construcción de la matriz Gen $\times$ Metabolito ($1.404 \times 1.737$), transformación $\log_{10}(1 + |S|)$ y normalización por grado génico y compartimento subcelular (`_c`, `_p`, `_m`, `_x`) mediante Descomposición en Valores Singulares (SVD).
* **Garantía de Reproducibilidad:** Repositorio Git/GitHub sincronizado, automatización mediante `Makefile` (`-Wall -Wextra -Werror -pedantic`), entorno virtual aislado y bitácoras de decisiones e iteraciones.

---

## Lámina 6: Criterio 5 — Plan de Evaluación y Validación (15 pts | 5:15 – 6:30)

### Contenido en la Diapositiva
* **Protocolo Experimental:**
  * Comparación directa bajo las mismas instancias binarias y camino determinista de pivoteo (Regla de Dantzig).
  * Ejecución de calentamiento (*warm-up* descartado) para estabilizar caché L1/L2 y frecuencia de CPU (*Turbo Boost* en WSL2), seguida de $N=30$ repeticiones independientes en `E_coli_core` y $N=5$ en `AraGEM`.

### Tabla de Métricas y Controles de Validación
| Dimensión Evaluada | Métrica / Herramienta | Referencia (Oráculo) | Umbral de Aceptación |
| :--- | :--- | :--- | :--- |
| **Integridad de Compresión** | Norma de Frobenius $\|S\|_F$ | Matriz Densa IEEE 754 | $\|\|S_{\text{CSC}}\|_F - \|S_{\text{Den}}\|_F\| < 10^{-13}$ |
| **Exactitud de Optimización** | Valor objetivo óptimo $z^*$ | Solver `SciPy HiGHS` | Error absoluto $|z_{\text{C}}^* - z_{\text{HiGHS}}^*| < 10^{-7}$ |
| **Factibilidad Física** | Residuo estequiométrico | Estado estacionario nulo | $\|S \cdot v\|_\infty < 10^{-9}$ y violación cotas $< 10^{-11}$ |
| **Seguridad de Memoria** | Auditoría dinámica en Heap | `Valgrind --memcheck` | `0 bytes lost` ($105$ allocs = $105$ frees) |
| **Rendimiento Temporal** | Tiempo CPU ($\mu \pm \sigma$) | `CLOCK_MONOTONIC` | Separación estadística significativa |

---

## Lámina 7: Criterio 6 (Parte A) — Resultados Parciales: Limpieza, Log-Normalización y PCA Génico (15 pts | 6:30 – 7:45)

### Contenido en la Diapositiva (Mostrar las 2 Figuras Bioinformáticas de Avance)
* **Figura Izquierda:** `results/figures/aragem_cleaned_log_representation.png`
* **Figura Derecha:** `results/figures/aragem_gene_pca_avance.png`
* **Hallazgos Obtenidos (Respuesta al análisis estructural de la matriz):**
  * **Origen de las filas densas:** La red exhibe una topología Libre de Escala (*Scale-Free*). La fila `971` corresponde al agua citosólica (`S_H2O_c`), presente en **457 reacciones (28,54 % del total)**, seguida por protones (`965`, 184 rxns) y `ATP` (`561`, 160 rxns).
  * **Efecto del filtrado y transformación $\log_{10}$:** Al remover las 65 reacciones de borde y atenuar los *hubs*, emerge la estructura modular real de las $1.536$ reacciones enzimáticas internas.
  * **Agrupación en el PCA (1.404 genes):** La normalización logarítmica y por grado génico evita el colapso ortogonal en el origen y separa claramente del metabolismo basal a tres clústeres de alta pleiotropía asociados a respuesta ante estrés:
    1. **$\beta$-oxidación peroxisomal:** `AT3G06860` (*MFP2*) y `AT4G29010` (*AIM1*) con 23 reacciones.
    2. **Defensa antioxidante (Glutatión S-Transferasas):** `AT2G47730` (*GSTF6*) y familia *GST* con 20 reacciones.
    3. **Fermentación hipóxica:** `AT1G77120` (*ADH1*) y `AT4G33070` (*PDC1*).

---

## Lámina 8: Criterio 6 (Parte B) — Resultados Computacionales Obtenidos vs. Esperados (7:45 – 9:00)

### Contenido en la Diapositiva (Izquierda: Figura | Derecha: Tabla Comparativa)
* **Figura Izquierda:** `results/figures/preliminary_benchmark_comparison.png`

### Tabla de Progreso Computacional (Distinción Obtenido vs. Esperado según Rúbrica)
| Experimento / Prueba | Formato Denso | Formato CSC | Mejora / Estado Actual |
| :--- | :--- | :--- | :--- |
| **Memoria RAM (`AraGEM`)** | $21,22\text{ MB}$ ($22.247.496\text{ B}$) | **$81,08\text{ KB}$ ($83.028\text{ B}$)** | **268,0x menos RAM** *(Obtenido - Cabe en Caché L2)* |
| **Norma Frobenius $\|S\|_F$** | $101,52031156$ | **$101,52031156$** | **Diff: $1,42 \times 10^{-14}$** *(Obtenido - Cero pérdida)* |
| **Kernel $S \cdot v$ (5.000 iter)** | $7.679,90\text{ ms}$ | **$23,07\text{ ms}$** | **332,96x Speedup** *(Obtenido)* |
| **Simplex 2 Fases (`E_coli_core`)** | $0,436 \pm 0,101\text{ ms}$ | **$0,138 \pm 0,046\text{ ms}$** | **3,17x Speedup** *(Obtenido - Óptimo `0.87392151`)* |
| **Auditoría `Valgrind` en C11** | Sin fugas | **$105$ allocs / $105$ frees** | **`0 errors, 0 bytes lost`** *(Obtenido y certificado)* |
| **Simplex Pricing (`AraGEM`)** | $\sim 7.000\text{ ms}$ *(Proyectado)* | **$< 25\text{ ms}$ *(Esperado)*** | **$> 300\text{x}$ Speedup esperado** *(En consolidación)* |
| **Simplex Total (`AraGEM`)** | $\sim 12.000\text{ ms}$ *(Proyectado)* | **$\sim 450\text{ ms}$ *(Esperado)*** | **$\sim 25\text{x}$ esperado** *(Acotado por Ley de Amdahl en $B^{-1}$)* |

---

## Lámina 9: Criterio 7 — Conclusiones del Avance, Limitaciones y Próximos Pasos (10 pts | 9:00 – 10:00)

### Contenido en la Diapositiva
* **Síntesis de lo Logrado hasta la Fecha:**
  * Implementación completa y verificada en C11 (`0 leaks` en Valgrind) del motor algebraico CSC y Simplex de Dos Fases, logrando una compresión de **268x en memoria** y **332,9x de aceleración** en operaciones matriciales sobre *AraGEM*.
  * Depuración estructural de la matriz y caracterización mediante SVD/PCA de los **1.404 genes**, aislando los clústeres génicos candidatos frente a estrés abiótico (*MFP2*, *GSTF6*, *ADH1*).
* **Limitaciones y Dificultades Encontradas en el Avance:**
  1. *Parametrización nativa del JSON (Fotones vs. Biomasa):* El archivo original traía fija la biomasa foliar (`BIO_L = 0.11`) y optimizaba la entrada de luz (`Ex16`), exigiendo auditar y reconfigurar las cotas para modelar el crecimiento vegetativo real.
  2. *Crecimiento artificial sin luz (`Ex16 = 0`) por artefactos de KEGG:* Al probar el modelo en oscuridad, seguía produciendo biomasa sin consumir CO2. Mediante FBA parsimonioso (norma $L_1$) se descubrieron reacciones truncadas que creaban carbono desde el agua (`R00135_c`: $\text{H}_2\text{O} \rightarrow \text{L-Prolina}$) y ciclos internos artificiales.
  3. *Colapso en el origen en PCA disperso y escalabilidad de $B^{-1}$:* La esparcidad del 99,77% comprimía el 98% de los genes sobre $(0,0)$ en un PCA estándar (corregido mediante descriptores por compartimento y grado génico), mientras que a nivel algorítmico la inversión explícita de la base $B^{-1}$ ($1.737 \times 1.737$) representa la principal limitación teórica (Ley de Amdahl) a evaluar en AraGEM.

### Tabla de Próximos Pasos Priorizados (Cronograma de Cierre)
| Hito / Plazo | Actividad Técnica Priorizada | Entregable Verificable |
| :--- | :--- | :--- |
| **Semana 1–2 Nov** | Consolidación del benchmark estadístico multi-corrida del Solver Simplex completo sobre `AraGEM` | Curvas de *speedup* en *Pricing* vs. Tiempo Total del Solver |
| **Semana 3 Nov** | Simulación FBA no-lineal de estrés por anegamiento/hipoxia radicular (lluvias en la VI Región) cerrando disponibilidad de $\text{O}_2$ (`Ex3`) | Gráficas de transición metabólica: colapso de ATP mitocondrial vs. activación hipóxica (`ADH1/PDC1/GSTF6`) |
| **Semana 4 Nov** | Consulta de los loci críticos del PCA (`AT3G06860`, `AT2G47730`, `AT1G77120`) en **TAIR** (5 consultas/día) | Tabla de ortólogos funcionales en Tomate (*S. lycopersicum*) y Palto (*P. americana*) |
| **Diciembre** | Integración de resultados finales, análisis crítico de limitaciones y redacción del artículo final | Informe técnico final y repositorio C11/Python completo |
