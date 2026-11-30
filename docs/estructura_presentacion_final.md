# Estructura Provisoria — Presentación Final (10 Minutos)
**Proyecto:** Optimización de Solucionadores FBA mediante Matrices Dispersas CSC y Análisis Multivariado del Modelo Metabólico *AraGEM* aplicado a Estrés Hídrico en Tomate  
**Autores:** William Campos y Eduardo Olivos  
**Formato:** 9 Diapositivas + 1 Lámina de Respaldo Oculta (10 min exposición + ronda de preguntas)  
**Estado:** Provisoria (sujeta a ajuste fino cuando se publique la pauta oficial)

---

## Distribución de Tiempos Sugerida
* **Expositor 1 (0:00 – 5:00 | Láminas 1 a 4):** Problema/Hipótesis, *Workflow*, Proceso y Métricas, y Resumen de Optimización en C11.
* **Expositor 2 (5:00 – 10:00 | Láminas 5 a 9):** Las 3 Normalizaciones, PCA y Vecinos, Estrés Hídrico (VI Región), Ortólogos en Tomate (`HSD2`) y Conclusiones/Limitaciones.

---

## Lámina 1: Portada, Problema e Hipótesis (0:00 – 0:45)
* **Título, autores y contexto (15 s):** Optimización FBA en *AraGEM* ($1.737 \times 1.601$, $99{,}77\%$ de ceros) y caracterización de sus $1.404$ genes frente a anegamiento en tomate (*Solanum lycopersicum*).
* **Hipótesis evaluada (30 s):** Implementar un Simplex Revisado de Dos Fases en C11 sobre formato CSC reducirá en $>10\text{x}$ la memoria de la matriz estequiométrica y el tiempo de *Pricing* frente al formato denso sin pérdida de precisión ($\Delta z^* < 10^{-7}$ vs. HiGHS), habilitando un análisis multivariado eficiente para identificar genes candidatos en tomate.

---

## Lámina 2: Flujo de Trabajo Integral — *Workflow* (0:45 – 2:00)
* **Visual (ancho completo):** `docs/workflow_ti.drawio` exportado a PNG/SVG en alta resolución.
* **Exposición (75 s):** Recorrer las 4 etapas de izquierda a derecha conectando de inmediato cada etapa con el problema resuelto en la fila inferior:
  1. Ingesta y CSC $\rightarrow$ crecimiento sin luz en KEGG diagnosticado con filtro de flujos mínimos (pFBA).
  2. Motor FBA en C11 $\rightarrow$ $v=0$ infactible y $B^{-1}$ densa resueltos con 2 Fases y análisis separado.
  3. PCA y Estrés Hídrico $\rightarrow$ colapso del PCA ($99{,}8\%$ ceros) resuelto con 12 variables biológicas por gen.
  4. Ortólogos en Tomate $\rightarrow$ palto ausente en TAIR, acotando el estudio a *Solanum lycopersicum*.

---

## Lámina 3: Proceso Metodológico y Métricas de Validación (2:00 – 3:15)
* **Izquierda — Proceso en dos capas (30 s):**
  * *Cómputo:* Python serializa a binarios crudos (`.bin`) con índices CSC ordenados; C11 (`gcc -O3`) ejecuta Simplex Revisado de Dos Fases con *warm-up* y repeticiones independientes (`E_coli_core` $N=30$; `AraGEM` $N=5$).
  * *Bioinformática:* Filtrado de bordes/*hubs*, PCA vía SVD, barrido de 35 niveles de $\text{O}_2$, vecindad en 12D y auditoría en TAIR/Google Scholar.
* **Derecha — Tabla de Métricas (45 s):**

| Dimensión | Métrica / Herramienta | Criterio de Validación |
| :--- | :--- | :--- |
| Integridad CSC | Norma de Frobenius $\|S\|_F$ | $\|\|S_{\text{CSC}}\|_F - \|S_{\text{Den}}\|_F\| < 10^{-13}$ |
| Exactitud FBA | Oráculo `SciPy HiGHS` | $\|z^*_{\text{C}} - z^*_{\text{HiGHS}}\| < 10^{-7}$ y $\|S\cdot v\|_\infty < 10^{-9}$ |
| Seguridad RAM | `Valgrind --memcheck` | `0 bytes lost`, `0 errors` |
| Rendimiento | `CLOCK_MONOTONIC` ($\mu \pm \sigma$) | *Speedup* separado (*Pricing* vs. Total) |
| Novedad Génica | Distancia 12D + TAIR GO + Scholar | Sin GO biológico específico ni literatura del locus `Solyc` en anegamiento |

---

## Lámina 4: Resultados Computacionales — Resumen de Optimización (3:15 – 5:00)
* **Izquierda (60%):** `results/figures/simplex_solver_benchmark.png`
* **Derecha (40%) — Resultados Finales en `AraGEM` ($N=5$):**

| Métrica en `AraGEM` | Densa | CSC | Resultado |
| :--- | :--- | :--- | :--- |
| Memoria matriz $S$ | $21{,}22\text{ MB}$ | $81{,}08\text{ KB}$ | **268,0x menos RAM** |
| Tiempo *Pricing* | $7.008{,}97 \pm 597{,}46\text{ ms}$ | $17{,}65 \pm 5{,}93\text{ ms}$ | **397,2x *Speedup*** |
| Tiempo Total | $11.710{,}22 \pm 874{,}16\text{ ms}$ | $473{,}07 \pm 123{,}47\text{ ms}$ | **24,75x *Speedup*** |
| Precisión y Heap | Óptimo `33.99968325` | Err: $4{,}58 \times 10^{-9}$ | **0 leaks** (`105/105`) |

* **Idea central a defender (30 s):** Explicar por qué el *speedup* pasa de **397,2x** en *Pricing* a **24,75x** en el total: CSC elimina el cuello de botella en $\pi^T S$, pero la inversa de la base $B^{-1}$ ($1.737 \times 1.737$) sufre *fill-in* denso al pivotear (Ley de Amdahl), absorbiendo la mayor parte del tiempo restante y de la memoria dinámica.

---

## Lámina 5: Depuración y Explicación de las 3 Normalizaciones (5:00 – 6:15)
* **Izquierda:** `results/figures/aragem_cleaned_log_representation.png`
* **Derecha — Por qué se aplicaron 3 transformaciones distintas:**
  1. **Filtrado + $\log_{10}$ (Grados):** Se remueven 65 columnas de frontera y metabolitos *hub* ($\ge 50$ rxns, como `H2O_c` con 457 rxns); $\log_{10}$ corrige la asimetría de ley de potencias.
  2. **PCA Estructural — $\log_{10}(1 + |S_{gm}|)$ + *Z-score* (+ `arcsinh` solo visual):** *Z-score* ($\mu=0, \sigma=1$) impide que coeficientes grandes dominen la SVD; `arcsinh` se aplica **después** de la SVD únicamente para expandir visualmente el centro denso sin alterar el orden relativo.
  3. **PCA Funcional — Normalización por grado ($1/\text{deg}(g)$):** Sobre 12 variables biológicas por gen (compartimentos `_c/_p/_m/_x`, acoplamiento a `ATP`/`NADH`/`H2O`, reversibilidad), dividir por el grado del gen evita que el PCA ordene solo por cantidad de reacciones y revela su perfil subcelular.

---

## Lámina 6: Resultados del PCA y *Guilt-by-Association* (6:15 – 7:30)
* **Visual principal:** `results/figures/aragem_gene_pca_analysis.png` (versión solo Tomate, códigos `Solyc` y estrella en `HSD2`).
* **Lectura guiada (75 s):**
  * **Panel A (4,6% varianza):** Aísla los super-genes pleiotrópicos (`MFP2`, `GSTF6`), pero mantiene compresión central por esparcidad extrema.
  * **Panel B (31,4% varianza):** Separa orgánicamente los $1.404$ genes y ubica 4 controles positivos de estrés (`MFP2`, `GSTF6`, `ADH1`, `PDC1`).
  * **Validación no trivial:** `AT4G17260` (*L-lactato deshidrogenasa*, `Dist_12D = 0,711`) cayó junto a `ADH1` sin compartir reacciones, confirmando que el espacio agrupa rutas anaeróbicas hermanas.
  * **Extracción de candidato:** Descartando parálogos (`Dist = 0,000`), el vecino directo de `ADH1` en 12D es **`AT3G47350` (*HSD2*, `Dist_12D = 0,791`)**.

---

## Lámina 7: Simulación de Estrés Hídrico en la VI Región (7:30 – 8:20)
* **Visual principal:** `results/figures/sixth_region_waterlogging_stress.png`
* **Síntesis en 50 s:**
  * Barrido paramétrico (*dFBA* simplificado) de 35 niveles de oxígeno radicular (`Ex3`) acoplados a cinética de Michaelis-Menten ($K_m = 3{,}2$).
  * Bajo anegamiento severo ($< 3\text{ mmol O}_2$) colapsa la respiración mitocondrial de ATP y se dispara la vía compensatoria de fermentación hipóxica (`ADH1 / PDC1 / GSTF6`).
  * Rigor termodinámico: aquí se acotaron las fuentes espurias de carbono detectadas con pFBA, manteniendo factible `R04937_c` (D-Xilosa) para no bloquear el precursor `Bc5` de biomasa.

---

## Lámina 8: Ortólogos en Tomate y Candidato Novel (`HSD2`) (8:20 – 9:15)
* **Tabla Definitiva (TAIR Homology + Google Scholar):**

| Rol | Locus *Arabidopsis* | Símbolo | Estado Funcional / Literatura | Ortólogo Tomate (`Solyc`) |
| :--- | :--- | :--- | :--- | :--- |
| Control Positivo | `AT3G06860` | *MFP2* | $\beta$-oxidación peroxisomal | `Solyc01g066620.3` (+2) |
| Control Positivo | `AT2G47730` | *GSTF6* | Defensa oxidativa / ROS | `Solyc06g009040.3` (+1) |
| Control Positivo | `AT1G77120` | *ADH1* | Fermentación hipóxica | `Solyc04g064710.3` |
| Control Positivo | `AT4G33070` | *PDC1* | Ruta anaeróbica | `Solyc09g005110.3` (+1) |
| **Candidato Novel** | **`AT3G47350`** | ***HSD2*** | **GO sin proceso específico (`biological_process`); 0 artículos del locus en anegamiento en tomate** | **`Solyc07g052270.3`** (`A0A3Q7I821`) |

* **Dos aclaraciones de rigor (20 s):**
  1. Se descartó `AT5G57850` (*ADCL*, vecino de `PDC1`) al auditar TAIR porque no tiene ortólogo en tomate y es cloroplástico.
  2. La familia HSD tiene antecedentes de estrés en otros cultivos, pero el locus `Solyc07g052270.3` carece de caracterización en anegamiento en tomate, proponiéndose como candidato prioritario para validación experimental.

---

## Lámina 9: Conclusiones, Veredicto y Limitaciones (9:15 – 10:00)
* **Veredicto sobre la Hipótesis:** **Aceptada.** La estructura CSC superó ampliamente el umbral de $10\text{x}$ en memoria (**268,0x** menos RAM en $S$) y en *Pricing* (**397,2x** más rápido), manteniendo precisión de grado industrial ($4{,}58 \times 10^{-9}$ vs. HiGHS) y seguridad total en memoria (`0 leaks` en Valgrind).
* **Síntesis del Aporte Bioinformático:** La integración del motor FBA con las 3 normalizaciones, el PCA funcional y el barrido de estrés hídrico permitió pasar de una red dispersa de $1.404$ genes a la propuesta fundamentada de un ortólogo concreto en tomate sin clasificación previa en anegamiento: **`AT3G47350` (*HSD2*) $\rightarrow$ `Solyc07g052270.3`**.
* **Limitaciones Declaradas del Alcance:**
  * *Computacional:* El *fill-in* denso de la inversa de la base $B^{-1}$ ($24{,}14\text{ MB}$) acota el *speedup* total del solver a $24{,}75\text{x}$.
  * *Modelamiento:* El barrido de $\text{O}_2$ asume estado pseudo-estacionario instantáneo y composición estequiométrica fija de `BIO_L` bajo anoxia.
  * *Biológica:* La asociación de `HSD2` con la respuesta hipóxica es topológica y redox (*guilt-by-association*), no evidencia experimental de expresión diferencial.

---

## Lámina 10 (Oculta — Solo para Ronda de Preguntas)
* **Caso de Control (`E_coli_core`, $N=30$):** $88$ iteraciones (`57` Fase I, `31` Fase II), óptimo `0.87392151` (Err: $3{,}03 \times 10^{-9}$), compresión $11{,}6\text{x}$ ($53{,}44\text{ KB}$ vs. $4{,}59\text{ KB}$), *speedup* $6{,}27\text{x}$ en *Pricing* y $3{,}10\text{x}$ total.
* **Auditoría `Valgrind`:** `105 allocs, 105 frees`, `47,039,524 bytes allocated`, `0 bytes in 0 blocks in use at exit`, `0 errors from 0 contexts`.
