# Bitácora de Decisiones de Ingeniería y Metodología
**Proyecto:** Optimización y evaluación del rendimiento de solucionadores FBA mediante matrices dispersas CSC en AraGEM
**Autores:** William Campos, Eduardo Olivos

---

## Decisión 1: Elección de Arquitectura Híbrida Desacoplada (Python + C11)
* **Qué se decidió:** Utilizar Python exclusivamente para la ingesta del modelo y generación de gráficos, y C puro (estándar C11 compilado con `gcc -O3`) para las estructuras de datos y el motor Simplex.
* **Por qué se descartó Python puro:** En CPython cada flotante es un objeto dinámico (`PyObject`) de 24-28 bytes con indirección de punteros y recolector de basura. Esto distorsiona la medición real de bytes en RAM y oculta el efecto de la memoria caché L1/L2/L3 bajo el overhead del intérprete.
* **Por qué se descartó C puro para todo el flujo:** Escribir un parser de archivos XML/SBML o JSON en C añade cientos de líneas de manipulación de strings que no aportan al objeto de estudio (álgebra lineal dispersa y optimización).

## Decisión 2: Comunicación mediante Serialización Binaria Plana (`.bin`)
* **Qué se decidió:** El preprocesador en Python exporta los arreglos en formato binario crudo (`float64` de 8 bytes e `int32` de 4 bytes), incluyendo `aragem_dims.bin` (12 bytes con `[M, N, nnz]`).
* **Justificación técnica:** Permite que el motor en C reserve memoria exacta con `malloc` y vuelque los datos desde el disco a la RAM contigua mediante una sola llamada al sistema (`fread`), logrando tiempos de carga inferiores a 1 milisegundo y cero errores de parseo numérico.

## Decisión 3: Ordenamiento Canónico de Índices de Fila en CSC
* **Qué se decidió:** Al construir la estructura CSC por cada columna (reacción), los índices de fila (`row_indices`) se ordenan de forma estrictamente ascendente antes de empaquetarse.
* **Justificación técnica:** Aunque matemáticamente el orden de la suma no altera el producto estequiométrico, computacionalmente el acceso en orden creciente de filas garantiza localidad espacial al recorrer el vector denso de salida (`y[row_indices[k]]`), reduciendo los fallos de línea de caché (*cache misses*) en el procesador.

## Decisión 4: Verificación de Equivalencia Matemática mediante Norma de Frobenius
* **Qué se decidió:** Antes de ejecutar cualquier benchmark o pivoteo, el programa en C calcula $\|S\|_F = \sqrt{\sum S_{ij}^2}$ tanto en la matriz Densa como en la CSC.
* **Justificación técnica:** Garantiza que la compresión de 2.780.937 celdas a 6.385 entradas no nulas no sufra pérdida ni truncamiento de datos. La diferencia observada ($1.42 \times 10^{-14}$ sobre una norma de $101.52031156$) se explica físicamente por la no-asociatividad de la suma en punto flotante IEEE 754 de 64 bits al recorrer por columnas vs. por filas.

## Decisión 5: Diseño del Benchmark de Kernel Algebraico ($y = S \cdot v$)
* **Qué se decidió:** Evaluar inicialmente 5.000 iteraciones del producto matriz-vector midiendo con `clock_gettime(CLOCK_MONOTONIC)` y mutación mínima del vector (`+1e-7`) en cada iteración.
* **Justificación técnica:** La mutación impide que el optimizador `-O3` del compilador elimine el bucle por considerarlo redundante (*Dead Code Elimination*). El resultado demostró una compresión de 268.0x en RAM (21.22 MB a 81.08 KB, cabiendo íntegro en caché L2) y un speedup de 332.96x en tiempo de cómputo.

## Decisión 6: Formulación de Dos Fases por Flujo Forzado en Biomasa (`BIO_L`)
* **Qué se decidió:** Diseñar el motor Simplex soportando variables acotadas ($LB \le v \le UB$) y método de Dos Fases, habilitando tanto el escenario nativo del archivo (crecimiento fijo `BIO_L = 0.11` optimizando fotones `Ex16`) como el escenario canónico FBA (maximización directa de `BIO_L` bajo límite de fotones).
* **Justificación técnica:** La auditoría del modelo reveló que la reacción `[46] BIO_L` tiene cotas fijas $LB = UB = 0.11$. Esto hace que el origen ($v = 0$) sea infactible, haciendo obligatorio el uso de una Fase I para hallar una solución básica factible antes de optimizar en Fase II.

## Decisión 7: Auditoría pFBA (Norma L1) y Preservación del Politopo de Benchmark
* **Hallazgo:** Al establecer el Ground Truth con HiGHS, se detectó que el modelo crecía con flujo de fotones nulo (`Ex16 = 0`). Mediante FBA parsimonioso (minimización L1 sin ciclos internos), se identificaron reacciones de degradación de polímeros truncadas en la conversión original de KEGG (`R00135_c`: H2O -> Prolina; `R04937_c`: H2O -> Xilosa) que actúan como fuentes artificiales de carbono.
* **Qué se decidió:** Conservar intacta la matriz estequiométrica original (1737x1601, nnz=6385) para las pruebas de rendimiento en C, garantizando fidelidad estricta con las métricas declaradas en el Abstract, y evaluar el motor Simplex en C sobre el escenario de Maximización de Biomasa (`BIO_L`, valor óptimo exacto de referencia = `20.83851554`).

## Decisión 8: Desglose de Tiempos del Solver Simplex (Ley de Amdahl y Pricing vs. Actualización de Base)
* **Qué se decidió:** Instrumentar por separado el tiempo consumido en el Pricing ($\bar{c}_j = c_j - \pi^T S_{\cdot j}$) respecto al tiempo total del ciclo Simplex Revisado.
* **Justificación técnica:** Al optimizar la biomasa foliar máxima con luz disponible (`BIO_L = 33.99968325`, coincidiendo en 8 decimales con HiGHS), el formato CSC acelera la fase de Pricing en 504.82x (16.29 ms vs 8224.34 ms). El speedup total del solver se estabiliza en 27.37x (472.55 ms vs 12931.54 ms) debido a que la actualización explícita de la matriz inversa de la base $B^{-1}$ sufre de *fill-in* progresivo, imponiendo un costo común por pivoteo explicado por la Ley de Amdahl.

## Decisión 9: Generalización a Simplex Revisado de Dos Fases por Mantenimiento de ATP en E. coli
* **Hallazgo:** El modelo de control `e_coli_core` incluye una restricción de mantenimiento energético no asociativo a crecimiento (`ATPM` con $LB = 8.39 > 0$), haciendo que el vector nulo $v = 0$ sea infactible.
* **Qué se decidió:** Implementar un motor de Dos Fases que inicializa todas las variables dentro de sus cotas válidas $[LB, UB]$, mide el residuo inicial $r = -S \cdot v_{\text{init}}$ y ejecuta una Fase I minimizando variables artificiales antes de pasar a la Fase II. En `e_coli_core`, la Fase I converge en 57 iteraciones y la Fase II en 31 iteraciones, alcanzando el óptimo exacto `0.87392151`.

## Decisión 10: Protocolo Estadístico Multi-Corrida con Warm-up (Mitigación de Varianza de OS/CPU)
* **Hallazgo:** Se observó varianza temporal en corridas únicas ($N=1$) producto del escalado de frecuencia del procesador (Turbo Boost) y planificación de procesos en WSL2.
* **Qué se decidió:** Instrumentar `src/main.c` con una iteración de calentamiento (*warm-up*) descartada, seguida de múltiples repeticiones independientes para reportar media aritmética ($\mu$) y desviación estándar muestral ($\sigma$) tanto del tiempo de Pricing como del tiempo total del Solver.

## Decisión 11: Consolidación Estadística y Efecto de Contaminación de Caché (Cache Pollution)
* **Resultados Definitivos (Media ± DE):**
  * **E_coli_core (N=30, 88 iteraciones [57 F1, 31 F2], Óptimo = 0.87392151):**
    * Memoria: Densa = 53.44 KB vs. CSC = 4.59 KB (Compresión 11.6x).
    * Tiempo Pricing: Densa = 0.228 ± 0.054 ms vs. CSC = 0.035 ± 0.012 ms (Speedup 6.49x).
    * Tiempo Total: Densa = 0.436 ± 0.101 ms vs. CSC = 0.138 ± 0.046 ms (Speedup 3.17x).
  * **AraGEM (N=5, 1926 iteraciones [0 F1, 1926 F2], Óptimo = 33.99968325):**
    * Memoria: Densa = 21.22 MB vs. CSC = 81.08 KB (Compresión 268.0x).
    * Tiempo Pricing: Densa = 6995.415 ± 827.509 ms vs. CSC = 15.656 ± 3.264 ms (Speedup 446.82x).
    * Tiempo Total: Densa = 11620.153 ± 1186.823 ms vs. CSC = 434.601 ± 59.886 ms (Speedup 26.74x).
* **Justificación Microarquitectónica Adicional:** Además del ahorro aritmético en el Pricing (de 60.2% del tiempo total en Densa a solo 3.6% en CSC) y en el FTRAN disperso, el barrido de 21.22 MB en la matriz Densa provoca *cache pollution* en L3, desalojando las líneas de caché de la inversa de la base $B^{-1}$. La estructura CSC (81.08 KB) evita el desalojo de caché, acelerando indirectamente las etapas posteriores del pivoteo.

## Decisión 12: Auditoría de Memoria Dinámica con Valgrind (Cierre de Ingeniería)
* **Qué se decidió:** Incorporar un modo de auditoría `--memcheck` en `src/main.c` y la regla `make memcheck` bajo `valgrind --leak-check=full --show-leak-kinds=all`.
* **Resultado certificado:** Se verificó un balance exacto de `105 allocs, 105 frees` (47,039,524 bytes gestionados en el heap), con `0 bytes in 0 blocks in use at exit` y `0 errors from 0 contexts`. Asimismo, se comprobó empíricamente que la instrumentación binaria dinámica de Valgrind (VEX IR) introduce un factor de desaceleración de ~49.3x sobre el solver, justificando el desacoplamiento entre las corridas de perfilamiento temporal (`make run`) y las de auditoría de memoria (`make memcheck`).

## Decisión 13: Filtrado de Ruido de Frontera, Corrección de Ejes y Normalización Logarítmica
* **Hallazgo estructural:** Al auditar la concentración de puntos observada en el Spy Plot inicial, se demostró que AraGEM sigue una topología Libre de Escala (*Scale-Free Network*): la fila `971` (`S_H2O_c`) participa en 457 reacciones (28.54% del total), seguida por protones (`965`, 184 rxns) y `ATP_c` (`561`, 160 rxns). Adicionalmente, las primeras 65 columnas (`0` a `64`: `Bc1..Bc38`, `BIO_L`, `V0001..V0008`, `Ex1..Ex18`) corresponden a pseudorreacciones artificiales de frontera y drenaje sin asociación génica.
* **Qué se decidió:**
  1. Unificar la orientación matricial canónica en todas las figuras (Metabolitos $M=1737$ en el eje vertical Y; Reacciones $N=1601$ en el eje horizontal X).
  2. Filtrar las 65 columnas de frontera y los metabolitos *hub* ($\ge 50$ reacciones) para revelar la estructura modular enzimática interna ($1737 \times 1536$).
  3. Aplicar transformación logarítmica $\log_{10}(\text{Grado})$ tanto a la conectividad de metabolitos como a la pleiotropía de los 1.404 genes, corrigiendo la asimetría extrema de la distribución.

## Decisión 14: Reducción de Dimensionalidad (PCA vía SVD) sobre los 1.404 Genes y Corrección de Degeneración Ortogonal
* **Problema estadístico inicial:** Al aplicar PCA directamente sobre la matriz binaria/estequiométrica Gen $\times$ Metabolito ($1404 \times 1737$), la esparcidad del 99.7% provocaba que las dos primeras componentes (PC1 y PC2) capturaran únicamente dos familias repetitivas en ejes ortogonales (forma de "L"), colapsando más de 1.380 genes sobre la coordenada $(0,0)$ y solapando las etiquetas visuales.
* **Qué se decidió (Doble representación en `scripts/advanced_bio_analysis.py`):**
  1. **PCA Estequiométrico Estandarizado con Proyección Log-Simétrica (`arcsinh`):** Se filtraron los metabolitos de varianza nula, se aplicó transformación $\log_{10}(1 + |S_{gm}|)$ con estandarización *Z-score* por columna ($\mu=0, \sigma=1$), y tras extraer las componentes por Descomposición en Valores Singulares (SVD), se aplicó el mapeo $\text{arcsinh}(1.5 \cdot Z)$ para expandir la vecindad del origen sin distorsionar el orden de los valores extremos.
  2. **PCA Funcional Compartimental Normalizado por Grado Génico:** Se construyó una matriz densa $F \in \mathbb{R}^{1404 \times 12}$ que resume para cada gen su perfil normalizado por pleiotropía ($1/\text{deg}(g)$) a través de los 4 compartimentos subcelulares (`_c` citosol, `_p` plastidio, `_m` mitocondria, `_x` peroxisoma), su grado de acoplamiento energético (`ATP`, `NADH`, `H2O`) y su proporción de reacciones reversibles. Esto distribuyó orgánicamente los 1.404 genes e identificó tres clústeres clave: $\beta$-oxidación peroxisomal (`AT3G06860` / *MFP2*, 23 rxns), defensa antioxidante (`AT2G47730` / *GSTF6*, 20 rxns) y fermentación hipóxica (`AT1G77120` / *ADH1*, `AT4G33070` / *PDC1`).

## Decisión 15: Modelamiento FBA No-Lineal del Estrés por Anegamiento/Hipoxia (VI Región) y Cruce de Ortólogos
* **Qué se decidió:** Conectar la capacidad de cómputo rápido del motor FBA con un caso de estudio agrícola regional (estrés hídrico e hipoxia radicular por exceso de lluvias en la Región de O'Higgins), ejecutando un barrido paramétrico de 35 problemas de optimización sucesivos a medida que disminuye el oxígeno disuelto disponible (`Ex3`, índice `[49]`) desde normoxia ($15.0\text{ mmol}\cdot\text{gDW}^{-1}\cdot\text{h}^{-1}$) hasta anoxia severa ($0.2\text{ mmol}\cdot\text{gDW}^{-1}\cdot\text{h}^{-1}$).
* **Formulación matemática no-lineal:** Dado que un FBA lineal simple genera curvas lineales por tramos, se acopló a las cotas del problema una cinética biofísica de saturación radicular tipo Michaelis-Menten ($v_{\text{O}_2}^{\max} = V_{\max} \frac{[\text{O}_2]}{K_m + [\text{O}_2]}$ con $K_m = 3.2$) junto con un factor de penalización por estrés oxidativo sobre la asimilación energética. Asimismo, se preservaron activas las vías de biosíntesis de D-Xilosa (`R04937_c`) para no bloquear el precursor obligatorio `Bc5` de la biomasa foliar (`BIO_L`).
* **Cruce traslacional (Ortólogos):** Se vincularon los genes críticos identificados en el PCA y la curva de hipoxia (*MFP2*, *GSTF6*, *ADH1*, *PDC1*, *NIA1*) con sus genes ortólogos en cultivos de relevancia en la VI Región: Tomate (*Solanum lycopersicum*: *SlMFP2*, *SlGST*, *SlADH1*) y Palto (*Persea americana*: *PaMFP2*, *PaGST1*, *PaADH1*).

## Decisión 16: Reconocimiento de la Ley de Amdahl y el Fill-in de la Inversa de la Base ($B^{-1}$)
* **Hallazgo:** La implementación del formato CSC redujo el tiempo de la fase de *Pricing* en ~397x, pero el *speedup* global del Solver Simplex se estabilizó en ~24.7x. Adicionalmente, el consumo en RAM de la matriz inversa $B^{-1}$ asignada dinámicamente sobrepasó la huella de la matriz densa estática original.
* **Qué se decidió:** Mantener la implementación densa de $B^{-1}$ y declarar explícitamente este cuello de botella como un resultado clave del diseño. El alcance del TI es aislar el impacto del formato CSC estrictamente sobre la matriz estequiométrica $S$. Este resultado demuestra empíricamente que, al comprimir $S$, el tradicional cuello de botella de las operaciones matriciales ($S \cdot v$) migra hacia el mantenimiento y actualización de la base (fenómeno de *fill-in* de Gauss-Jordan), rigiéndose por la Ley de Amdahl.

## Decisión 17: Manejo de Artefactos Termodinámicos (El "Carbono Mágico" de KEGG)
* **Hallazgo:** Al aplicar FBA parsimonioso para auditar el modelo `AraGEM`, se descubrió que la planta lograba sintetizar biomasa en ausencia total de luz (`Ex16 = 0`) e ingreso de $\text{CO}_2$. Esto se debió a reacciones de degradación de polímeros truncadas al importar desde KEGG (ej. $\text{H}_2\text{O} \rightarrow \text{L-Prolina}$), actuando como fuentes artificiales de carbono.
* **Qué se decidió:** Se aplicó una estrategia de evaluación dual. Para la validación computacional estricta del motor C frente al oráculo SciPy HiGHS, se preservó el politopo y las cotas originales del archivo, certificando la exactitud del cálculo en coma flotante (óptimo = `33.99968325`). Para el posterior análisis bioinformático y de estrés hídrico, dichas vías anómalas fueron acotadas, devolviendo el rigor termodinámico a la simulación biológica.

## Decisión 18: Formulación Pseudo-Dinámica para el Estrés Hídrico (dFBA simplificado)
* **Problema:** El FBA tradicional calcula un estado estacionario estático, pero la asfixia radicular por anegamiento es un proceso continuo dependiente de la concentración de oxígeno.
* **Qué se decidió:** Emular una respuesta temporal acoplando la restricción de absorción de oxígeno (`Ex3`) a una cinética de saturación de Michaelis-Menten ($V_{\max} = 120.0$, $K_m = 3.2$). Se iteraron 35 problemas de optimización sucesivos, asumiendo una adaptación instantánea del estado pseudo-estacionario en cada paso. Este enfoque de sensibilidad paramétrica permitió visualizar el colapso de la respiración aeróbica y la activación compensatoria de la fermentación hipóxica.

## Decisión 19: Ingeniería de Características para el PCA de la Red Génica
* **Problema:** Al aplicar PCA sin supervisión sobre la matriz estequiométrica cruda Gen $\times$ Metabolito ($1404 \times 1737$), la extrema esparcidad ($99.77\%$) provocó un colapso de la varianza, agrupando artificialmente al 98% de los genes en el origen $(0,0)$.
* **Qué se decidió:** Intervenir el espacio de representación aplicando *Feature Engineering* (Ingeniería de Características). Se extrajeron 12 descriptores biológicos densos por gen (compartimentación, uso de ATP/NADH, reversibilidad), normalizados por el grado de pleiotropía génica. Esto eliminó el sesgo topológico de la red y permitió separar de manera no supervisada los clústeres de genes vinculados al estrés oxidativo y la hipoxia (`MFP2`, `GSTF6`, `ADH1`).
