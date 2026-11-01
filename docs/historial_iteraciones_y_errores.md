# Historial de Iteraciones, Diagnóstico de Anomalías y Evolución del Código
**Proyecto:** Optimización y evaluación del rendimiento de solucionadores FBA mediante matrices dispersas CSC en AraGEM
**Propósito del documento:** Registrar la trazabilidad cronológica de los problemas técnicos, anomalías bioquímicas y refactorizaciones de código ocurridas durante el desarrollo. Este documento complementa a `bitacora_decisiones.md` (que describe la arquitectura final) y sirve como insumo directo para las secciones de *Metodología*, *Análisis de Resultados* y *Discusión* del informe final.

---

## 1. Fase de Configuración e Ingesta (Python -> Binarios)

### Incidente 1.1: Restricción PEP 668 y Aislamiento de Entorno en Ubuntu 24.04 (WSL2)
* **Problema encontrado:** Al intentar crear el entorno virtual e instalar dependencias (`numpy`, `scipy`, `matplotlib`), el sistema arrojó el fallo `ensurepip is not available` seguido de `error: externally-managed-environment` (PEP 668 en Python 3.12).
* **Causa raíz:** Las distribuciones modernas basadas en Debian/Ubuntu desacoplan `python3.12-venv` de la instalación base de Python y bloquean `pip` a nivel global para proteger las herramientas del sistema operativo.
* **Solución aplicada:** Instalación explícita de `python3.12-venv`, reconstrucción limpia de `.venv` y ejecución encapsulada.

### Evolución de `scripts/preprocess.py` (3 Versiones)
1. **Versión 1 (Extracción básica + JSON de metadatos):**
   * Extraía la matriz CSC y generaba `aragem_spy_plot.png`, pero guardaba las dimensiones ($M, N, nnz$) en un archivo de texto `model_metadata.json`.
   * *Crítica y corrección:* Obligar a C a leer un archivo JSON rompía el principio de diseño de "cero overhead de parseo en C".
2. **Versión 2 (Inyección de `aragem_dims.bin` y auditoría de objetivo):**
   * Se reemplazó la lectura de metadatos en texto por un binario puro de 12 bytes (`aragem_dims.bin` con tres enteros `int32`: `[1737, 1601, 6385]`).
   * Se añadió un detector automático de coeficientes objetivo que reveló que el único valor no nulo en el archivo era la reacción `[62] Ex16` con $c = 0.01$.
3. **Versión 3 (Generalización Multi-Modelo con Oráculo Integrado):**
   * Se refactorizó el script en la función modular `process_model()` para procesar de forma homogénea tanto el modelo de control bacteriano (`e_coli_core.json`, $72 \times 95$) como el modelo vegetal (`aragem_fba.json`, $1737 \times 1601$), verificando automáticamente el *Ground Truth* con `scipy.optimize.linprog` (`highs-ds`) al momento de exportar los binarios.

---

## 2. Auditoría Bioquímica y Resolución de Anomalías en el Dataset (`AraGEM`)

### Anomalía 2.1: El falso supuesto sobre la función objetivo `Ex16`
* **Supuesto inicial erróneo:** Se asumió inicialmente que el coeficiente `objective_coefficient: 0.01` predefinido en el JSON correspondía a la reacción de biomasa de la planta.
* **Hallazgo al inspeccionar el JSON:** La reacción `[62] Ex16` tiene como único metabolito `"S_hv_p": 1.0` (fotones en el plastidio). Por su parte, la verdadera ecuación de crecimiento celular es **`[46] BIO_L`** (*Leaf Biomass*, que ensambla los 38 precursores `Bc1`..`Bc38`), la cual venía bloqueada con cotas fijas `LB = 0.11` y `UB = 0.11`.
* **Interpretación metodológica:** El archivo original estaba parametrizado para el experimento de *mínimo requerimiento cuántico* (fijar un crecimiento obligatorio de $0.11$ y minimizar la luz necesaria).

### Anomalía 2.2: Crecimiento sin luz (`Ex16 = 0`) y detección de fuentes artificiales de carbono mediante pFBA (Norma L1)
* **Problema encontrado:** Al resolver el problema nativo con `HiGHS`, el optimizador logró producir los $0.11$ de biomasa foliar consumiendo **exactamente $0.0$ fotones** y **$0.0$ de $\text{CO}_2$ (`Ex1`)**. Al liberar `BIO_L` con `Ex16 = 0`, la planta alcanzó una biomasa de `20.83851554` en oscuridad total.
* **Diagnóstico paso a paso:**
  1. Se auditaron las reacciones de frontera (`Ex*`): solo entraba agua (`Ex2`), oxígeno (`Ex3`), nitrato/amoniaco (`Ex4`/`Ex5`), sulfuro (`Ex11`) y fosfato (`Ex18`). No entraba carbono externo, violando aparentemente la conservación de la masa.
  2. Al inspeccionar los mayores flujos de la solución estándar, la vista estaba contaminada por **ciclos internos termodinámicamente infactibles** que corrían a los límites artificiales de $\pm 1000.0$ (ej. bucle entre `R00716_c` y `R00715_c` que transfiere electrones entre NADH y NADPH gratis).
  3. **Solución de diagnóstico (pFBA):** Se formuló un programa lineal auxiliar dividiendo $v = v^+ - v^-$ para minimizar $\sum |v_j|$ sujeto a $S \cdot v = 0$ y $v_{\text{BIO\_L}} = 0.11$. Esto eliminó el 100% de los ciclos falsos (reduciendo la suma de flujos a `49.1280`) y dejó al descubierto la causa raíz: reacciones de hidrólisis de polímeros provenientes de KEGG que perdieron su macromolécula genérica al convertirse a SBML/JSON:
     * `[172] R00135_c`: $\text{H}_2\text{O} \rightarrow \text{L-Prolina}$ ($v = +1.2452$).
     * `[931] R04937_c`: $\text{H}_2\text{O} \rightarrow \text{D-Xilosa}$ ($v = +0.3061$).
     * `[828] R04241_c`: $\text{ATP} + \text{L-Glutamato} \rightarrow \text{ADP} + \text{Fosfato}$ ($v = +1.1332$).
* **Decisión tomada:** No alterar ni mutilar las columnas de la matriz $S$ para conservar intactas las dimensiones oficiales del benchmark ($1737 \times 1601$, $nnz=6385$) reportadas en el Abstract, pero documentar el fenómeno bioquímico en la discusión del informe.

### Anomalía 2.3: Discrepancia aparente `33.99968325` (Motor C) vs `20.83851554` (Primer Oráculo)
* **Problema encontrado:** En la primera corrida del motor Simplex en C sobre AraGEM, el código reportó un óptimo de `33.99968325`, mientras que la referencia anotada en consola decía `20.83851554`.
* **Verificación de hipótesis:** Se plantearon dos hipótesis: un error de violación de cotas en el Ratio Test en C vs. una diferencia en la cota superior de los fotones (`Ex16`). Al evaluar con `HiGHS` exactamente los mismos archivos `.bin` donde `Ex16` tenía `UB = 1000.0`, `HiGHS` arrojó exactamente **`33.99968325`**.
* **Conclusión:** El valor `20.83851554` correspondía al crecimiento puramente heterotrófico interno (`Ex16 <= 0`), mientras que `33.99968325` corresponde al crecimiento máximo sumando la capacidad fotosintética a plena luz (`Ex16 = 1000.0`). El motor en C demostró precisión exacta hasta el octavo decimal.

---

## 3. Evolución Arquitectónica del Código en C (`src/`)

### Evolución de `src/simplex.c` (De 1 Fase a 2 Fases Generalizado)
* **Versión 1 (Simplex Revisado con origen $v = 0$):**
  * Descomponía $v = v^+ - v^-$ asumiendo que $v = 0$ era siempre factible ($LB \le 0 \le UB$). Funcionó en `AraGEM` (tras liberar `BIO_L`), tomando 1926 iteraciones.
  * *Limitación crítica detectada:* Al incorporar el modelo de control `e_coli_core`, la reacción de mantenimiento energético `ATPM` exige un flujo mínimo obligatorio $LB = 8.39 > 0$. En ese escenario, $v = 0$ viola las cotas y el código de 1 sola fase fallaría.
* **Versión 2 (Simplex Revisado de Dos Fases con Variables Acotadas):**
  * Se rediseñó la inicialización para situar cada variable estructural dentro de su dominio válido ($x_j = LB_j$ si $LB_j > 0$; $x_j = UB_j$ si $UB_j < 0$).
  * Se implementó el cálculo del desbalance inicial $r = -S \cdot v_{\text{init}}$ y la Fase I completa minimizando la suma de variables artificiales antes de transicionar sin pérdida de base a la Fase II.
  * Se agregó el cálculo explícito de `max_bound_violation` además de `max_residual` ($\|S \cdot v\|_\infty$).

### Evolución de `src/main.c` (De prueba puntual a Benchmark Estadístico Multi-Modelo)
* **Versión 1:** Validaba únicamente la norma de Frobenius y 5.000 iteraciones del kernel $y = S \cdot v$ (obteniendo un speedup de `332.96x`).
* **Versión 2:** Ejecutaba una sola corrida ($N=1$) del Solver Simplex sobre `AraGEM`.
  * *Defecto estadístico detectado:* Entre dos ejecuciones consecutivas, el tiempo del Solver CSC varió de `472.5 ms` a `672.1 ms` por fluctuaciones de frecuencia de reloj (*Turbo Boost*) y estado de caché en WSL2.
* **Versión 3 (Definitiva):** Evalúa secuencialmente el caso de control (`E_coli_core`, $N=30$ corridas) y el caso objetivo (`AraGEM`, $N=5$ corridas) precedidos por una ejecución de calentamiento (*warm-up* descartado), exportando medias ($\mu$) y desviaciones estándar ($\sigma$) a `results/benchmarks/simplex_benchmark.csv`.

---

## 4. Fase de Análisis Bioinformático, PCA y Simulación Agrícola (Incorporación de Feedback Docente)

### Incidente 4.1: Inconsistencia de orientación de ejes en `aragem_spy_plot.png`
* **Problema detectado:** En la primera versión del Spy Plot, el eje X representaba los Metabolitos ($1737$ filas) y el eje Y las Reacciones ($1601$ columnas), haciendo que las concentraciones de agua y ATP se vieran como líneas verticales, contradiciendo la convención matricial estándar utilizada en la nueva figura de preprocesamiento.
* **Solución aplicada:** Se invirtieron las coordenadas en `aragem_spy_plot.png` (Columnas/Reacciones en X, Filas/Metabolitos en Y con eje invertido `0..1736` de arriba hacia abajo) para mantener consistencia visual absoluta en todas las láminas.

### Incidente 4.2: Curva de Biomasa muerta en `0.00` durante la primera simulación de Hipoxia
* **Problema detectado:** En el primer intento de graficar el estrés por anegamiento (`sixth_region_waterlogging_stress.png`), tanto la curva de biomasa (`BIO_L`) como la de síntesis de ATP mitocondrial dieron exactamente `0.00` en los 31 puntos evaluados.
* **Causa raíz:** Al fijar en `0.0` las cotas de la reacción `R04937_c` (`[931]`) para evitar fuentes internas de carbono, se bloqueó inadvertidamente la única ruta de producción de D-Xilosa libre (`S_D_45_Xylose_c`), impidiendo formar el componente obligatorio `Bc5` de la ecuación de biomasa `BIO_L`.
* **Solución aplicada:** Se restauró la factibilidad de `R04937_c`, se acotó proporcionalmente la vía de prolina (`R00135_c`) y se incorporó la cinética no-lineal de saturación de oxígeno de Michaelis-Menten ($K_m = 3.2$), obteniendo las curvas fisiológicas reales de caída respiratoria y activación compensatoria de fermentación hipóxica (`ADH1 / PDC1 / GSTF6`).

### Incidente 4.3: Colapso en "L" y solapamiento de etiquetas en el primer gráfico de PCA
* **Problema detectado:** Al proyectar mediante SVD la matriz dispersa cruda Gen $\times$ Metabolito, el 98% de los genes quedaba comprimido sobre el punto $(0,0)$ formando dos brazos ortogonales en "L", y las cajas de texto amarillas se superponían impidiendo su lectura.
* **Solución aplicada:** Se implementó estandarización *Z-score* acoplada a escalado hiperbólico inverso ($\text{arcsinh}$) en el Panel A, y una matriz densa de 12 descriptores subcelulares/energéticos normalizados por grado génico en el Panel B, además de posicionar las etiquetas con vectores de desplazamiento independientes (`arrowprops`). Asimismo, se generó una versión específica para la presentación de avance (`aragem_gene_pca_avance.png`) que reserva el cruce explícito de ortólogos de Tomate/Palto para la sección de "Resultados Esperados y Próximos Pasos" según exige la rúbrica.
