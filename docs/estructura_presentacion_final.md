# Estructura Final — Presentación de Defensa (10 Minutos)
**Curso:** COM4202-1 | Ciencia e Ingeniería Computacional  
**Proyecto:** Optimización FBA en *AraGEM* — Simplex Revisado CSC y análisis génico de estrés hídrico en tomate  
**Autores:** William Campos y Eduardo Olivos  
**Formato:** 14 Diapositivas (exactamente alineadas con `Optimización FBA en AraGEM_2.pdf`)  
**Duración máxima:** 10:00 minutos estrictos (5:00 por expositor)

---

## Mapa de Cobertura de la Rúbrica Oficial (100 pts)

| Sección de la Rúbrica | Pts | Lámina(s) | Evidencia Clave en Pantalla y Exposición Oral |
| :--- | :---: | :---: | :--- |
| **1. Problema y motivación** | 5 | Lám. 2 | 99,77% ceros en *AraGEM*, ruido topológico en 1.404 genes y relevancia del anegamiento en tomate en la VI Región. |
| **2. Pregunta, hipótesis y objetivos** | 5 | Lám. 2 y 3 | Pregunta verificable, hipótesis (>10x RAM/*Pricing*, error $<10^{-7}$) y 4 objetivos específicos coherentes. |
| **3. Alcance y entregable final** | 5 | Lám. 3 | Qué incluye / qué queda fuera + repositorio GitHub y comandos ejecutables (`make && ./build/solver_fba`, `make memcheck`). |
| **4. Datos o insumos** | 5 | Lám. 4 | Origen y dimensiones (`E_coli_core`, `AraGEM`, 1.404 genes TAIR/Scholar) + preparación y controles (Frobenius, pFBA, 65 bordes). |
| **5. Metodología e implementación** | 25 | Lám. 4, 5 y 6 | *Workflow* de 4 etapas + problemas/soluciones (8 pts), justificación oral de decisiones de diseño (10 pts) y parámetros reproducibles (7 pts). |
| **6. Diseño de la evaluación** | 15 | Lám. 7 | Tabla de 5 métricas vinculadas a objetivos, protocolo sobre mismos `.bin`, control `E_coli_core` e incertidumbre (*warm-up*, $\mu \pm \sigma$). |
| **7. Resultados obtenidos** | 25 | Lám. 8 a 12 | Evidencia de los 4 objetivos: gráfico y tabla del solver C11, PCA dual, barrido de estrés hídrico y tabla de ortólogos en tomate (`HSD2`). |
| **8. Discusión, limitaciones y conclusiones** | 10 | Lám. 13 | Respuesta a pregunta inicial, cumplimiento 4/4 de objetivos (hipótesis aceptada) e impacto práctico de cada limitación en la aplicabilidad. |
| **9. Presentación y defensa individual** | 5 | Todas + Q&A | Claridad, respeto estricto de los 10 minutos, precisión en preguntas y explicación del aporte individual. |

---

## Distribución de Tiempos (10:00 Minutos Exactos)
* **Expositor 1 (0:00 – 5:00 | Láminas 1 a 7):** Portada, Problema/Pregunta/Hipótesis, Objetivos/Alcance/Entregable, Datos/Insumos/Configuración, Flujo de trabajo, Normalización y Diseño de la evaluación.
* **Expositor 2 (5:00 – 10:00 | Láminas 8 a 14):** Resultados Solver Simplex, Tabla computacional consolidada, PCA génico, Estrés hídrico, Ortólogos en tomate, Discusión/Limitaciones/Conclusiones y Cierre.

---

## Guion Diapositiva por Diapositiva

### Lámina 1: Portada (0:00 – 0:15 | 15 s)
* **En pantalla:** Título (*Optimización FBA en AraGEM — Simplex Revisado CSC y análisis génico de estrés hídrico en tomate*) y autores (*William Campos · Eduardo Olivos*).
* **Foco oral:** Saludo breve y transición directa al problema.

---

### Lámina 2: Problema, pregunta e hipótesis (0:15 – 1:00 | 45 s) — *[Secciones 1 y 2]*
* **En pantalla:**
  * *Problema y motivación:* 99,77% de ceros en *AraGEM* (21,22 MB en RAM densa), ruido topológico en 1.404 genes y relevancia agrícola del anegamiento en tomate en la Región de O'Higgins.
  * *Pregunta e hipótesis:* ¿Cuánto acelera CSC sin perder precisión? Hipótesis: reducción $>10\text{x}$ en RAM y *Pricing*, error $<10^{-7}$ frente a HiGHS y proyección a ortólogos de hipoxia en tomate.
* **Foco oral:** Destacar explícitamente **a quién afecta** (productores agrícolas de la VI Región ante anegamiento y el costo computacional de correr barridos masivos en redes metabólicas).

---

### Lámina 3: Objetivos, alcance y entregable (1:00 – 1:45 | 45 s) — *[Secciones 2 y 3]*
* **En pantalla:**
  * *4 Objetivos específicos:* (1) Implementar Simplex 2 Fases Densa vs. CSC en C11; (2) Validar exactitud contra HiGHS y RAM con Valgrind; (3) Normalizar y aplicar PCA en 1.404 genes; (4) Simular hipoxia y cruzar ortólogos en tomate.
  * *Alcance y entregable:* Incluye $S$ en CSC, PCA, hipoxia y tomate; fuera $B^{-1}$ dispersa, palto y ensayos *in vivo*. Producto: repositorio GitHub (C11, Python y CSV) ejecutable vía `make && ./build/solver_fba` y `make memcheck`.
* **Foco oral:** Recalcar que el repositorio permite verificar y reproducir todo el pipeline desde consola en dos comandos. *(Corregir typo `AICANCE` -> `ALCANCE` en el PPTX).*

---

### Lámina 4: Datos, insumos y configuración (1:45 – 2:30 | 45 s) — *[Secciones 4 y 5]*
* **En pantalla:** Tabla de insumos:
  * `E_coli_core` (control): JSON $72 \times 95$ (360 nnz) $\rightarrow$ binarios `.bin` + Norma de Frobenius.
  * `AraGEM` (objetivo): JSON $1.737 \times 1.601$ (6.385 nnz) $\rightarrow$ auditoría pFBA (KEGG) + filtrado de 65 bordes.
  * Genes y ortólogos: 1.404 genes (TAIR y Google Scholar) $\rightarrow$ homología exclusiva en *Solanum lycopersicum*.
* **Foco oral obligatorio (cubre 7 pts de parámetros reproducibles en Sección 5):** Explicitar las configuraciones clave que aseguran reproducibilidad: compilación `gcc -O3 -std=c11`, arreglos binarios compartidos `.bin`, cotas liberadas (`BIO_L` libre y `Ex16` en $[0, 1000]$), tolerancia Simplex $10^{-9}$ y parámetros cinéticos de hipoxia ($V_{\max}=120$, $K_m=3{,}2$, 35 niveles de $\text{O}_2$).

---

### Lámina 5: Flujo de trabajo del proyecto (2:30 – 3:30 | 60 s) — *[Sección 5]*
* **En pantalla:** Diagrama de 4 etapas (Ingesta y CSC $\rightarrow$ Motor FBA $\rightarrow$ PCA y Estrés Hídrico $\rightarrow$ Ortólogos en Tomate $\rightarrow$ Resultados Finales) con fila inferior de Problemas y Soluciones.
* **Foco oral obligatorio (cubre 10 pts de justificación de decisiones en Sección 5):** Recorrer cada bloque justificando **por qué** se eligió esa solución ante el problema real:
  1. Python serializa a `.bin` para evitar sobrecarga de parseo y desacoplar C11; al detectar crecimiento sin luz por artefactos de KEGG se auditó con pFBA.
  2. C11 para controlar caché y memoria sin *overhead*; Simplex de Dos Fases porque $v=0$ es infactible en *E. coli* (`ATPM = 8.39`); medición separada por *fill-in* de $B^{-1}$.
  3. 12 variables biológicas por gen porque la esparcidad de 99,8% colapsaba el PCA estándar.
  4. Enfoque exclusivo en tomate porque el palto no tiene anotación de homología en TAIR.

---

### Lámina 6: Normalización de AraGEM (3:30 – 4:15 | 45 s) — *[Secciones 4 y 5]*
* **En pantalla:** 3 pasos secuenciales: (1) Filtrado + $\log_{10}$ (65 bordes y *hubs*; `H2O_c` en 457 rxns, 28,5%); (2) *Z-score* + `arcsinh` (SVD estandarizado; `arcsinh` visual); (3) Grado génico ($1/\text{deg}$) sobre 12 variables por compartimento.
* **Foco oral:** Dejar cristalino que **`arcsinh` no altera el PCA** (se aplica después de la SVD solo para abrir la vista del Panel A), mientras que dividir por $1/\text{deg}$ elimina el sesgo de pleiotropía y revela el perfil subcelular en el Panel B.

---

### Lámina 7: Diseño de la Evaluación (4:15 – 5:00 | 45 s) — *[Sección 6]*
* **En pantalla:** Subtítulo (*Warm-up inicial · E. coli N=30 y AraGEM N=5 sobre las mismas instancias binarias*) + tabla de 5 dimensiones (Integridad CSC, Exactitud FBA, Seguridad RAM, Rendimiento, Novedad génica).
* **Foco oral obligatorio (cubre controles y casos límite de Sección 6):**
  * Vincular cada fila con los 4 objetivos específicos.
  * Explicar los controles experimentales: `E_coli_core` como caso de control, *warm-up* previo y $\mu \pm \sigma$ para controlar varianza de caché/CPU (incertidumbre), y casos límite de oscuridad (`Ex16=0`) y anoxia severa ($<3\text{ mmol O}_2$).

---

### Lámina 8: Resultados: Solver Simplex (5:00 – 5:50 | 50 s) — *[Sección 7]*
* **En pantalla:** Gráfico dual (`simplex_solver_benchmark.png`) con *Pricing* ($\pi^T S$) a la izquierda y Tiempo Total a la derecha (escala logarítmica, media $\pm$ DE).
* **Foco oral:** Mostrar que mientras *E. coli* (88 iter) acelera de forma moderada, al escalar a *AraGEM* (1.926 iter) el *Pricing* se desploma de $7.008{,}97\text{ ms}$ a $17{,}65\text{ ms}$ (**397,2x**) y el tiempo total de $11.710{,}22\text{ ms}$ a $473{,}07\text{ ms}$ (**24,75x**).

---

### Lámina 9: Resultados computacionales (5:50 – 6:30 | 40 s) — *[Sección 7]*
* **En pantalla:** Tabla consolidada de las 6 pruebas (Memoria RAM: 268,0x; Frobenius: diff $1{,}42 \times 10^{-14}$; *E. coli* $N=30$; Valgrind: 105/105 bloques, 0 fugas; *Pricing AraGEM*: 397,2x, error $4{,}58 \times 10^{-9}$; Total *AraGEM*: 24,75x).
* **Foco oral (cuantificar y explicar fallas/diferencias):** Explicar con claridad el contraste **397,2x vs. 24,75x**: CSC resuelve el cuello de botella de $S$ (cabe en caché L2 con 81,08 KB), pero la inversa de la base $B^{-1}$ ($1.737 \times 1.737$) sufre *fill-in* denso ($\sim 24{,}14\text{ MB}$), acotando el *speedup* total por Ley de Amdahl.

---

### Lámina 10: Resultados: PCA génico (6:30 – 7:30 | 60 s) — *[Sección 7]*
* **En pantalla:** Gráfico dual (`aragem_gene_pca_analysis.png`) + métricas destacadas: **31,4%** varianza Panel B (vs. 4,6%) y **0,791** vecino novel `HSD2` (12D).
* **Foco oral:**
  * Panel A (4,6%) aísla los super-genes (`MFP2` con 23 rxns, `GSTF6` con 20 rxns), pero comprime el núcleo.
  * Panel B (31,4%) despliega los 1.404 genes y valida los 4 controles positivos.
  * **Validación no trivial (clave decirlo oralmente):** `AT4G17260` (*L-lactato deshidrogenasa*, `Dist_12D = 0,711`) apareció junto a `ADH1` sin compartir reacciones, probando que el espacio agrupa rutas anaeróbicas hermanas.
  * Descartando parálogos (`Dist = 0,000`), el vecino directo de `ADH1` en 12D es **`AT3G47350` (*HSD2*, `Dist_12D = 0,791`)**.

---

### Lámina 11: Resultados: Simulación de estrés hídrico (7:30 – 8:15 | 45 s) — *[Sección 7]*
* **En pantalla:** Gráfico dual (`sixth_region_waterlogging_stress.png`) de biomasa `BIO_L` y reprogramación metabólica bajo 35 niveles de $\text{O}_2$.
* **Foco oral:** Explicar la caída no lineal de biomasa bajo hipoxia severa ($<3\text{ mmol O}_2$) acoplada a Michaelis-Menten: al colapsar la producción mitocondrial de ATP aeróbico, la red dispara el flujo compensatorio de emergencia hipóxica (`ADH1 / PDC1 / GSTF6`). Mencionar que aquí sí se acotaron las fuentes espurias de carbono de KEGG detectadas con pFBA.

---

### Lámina 12: Ortólogos en tomate (8:15 – 9:00 | 45 s) — *[Sección 7]*
* **En pantalla:** Tabla de 5 filas (4 controles positivos: `MFP2`, `GSTF6`, `ADH1`, `PDC1` con sus IDs `Solyc` + candidato novel `AT3G47350` / `HSD2` $\rightarrow$ `Solyc07g052270.3`, sin GO biológico específico y 0 artículos del locus en anegamiento).
* **Foco oral:**
  * Mencionar el rigor de curación: se descartó `AT5G57850` (*ADCL*, vecino más cercano de `PDC1`) al auditar TAIR por carecer de ortólogo en tomate y localizarse en cloroplasto.
  * Precisar el alcance de la novedad: la familia HSD tiene antecedentes en otros cultivos, pero el locus específico `Solyc07g052270.3` no ha sido caracterizado bajo anegamiento en tomate.

---

### Lámina 13: Discusión, limitaciones y conclusiones (9:00 – 9:50 | 50 s) — *[Sección 8]*
* **En pantalla:** Pregunta inicial (*¿Cuánto acelera CSC sin perder precisión?*), bloque de cumplimiento de objetivos **4/4 — Hipótesis aceptada** y 3 limitaciones con impacto en aplicabilidad:
  * Inversa densa $B^{-1}$ $\rightarrow$ restringe escalar el solver a redes mayores.
  * Equilibrio dFBA estático $\rightarrow$ limita la simulación a tendencias de estrés.
  * Evidencia *in silico* $\rightarrow$ aplicable para priorizar ensayos experimentales.
* **Foco oral:** Responder frontalmente la pregunta inicial con las cifras finales, confirmar el cumplimiento 4/4 de los objetivos y explicar en una frase cómo cada limitación acota el uso práctico de las conclusiones. *(Corregir typo `31,45` -> `31,4%` en el PPTX).*

---

### Lámina 14: Cierre (9:50 – 10:00 | 10 s)
* **En pantalla:** Idéntica a la portada para marcar formalmente el cierre.
* **Foco oral:** Agradecer y abrir espacio para preguntas.

---

## Preparación Rápida para Defensa Individual (Sección 9 — 5 pts)
* Tener claro qué bloque construyó cada integrante (motor C11 / *benchmark* y Valgrind vs. pipeline Python / PCA / dFBA / auditoría TAIR y Google Scholar) para responder sin dudar sobre el aporte individual.
* Si preguntan por el `5.6x` del gráfico de *E. coli* frente al cociente `0.51 / 0.081 = 6,3x`, aclarar que el valor exacto en $N=30$ es `6,27x` y que `5.6x` quedó como texto estático de una corrida anterior en el título del gráfico.
