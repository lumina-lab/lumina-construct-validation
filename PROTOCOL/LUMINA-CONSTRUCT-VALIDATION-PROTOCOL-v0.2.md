# LUMINA v2.2.1b — Protocolo de Validación de Constructo

**Tipo de estudio:** validación de constructo basada en simulación (recuperación de parámetros + MTMM + surrogate + ROC + scores de la capa de calibración).
**Motor bajo prueba (congelado):** LUMINA v2.2.1b · agregado `5722c01605282ea32834bf5055aa25cb74fea29680da26b61b60e7456c10cbcf`.
**Versión del protocolo:** v0.2.

> **Cambios v0.1 → v0.2:** (1) se inserta V-XI en el orden de ejecución (estaba en el registro pero no en la secuencia). (2) Se añade la **familia C — capa de calibración** (§0 y §3): validación de constructo de los scores derivados que LUMINA calcula sobre los 4 primitivos (estabilidad de Φ, SCT). (3) Criterios de V-R refinados ya incorporados (C1a trueness vs r_truephase; piso K=0).

> **Regla rectora.** Cada prueba declara, antes de correr: su **ground truth** (verdad por construcción), su **baseline** (referencia de comparación), su **salida estadística**, su **criterio de aprobación pre-registrado** y su **límite** (qué no autoriza a afirmar). El motor está congelado: un resultado adverso es un **hallazgo (→ F2)**, no un parche.

---

## 0. Alcance

Este protocolo establece **validez de constructo**: que cada métrica responde al concepto que le da nombre, y que el conjunto detecta transiciones críticas sintéticas con desempeño cuantificable. Es un nivel distinto, y posterior, a la **verificación** del cómputo (banco de oráculos, ya ejecutada) y anterior a la **validación científica/clínica** sobre datos reales, que queda fuera de este frente. Toda la evidencia es sintética, de respuesta conocida por construcción; nada aquí sustenta afirmación alguna sobre sistemas o personas reales.

**Dos capas dentro del alcance.** (a) *Capa de métricas* — los 4 primitivos r, ν, ξ/φ, τ_m (familias V-* y J-*, y MET). (b) *Capa de calibración* — los **scores derivados** que el motor calcula sobre esos primitivos para decidir si un dominio es apto y producir su modelo calibrado (CRD): la **estabilidad de Φ** y el **SCT (Score de Compatibilidad Técnica)**. La familia **C-*** valida que esos scores miden lo que dicen, con verdad conocida por construcción (identidad estable vs. derivante; dominios compatibles vs. incompatibles). Queda **fuera** de este protocolo la *integración* extremo-a-extremo del pipeline DOC (generación del CRD completo), que es un nivel de prueba distinto (integración/operación), señalado como extensión futura.

---

## 1. Disciplina del protocolo

| Práctica | Implementación |
|---|---|
| Gestión de configuración | Freeze SHA-256 del motor, recomputado y registrado en cada corrida (§2). |
| Trazabilidad requisito↔prueba | Matriz constructo → función/spec → ID de prueba (§4). |
| Pre-registro | Criterios de aprobación numéricos fijados en este documento antes de generar resultados; versionado en git. |
| No-conformidades | Bitácora `FINDINGS.md`; todo resultado adverso se registra y se rutea a F2 sin tocar el motor (§6). |
| Reproducibilidad | Semillas registradas, entorno fijado, `manifest.json` por corrida; reejecución idéntica (§7). |

Cualquier ajuste de diseño posterior a observar datos se registra como evento de control de cambios (§6), para distinguir lo pre-registrado de lo ajustado a posteriori.

---

## 2. Configuración e integridad

Comando canónico del agregado:
```
find ./lumina -name "*.py" -not -path "*__pycache__*" | sort | xargs sha256sum | sha256sum
```

| Ítem | Valor |
|---|---|
| Agregado esperado | `5722c01605282ea32834bf5055aa25cb74fea29680da26b61b60e7456c10cbcf` |
| Agregado recomputado | idéntico → **MATCH** (27/27 archivos; `tools/verify_design_freeze.sh` → OK) |

Toda corrida recomputa y registra este hash en su `manifest.json`. Si difiere, los baselines dejan de aplicar y la corrida se invalida.

---

## 3. Registro de pruebas

### 3.1 Nomenclatura

Las pruebas se nombran por familia y por la métrica o método que atacan:

| ID | Significado | Familia |
|---|---|---|
| **V-R** | **V**alidación de la métrica **r** (cohesión / sincronización) | recuperación por métrica |
| **V-NU** | **V**alidación de la métrica **ν** (vitalidad / dirección de complejidad) | recuperación por métrica |
| **V-XI** | **V**alidación de la métrica **ξ** (identidad / modo dominante) | recuperación por métrica |
| **V-TAU** | **V**alidación de la métrica **τ_m** (tensión / proximidad a transición) | recuperación por métrica |
| **J-MTMM** | Validación con**j**unta — matriz **m**ulti**t**rasgo-**m**ulti**m**étodo (especificidad de las 4) | conjunta |
| **J-ROC** | Validación con**j**unta — curva **ROC** (detección de transición del instrumento completo) | conjunta |
| **J-SURROGATE** | Validación con**j**unta — nulo por datos **surrogate** (control de falsos positivos) | conjunta |
| **MET** | Caracterización **met**rológica transversal (hoja de especificaciones) | transversal |
| **C-PHI-STAB** | **C**alibración — estabilidad de identidad (**phi**-**stab**ility) | capa de calibración |
| **C-SCT** | **C**alibración — **S**core de **C**ompatibilidad **T**écnica (compuesto + 4 componentes) | capa de calibración |

La «V» marca pruebas que recuperan una métrica contra su verdad por construcción; la «J», pruebas que ejercitan varias métricas juntas; la «C», pruebas de los scores derivados de la capa de calibración.

### 3.2 Orden de ejecución

**Capa de métricas:** V-R → V-NU → V-XI → V-TAU → J-MTMM → J-ROC → J-SURROGATE → MET. V-TAU precede a J-ROC porque su descomposición por componente condiciona la interpretación del ROC de la tensión.

**Capa de calibración (posterior, reúsa generadores de la capa de métricas):** C-PHI-STAB → C-SCT.

### 3.3 Convención de criterios y robustez

Cada prueba reporta primero sus **curvas y distribuciones completas con IC**; el criterio de aprobación es una compuerta secundaria sobre esas distribuciones, nunca un único número aislado. Los brazos nulos y las tasas de falsos positivos se estiman con **M ≥ 2000** réplicas (para acotar una tasa del 5 % con IC estrecho); los brazos de sesgo/recuperación, con **M = 500** (suficiente para media ± IC). Todo umbral se justifica junto a su celda, de modo que una extensión futura pueda re-umbralizar sobre los datos crudos sin re-correr.

Notación: M = réplicas Monte Carlo con semillas registradas; IC = intervalo de confianza al 95 %.

---

### V-R — r (cohesión / sincronización)

**Descripción de la prueba.** Se generan sistemas de osciladores con acoplamiento K conocido, desde casi incoherentes hasta casi sincronizados. La teoría de campo medio fija cuánta sincronía debe existir para cada K; se contrasta la r de LUMINA contra esa verdad, midiendo sesgo, linealidad, límite de detección y dependencia con el tamaño N.

- **Ground truth:** Kuramoto de N osciladores, frecuencias lorentzianas (HWHM γ), acoplamiento K. `r* = √(1 − Kc/K)` para K>Kc=2γ; piso `1/√N` debajo. Malla `K/Kc ∈ [0.5, 10]` (30 pasos), `N ∈ {50,100,300,1000}`, M=500/celda.
- **Baselines:** (a) `r*` analítico; (b) parámetro de orden por rutina numpy independiente sobre las *mismas* fases de Hilbert (oráculo diferencial: separa el error de extracción-Hilbert del error de orden); (c) piso `1/√N`. Se reportan dos comparaciones: r_LUMINA vs r\* (extremo-a-extremo) y r_LUMINA vs r sobre las fases verdaderas del integrador (aísla el sesgo de Hilbert).
- **Salida estadística:** trueness `|r_LUMINA − r_truephase|` y brecha `r_truephase − r*` (absoluta y relativa); RMSE/NRMSE; monotonía (Kendall τ); LOD = mínimo K donde r se separa del piso a z>3; ajuste del piso finito-N en K=0 (Rayleigh `0.886/√N`) `∝ N^(−β)`.
- **Criterio pre-registrado (PASA si):**
  - **C1a (trueness del instrumento):** `|r_LUMINA − r_truephase| < 0.02` promediado sobre `K ≥ 1.5·Kc`, todo N. Es la prueba real de que el instrumento mide r: recupera el orden verdadero del sistema que se le da. *(La brecha contra r* idealizado se trata en C1b, no se le exige a LUMINA.)*
  - **C1b (caracterización del generador, sin compuerta):** se reporta `r_truephase − r*` por N y K. Es física del generador (finito-N + truncación de la lorentziana), no error de LUMINA; debe encogerse al crecer N.
  - **C2 (monotonía):** Kendall τ > 0.95 en K (r\* es estrictamente creciente sobre Kc; un r fiel debe ser casi perfectamente monótono salvo ruido finito-N).
  - **C3 (límite de detección):** `LOD/Kc ∈ [1.0, 1.5]` (la detección debe activarse justo por encima del acoplamiento crítico real).
  - **C4 (escala finito-N):** ajuste del piso EXACTO en K=0 (osciladores desacoplados → piso de Rayleigh `0.886/√N`) vs N → `β ∈ [0.4, 0.6]` (escala como 1/√N).
- **Límite:** no cubre frecuencias no-lorentzianas (otra Kc), topología no-completa ni K(t) no-estacionario. *Extensión derivable:* repetir con distribuciones gaussiana/uniforme (recalculando Kc) y con redes no completas.

---

### V-NU — ν (vitalidad / dirección de complejidad)

**Descripción de la prueba.** Se fabrican señales cuya complejidad sube o baja de forma controlada y conocida (de regular a caótica). La verdad es la dirección de esa tendencia. Se mide si el signo de ν acierta, si concuerda con una medida estándar de complejidad (entropía multiescala), si no inventa tendencia bajo estacionariedad, y con qué frecuencia se invierte el signo cuando la complejidad no es monótona —un límite explícitamente declarado abierto—. Por construcción del motor, solo el **signo** de ν es invariante de cadencia; su magnitud depende del muestreo.

- **Ground truth:** tendencia de complejidad impuesta. Mapa logístico con `a` rampado regular(3.2)→caótico(3.9) [ν>0], su inverso [ν<0], `a` constante [nulo], y un brazo no-monótono (`a` sube y baja).
- **Baselines:** (a) pendiente OLS de la serie de SampEn impuesta; (b) tendencia de MSE (Costa–Goldberger–Peng) como segundo método convergente; (c) brazo estacionario como nulo.
- **Salida estadística:** %acierto-de-signo con IC de Wilson (× SNR); Spearman ρ(ν, tendencia-MSE); distribución nula de ν y tasa de falsa tendencia (M≥2000); fracción de inversión de signo en el brazo no-monótono.
- **Criterio pre-registrado (PASA si):**
  - Acierto de signo ≥ 95 % en régimen monótono y SNR alto (el signo es la cantidad robusta; 95 % es una compuerta exigente con IC de Wilson que no toca 50 %).
  - ρ(ν, tendencia-MSE) ≥ 0.7 (correlación fuerte con un segundo método del mismo constructo).
  - Falsa tendencia ≤ 5 % bajo estacionariedad (igual al α nominal).
  - El brazo no-monótono se reporta como caracterización del límite, sin pass/fail.
- **Límite:** no cubre estructura multiescala fina; no asume equivalencia con mvSampEn. *Extensión derivable:* sustituir SampEn de una escala por la curva MSE completa y repetir.

---

### V-XI — ξ / φ (identidad / modo dominante)

**Descripción de la prueba.** Se planta en los datos una dirección dominante conocida y se contamina con ruido. Se mide si LUMINA recupera esa dirección, con qué error angular, y a partir de qué ruido o de qué cercanía entre modos la identidad deja de ser un constructo medible. Como ξ es la similitud coseno reescalada a [0,1], el ángulo de recuperación se calcula como `∠ = arccos(2ξ − 1)`.

- **Ground truth:** eje unitario plantado `w`; estructura `X = w·sᵀ + ruido`, barriendo SNR y separación espectral (gap σ₁−σ₂). M=500/celda.
- **Baselines:** (a) `w` verdadero; (b) cota de Wedin `sin∠ ≤ ‖E‖/gap`; (c) PCA de referencia (numpy/sklearn) como segundo método.
- **Salida estadística:** distribución de `∠(φ,w)` vs SNR y vs gap; fracción bajo la cota de Wedin; curva de degradación al cerrarse el gap.
- **Criterio pre-registrado (PASA si):**
  - Ángulo mediano < 10° a SNR alto y gap amplio (recuperación de eje fiel).
  - > 90 % de las réplicas bajo la cota de Wedin donde la cota aplica (el comportamiento respeta la teoría de perturbación de subespacios).
  - Identificación explícita del régimen multi-rango (gap→0) donde ξ deja de ser un constructo válido.
- **Límite:** no cubre identidad bajo cambios de dimensionalidad ni robustez a outliers extremos.

---

### V-TAU — τ_m (tensión / proximidad a transición)

**Descripción de la prueba.** Se conduce lentamente un sistema hacia una bifurcación conocida. La teoría predice que, al acercarse, aumentan la varianza y la autocorrelación (*critical slowing down*). τ_m es un compuesto de cuatro componentes (volatilidad de r, proximidad a fronteras, presión energética, pérdida de coherencia); por ello la prueba no solo verifica si τ_m sube al acercarse, sino que lo **descompone por componente** para identificar cuánto de la señal proviene de la volatilidad —el único componente de tipo *critical slowing down*— frente a los demás.

- **Ground truth:** sistema conducido hacia una bifurcación silla-nodo con distancia-al-punto-crítico conocida; brazo control lejos de toda bifurcación (nulo). M=500/condición; brazo nulo M≥2000.
- **Baselines:** (a) distancia real al punto crítico; (b) varianza y AR1 de la variable de estado (EWS clásico) como convergente; (c) sistema lejos de la bifurcación como nulo.
- **Salida estadística:** correlación τ_m vs distancia; correlación τ_m vs {varianza, AR1}; **correlación por componente** (C1…C4 vs EWS clásico); monotonía de τ_m; tasa de falsa tensión en el nulo. *Hipótesis registrada (H-VC-τ): C1 correlaciona de forma moderada con la varianza y débil con AR1; C2–C4 no correlacionan con ninguna.*
- **Criterio pre-registrado (PASA si):**
  - τ_m monótono creciente al acercarse: Kendall τ > 0.8 en sistemas con CSD (umbral más holgado que V-R porque τ_m es un compuesto más ruidoso; aun así exige tendencia clara).
  - C1 separable como portador de la señal CSD (correlación C1↔varianza mayor que la de C2–C4 con IC disjuntos).
  - Tasa de falsa tensión en el nulo ≤ 5 %.
  - *Una correlación débil del τ_m agregado con AR1 se reporta como hallazgo H-VC-τ, no como fallo.*
- **Límite:** no distingue tipos de bifurcación entre sí; no cubre transiciones inducidas por ruido sin pérdida de resiliencia. *Extensión derivable:* re-ponderar los componentes (TauMConfig) y medir cómo cambia la correlación con la distancia.

---

### J-MTMM — Matriz de especificidad multitrasgo-multimétodo

**Descripción de la prueba.** Mide si cada métrica responde a su propio constructo y no a los ajenos. Se manipula un solo constructo a la vez (solo la sincronía, luego solo la identidad, etc.) y se registran las cuatro métricas; el resultado es una matriz 4×4 cuya diagonal (respuesta propia) debe ser grande y cuyo exterior (respuesta cruzada) debe ser pequeño. Mide empíricamente la ortogonalidad ν⊥r, que el motor adopta como decisión de diseño (media de SampEn por canal), en lugar de asumirla (H-MTMM-1).

- **Diseño:** factorial, un constructo a la vez a L niveles, lo demás fijo: (i) rampar K → r; (ii) rotar eje plantado w → φ/ξ; (iii) rampar regular↔caótico → SampEn; (iv) conducir hacia bifurcación → distancia. M réplicas/celda.
- **Ground truth:** matriz 4×4 booleana «debe / no debe moverse» (identidad en la diagonal).
- **Salida estadística:** matriz `S_ij` de efectos = **|ρ de Spearman|** entre el nivel de la manipulación y la métrica (∈[0,1], comparable entre métricas de escalas distintas: r/ξ∈[0,1], ν ilimitada, τ_m∈[0,1.5]), con un **gate de magnitud absoluta** por métrica (el efecto se pone a 0 si el movimiento absoluto de la métrica entre niveles extremos es menor que EPS, para no reportar correlación de rangos espuria sobre métricas casi-constantes); índice de especificidad = media(diagonal)/media(off-diagonal discriminante) con IC bootstrap; se marca todo off-diagonal con |efecto|≥umbral e IC que excluye 0. *(Refinamiento respecto al z-score originalmente esbozado: documentado en FINDINGS.md · CC-004, con motivo, umbrales EPS y consecuencia conocida.)*
- **Criterio pre-registrado (PASA si):**
  - Diagonal estandarizada > 0.5 (cada métrica responde con fuerza a su constructo).
  - Off-diagonales *discriminantes* < 0.2 con IC que incluye 0 (sin respuesta cruzada espuria).
  - Los acoplamientos τ_m←r y τ_m←ξ se reportan aparte por ser estructurales (C1 lee r, C4 lee ξ); el test discriminante real de τ_m es que no responda a complejidad.
  - ν↔r ≈ 0 confirma o refuta H-MTMM-1.
- **Límite:** no cubre la independencia en sistemas reales donde los constructos covarían.

---

### J-ROC — Detección de transición crítica (instrumento completo)

**Descripción de la prueba.** La prueba del instrumento como detector: se conducen muchos sistemas a través de transiciones conocidas y muchos controles que se acercan pero no transicionan. Se mide la capacidad de detección (ROC/AUC), la anticipación (lead time), y si el ensamble multivariado mejora sobre el EWS clásico univariado (varianza/AR1). Los controles pesan tanto como los positivos, porque la literatura muestra que los indicadores de EWS pueden no distinguir transiciones críticas de no-críticas.

- **Diseño:** baterías a través de bifurcaciones conocidas (silla-nodo; Hopf y horca como extensión) + controles que se acercan sin transicionar y transiciones inducidas por ruido sin pérdida de resiliencia. M grande, semillas registradas.
- **Ground truth:** ocurre/no ocurre transición; instante del punto crítico conocido.
- **Salida estadística:** ROC y AUC por métrica y para un score multivariado del ensamble; sensibilidad/especificidad en el umbral de Youden; distribución de lead time; AUC del ensamble vs AUC del EWS clásico (prueba de DeLong).
- **Criterio pre-registrado (PASA si):**
  - AUC del ensamble significativamente > 0.5 (IC inferior > 0.5).
  - Hipótesis fuerte (H-ROC-1): AUC del ensamble ≥ AUC del EWS clásico (DeLong p<0.05) **o** lead time mediano mayor con IC disjunto.
  - Falsa alarma controlada en los controles (especificidad ≥ valor pre-fijado en el umbral de Youden).
  - *Si el ensamble no supera al EWS clásico, se reporta como hallazgo, no como fallo.*
- **Límite:** no cubre transiciones sin critical slowing down ni la generalización a sistemas reales.

---

### J-SURROGATE — Nulo por datos surrogate (control de falsos positivos)

**Descripción de la prueba.** Se generan versiones «barajadas» (surrogate) de las señales que conservan sus propiedades lineales —espectro, autocorrelación, distribución— pero destruyen la estructura de orden superior. Si una métrica sobre la señal real no se distingue del ensamble surrogate, no está midiendo estructura genuina. Da la tasa de falsa alarma de cada métrica.

- **Diseño:** ensambles surrogate IAAFT (Schreiber & Schmitz 1996), ≥199 surrogates por señal → resolución de p-valor a α=0.05 bilateral; ≥1000 señales nulas para estimar la tasa de falsos positivos; señales estructuradas para estimar la potencia.
- **Ground truth:** estructura no-lineal/de fase presente (debe rechazar el nulo) o ausente (no debe).
- **Salida estadística:** por métrica, percentil del valor real en el ensamble y p-valor; tasa de falsos positivos sobre señales nulas; potencia sobre señales estructuradas.
- **Criterio pre-registrado (PASA si):** falsos positivos dentro del IC del α nominal; potencia alta donde hay estructura. Rechazar el nulo sobre ruido lineal es un hallazgo grave.
- **Límite:** IAAFT preserva el espectro; una métrica puramente espectral (p. ej. r) requiere un surrogate distinto, elegido por métrica.

---

### MET — Caracterización metrológica (transversal)

Consolida las pruebas anteriores en una hoja de especificaciones por métrica: trueness (sesgo medio por condición), precisión (SD entre réplicas y entre semillas), linealidad (R² medido vs verdadero), LOD (mínimo cambio distinguible del nulo), rango dinámico (región monótona sin saturar) y resolución. No genera datos nuevos.

---

## Capa de calibración (familia C)

Estas pruebas validan los **scores derivados** que el motor calcula sobre los 4 primitivos para decidir si un dominio es apto (protocolo DOC) y producir su modelo calibrado (CRD). Anclaje en el motor congelado: `compute_sct` y `_compute_phi_stability` en `lumina/doc/validator.py`. El **SCT** ∈ [0,100] suma 4 componentes — estabilidad de Φ (30), predictibilidad de r (25), SNR (25), estacionariedad (20) — y la calibración **aborta si SCT < 40**.

### C-PHI-STAB — Estabilidad de identidad (Φ-stability)

**Descripción de la prueba.** El score de estabilidad de Φ (30 de los 100 puntos del SCT) parte la señal en segmentos, calcula la identidad Φ en cada uno y la compara (coseno) contra el Φ global; promedia. Debe valer ≈1 cuando la dirección dominante se mantiene en el tiempo y caer cuando deriva. Se planta una identidad con estabilidad **conocida** y se verifica que el score la refleja.

- **Ground truth:** señales multicanal con eje dominante de variación conocida. Brazo **estable** (eje fijo w); brazo **deriva(θ)** (el eje rota suave un ángulo total θ ∈ {0°,15°,30°,45°,60°,90°}: `w(f)=cos(θf)·w1+sin(θf)·w2`); brazo **switch** (cambio abrupto a un eje ortogonal a la mitad). Barrido de SNR. Reúsa el generador de eje plantado de V-XI. M réplicas/celda.
- **Baselines:** (a) el ángulo de rotación impuesto θ (inestabilidad verdadera); (b) predicción analítica sin ruido de Φ-stability(θ); (c) reimplementación del score con PCA de numpy por segmento (oráculo diferencial).
- **Salida estadística:** Φ-stability vs θ; distribución del brazo estable; separación estable vs switch; brecha del oráculo; mapeo al aporte de 30 pts y al umbral SCT=40.
- **Criterio pre-registrado (PASA si):**
  - **C1:** Φ-stability ≥ 0.95 en el brazo estable a SNR alto (certifica identidad estable).
  - **C2:** decrece monótona con θ — Kendall τ(θ, Φ-stability) ≤ −0.9.
  - **C3:** estable vs switch(90°) con distribuciones disjuntas (P5 estable > P95 switch).
  - **C4 (oráculo):** |Φ-stability_LUMINA − Φ-stability_numpy| < 1e-6.
  - **C5 (caracterización):** Φ-stability(θ) vs la predicción analítica; θ a partir del cual el aporte de 30 pts arrastraría el SCT bajo 40.
- **Límite:** cubre deriva rotacional y switch abrupto; no cubre cambios de identidad por cambio de rango/dimensionalidad, identidad intermitente, ni estabilidad espuria inducida por ruido. La sensibilidad depende de `n_segments` (default 10).

### C-SCT — Score de Compatibilidad Técnica (esbozo, posterior a C-PHI-STAB)

**Descripción de la prueba.** Validar que el SCT y sus 4 componentes ordenan dominios por compatibilidad técnica y que la compuerta (abortar si SCT<40) dispara donde debe.

- **Ground truth:** dominios sintéticos de compatibilidad conocida. **Compatible** (oscilatorio limpio, banda estrecha, eje estable, r predecible, SNR alto, estacionario) → SCT alto. Cuatro brazos **incompatibles**, cada uno degradando UN componente: identidad inestable (→Φ-stability); r impredecible/ruido blanco (→predictibilidad); SNR bajo; no-estacionario (→estacionariedad).
- **Salida estadística:** SCT y cada componente por dominio; especificidad (cada componente responde a su propia degradación: mini-MTMM de la capa de calibración); tasa de aborto correcto vs falso aborto en el umbral 40.
- **Criterio pre-registrado (PASA si):** SCT(compatible) ≥ 40 y ≫ cada incompatible; cada componente responde específicamente a su degradación; la compuerta aborta los incompatibles y no el compatible.
- **Límite:** no valida la generación del CRD ni la integración completa del pipeline DOC (extensión futura).

---

## 4. Matriz de trazabilidad

| Constructo | Métrica | Función / spec | Pruebas |
|---|---|---|---|
| Sincronización | r | `compute_icr` · MTS-CORE §2.3 | V-R, J-MTMM(i), J-ROC |
| Identidad | ξ/φ | `compute_phi`/`compute_xi` · §2.4/§4.1 | V-XI, J-MTMM(ii), J-ROC |
| Dirección de complejidad | ν | `compute_nu` + `…multichannel` · §3.3/§4.3 | V-NU, J-MTMM(iii), J-ROC |
| Proximidad a transición | τ_m | `compute_tau_membrane` · §4.4 | V-TAU, J-MTMM(iv), J-ROC |
| Especificidad conjunta | las 4 | — | J-MTMM, J-SURROGATE |
| Detección (instrumento) | ensamble | engine | J-ROC |
| Specs metrológicas | las 4 | — | MET |
| Estabilidad de identidad | Φ-stability | `_compute_phi_stability` · `doc/validator.py` | C-PHI-STAB |
| Compatibilidad técnica | SCT (4 comp.) | `compute_sct` · `doc/validator.py` | C-SCT |

Hipótesis nombradas: **H-MTMM-1** (ν⊥r, a medir), **H-VC-τ** (τ_m agregado correlaciona débil con AR1; C1 porta la señal CSD), **H-ROC-1** (el ensamble ≥ EWS clásico en AUC o lead time).

---

## 5. Estándar de evidencia y figuras

Toda figura: formato vectorial PDF + PNG a ≥200 DPI; fuente de ejes ≥11 pt, títulos ≥13 pt; todo eje rotulado con unidades; paleta colorblind-safe (Okabe–Ito); bandas de IC visibles; pie de figura autocontenido (qué muestra, N, M, semilla base, criterio); título con ID de prueba y ground truth. Toda tabla reporta IC. Cada figura referencia el `manifest.json` que la generó.

---

## 6. No-conformidades y control de cambios

Todo resultado adverso o inesperado se registra en `FINDINGS.md` (ID, prueba, evidencia, severidad, implicación) y se rutea a F2; el motor no se modifica. Todo cambio de diseño posterior a observar datos se registra con fecha, motivo y diff. Si el freeze hash cambia, los baselines afectados se invalidan y las pruebas se re-corren. El protocolo se versiona en git.

---

## 7. Reproducibilidad y estructura de archivos

```
lumina-framework-v2.2.1b/
└── construct-validation/
    ├── PROTOCOL/  LUMINA-CONSTRUCT-VALIDATION-PROTOCOL-v0.2.md
    ├── FINDINGS.md
    ├── README.md
    ├── env/ requirements-validation.txt
    ├── lib/ generators.py · reference.py · harness.py · stats.py
    ├── tests/ v_r/ v_nu/ v_xi/ v_tau/ j_mtmm/ j_roc/ j_surrogate/ c_phi_stab/ c_sct/
    │         (cada una: generate.py · run.py · analyze.py)
    ├── results/ run_<timestamp>/ manifest.json · report.md · figures/ · raw/
    └── EVIDENCE/
```

`manifest.json` por corrida registra entorno (versiones), freeze hash recomputado, semillas, y por prueba `{ground_truth, baseline, estadísticos, IC, p-valores, AUC, veredicto}`.

---

## 8. Referencias

**Sincronización (r)**
- Kuramoto, Y. (1975). *Self-entrainment of a population of coupled non-linear oscillators.* En H. Araki (Ed.), *International Symposium on Mathematical Problems in Theoretical Physics*, Lecture Notes in Physics 39, 420–422. Springer.
- Acebrón, J. A., Bonilla, L. L., Pérez Vicente, C. J., Ritort, F., & Spigler, R. (2005). *The Kuramoto model: A simple paradigm for synchronization phenomena.* Reviews of Modern Physics, 77(1), 137–185.
- Pikovsky, A., Rosenblum, M., & Kurths, J. (2001). *Synchronization: A Universal Concept in Nonlinear Sciences.* Cambridge University Press.
- Gabor, D. (1946). *Theory of communication.* Journal of the IEE, 93(26), 429–457. (señal analítica / transformada de Hilbert)

**Estructura / identidad (ξ, φ)**
- Pearson, K. (1901). *On lines and planes of closest fit to systems of points in space.* Philosophical Magazine, 2(11), 559–572.
- Jolliffe, I. T. (2002). *Principal Component Analysis* (2.ª ed.). Springer.
- Wedin, P.-Å. (1972). *Perturbation bounds in connection with singular value decomposition.* BIT Numerical Mathematics, 12(1), 99–111.
- Davis, C., & Kahan, W. M. (1970). *The rotation of eigenvectors by a perturbation. III.* SIAM Journal on Numerical Analysis, 7(1), 1–46.

**Complejidad / vitalidad (ν)**
- Pincus, S. M. (1991). *Approximate entropy as a measure of system complexity.* PNAS, 88(6), 2297–2301.
- Richman, J. S., & Moorman, J. R. (2000). *Physiological time-series analysis using approximate entropy and sample entropy.* American Journal of Physiology – Heart and Circulatory Physiology, 278(6), H2039–H2049.
- Lipsitz, L. A., & Goldberger, A. L. (1992). *Loss of "complexity" and aging: Potential applications of fractals and chaos theory to senescence.* JAMA, 267(13), 1806–1809.
- Goldberger, A. L., Peng, C.-K., & Lipsitz, L. A. (2002). *What is physiologic complexity and how does it change with aging and disease?* Neurobiology of Aging, 23(1), 23–26.
- Costa, M., Goldberger, A. L., & Peng, C.-K. (2002). *Multiscale entropy analysis of complex physiologic time series.* Physical Review Letters, 89(6), 068102.
- Costa, M., Goldberger, A. L., & Peng, C.-K. (2005). *Multiscale entropy analysis of biological signals.* Physical Review E, 71(2), 021906.
- Ahmed, M. U., & Mandic, D. P. (2011). *Multivariate multiscale entropy: A tool for complexity analysis of multichannel data.* Physical Review E, 84(6), 061918. (mvSampEn — dirección futura, no implementada)

**Transiciones críticas / señales tempranas (τ_m, J-ROC)**
- Scheffer, M., Bascompte, J., Brock, W. A., Brovkin, V., Carpenter, S. R., Dakos, V., Held, H., van Nes, E. H., Rietkerk, M., & Sugihara, G. (2009). *Early-warning signals for critical transitions.* Nature, 461(7260), 53–59.
- Dakos, V., Scheffer, M., van Nes, E. H., Brovkin, V., Petoukhov, V., & Held, H. (2008). *Slowing down as an early warning signal for abrupt climate change.* PNAS, 105(38), 14308–14312.
- Dakos, V., Carpenter, S. R., Brock, W. A., Ellison, A. M., Guttal, V., Ives, A. R., Kéfi, S., Livina, V., Seekell, D. A., van Nes, E. H., & Scheffer, M. (2012). *Methods for detecting early warnings of critical transitions in time series illustrated using simulated ecological data.* PLoS ONE, 7(7), e41010.
- van de Leemput, I. A., et al. (2014). *Critical slowing down as early warning for the onset and termination of depression.* PNAS, 111(1), 87–92.

**Metodología de validación y estadística**
- Cronbach, L. J., & Meehl, P. E. (1955). *Construct validity in psychological tests.* Psychological Bulletin, 52(4), 281–302.
- Campbell, D. T., & Fiske, D. W. (1959). *Convergent and discriminant validation by the multitrait-multimethod matrix.* Psychological Bulletin, 56(2), 81–105.
- Theiler, J., Eubank, S., Longtin, A., Galdrikian, B., & Farmer, J. D. (1992). *Testing for nonlinearity in time series: the method of surrogate data.* Physica D, 58(1–4), 77–94.
- Schreiber, T., & Schmitz, A. (1996). *Improved surrogate data for nonlinearity tests.* Physical Review Letters, 77(4), 635–638.
- DeLong, E. R., DeLong, D. M., & Clarke-Pearson, D. L. (1988). *Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach.* Biometrics, 44(3), 837–845.

*v0.2.*
