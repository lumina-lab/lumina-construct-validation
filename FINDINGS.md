# FINDINGS — Bitácora de no-conformidades y control de cambios

Registro vivo de hallazgos y cambios de diseño. El motor está **congelado**: ningún
hallazgo modifica `lumina/`; todo resultado adverso se rutea a F2. Todo cambio de
diseño posterior a observar datos se registra aquí (protocolo §6).

---

## Cambios de diseño (pre-commit)

Estos cambios se hicieron sobre el código de prueba (no sobre el motor) tras correr
las pruebas de humo, antes de cualquier pre-registro definitivo. Se documentan por
trazabilidad.

### CC-001 · V-R · trueness anclada en r_truephase, no en r* idealizado
- **Observación:** al correr V-R, el sesgo Hilbert (`r_LUMINA − r_truephase`) resultó
  ≈ 0 en todo K, pero `r_truephase` queda sistemáticamente por encima de `r*`
  (p. ej. 0.92 vs 0.76). La brecha es física del generador (finito-N + truncación de
  la lorentziana), no error del instrumento.
- **Cambio:** el criterio de trueness (C1) se ancla en `|r_LUMINA − r_truephase|`
  (verdad operativa del sistema), y la brecha `r_truephase − r*` pasa a caracterización
  (C1b), sin compuerta. Coherente con que el protocolo ya designaba `r_truephase` como
  ground truth operativo y `r*` como anclaje idealizado.
- **Estado:** incorporado a `analyze.py` y al protocolo §V-R.

### CC-002 · V-R · escala finito-N medida en el piso EXACTO K=0
- **Observación:** medir la dispersión finito-N en la región sincronizada o agrupando
  sobre K mezclaba la variación-en-K con la fluctuación finito-N.
- **Cambio:** C4 ajusta el piso en K=0 (osciladores desacoplados → piso de Rayleigh
  `0.886/√N`), observable exacto y robusto; se añadió K=0 a la malla.
- **Verificación:** con K=0, N=100 → r=0.0896 vs teórico 0.0886.
- **Estado:** incorporado a `generate.py`/`analyze.py` y al protocolo §V-R.

### CC-003 · V-NU · nulo estacionario en régimen caótico, no en ventana periódica
- **Observación:** el brazo nulo (flat) con a=3.55 caía en una ventana periódica del
  mapa logístico → entropía ≈ 0 constante → ν idénticamente 0 (nulo degenerado,
  SD=0).
- **Cambio:** el flat usa `a_flat=3.7` (caótico estacionario): entropía alta que fluctúa
  ventana a ventana, un nulo realista. Tras el cambio: SD_nulo > 0, falsa tendencia
  ≈ 2.5 %, separación ~28×SD respecto a los brazos monótonos.
- **Estado:** incorporado a `generators.py`/`generate.py`/`run.py`.

### CC-004 · J-MTMM · métrica de efecto: z-score → |ρ de Spearman| + gate de magnitud
- **Contexto:** el protocolo v0.2 §J-MTMM pre-registró el efecto como *«z-score por métrica»*
  (para hacer comparables métricas de escalas distintas: r/ξ∈[0,1], ν ilimitada, τ_m∈[0,1.5]).
  Al implementar y correr la matriz se cambió a **|ρ de Spearman|** entre el nivel de la
  manipulación y la métrica, con un **gate de magnitud absoluta** por métrica. Cambio posterior
  a observar datos → se registra aquí (protocolo §6).
- **Motivo del cambio de estadístico (z-score → |ρ|):** |ρ| logra el mismo objetivo
  (comparabilidad entre métricas de escalas distintas, pues ρ∈[−1,1] sin importar la escala) y
  además es monótono, robusto a valores atípicos y no supone linealidad ni varianza homogénea.
  El índice de especificidad = media(diagonal)/media(off-diagonal discriminante) con IC bootstrap
  se conserva tal cual, solo que sobre |ρ|.
- **Motivo del gate:** |ρ| solo, sobre una métrica **casi-constante**, inventa correlación
  espuria. Caso real: en `perturb_cx` la identidad es ξ=1.000 exacta por álgebra rank-1; el ruido
  numérico ordena espuriamente y da |ρ|=0.76 pese a un movimiento **Δξ = 0** (exacto por construcción). El gate elimina
  el efecto (→0) cuando el movimiento absoluto de la métrica entre el nivel más bajo y el más alto,
  Δ = |media(nivel_alto) − media(nivel_bajo)|, es menor que un umbral EPS por métrica.
- **Umbrales EPS** (`analyze.py`): `{r:0.03, xi:0.03, cx:0.05, tau:0.03}`. Justificación de escala:
  r,ξ∈[0,1] → 3 % del rango; complejidad (SampEn)~[0,2] → 0.05; τ_m∈[0,1.5] → 0.03. Se aplican
  **uniformemente** a todas las celdas de cada métrica (no por celda), sin cherry-picking.
- **Consecuencia conocida y aceptada (transparencia):** el gate suprime **una** celda con |ρ| alto
  y movimiento real pero sub-umbral: `perturb_tau→ξ` (|ρ|=0.82, **Δξ=0.022 < 0.03**). No es una
  correlación espuria (a diferencia de perturb_cx→ξ): es el mismo mecanismo de **F2-004** (la
  dispersión de fase por épocas también rota φ), atenuado, y **refuerza F2-005** (manipular τ_m no
  aísla de ξ). Queda documentado aquí y en F2-005. El veredicto PASS-con-hallazgos no depende de
  esta celda salvo que EPS_ξ bajara de 0.022 (pasaría de 2 a 3 hallazgos, sin cambiar el juicio
  sustantivo).
- **Verificación de reproducibilidad del cambio:** la matriz de efectos resultante es idéntica en
  dos entornos independientes (numpy 1.26.4 y numpy 2.4.4) hasta ±0.0007.
- **Estado:** incorporado a `tests/j_mtmm/analyze.py`; protocolo v0.2 §J-MTMM reconciliado para
  reflejar |ρ|+gate con puntero a este CC.

### CC-005 · J-SURROGATE · surrogate multivariado (Prichard-Theiler) + reasignación de nulo por métrica
- **Fecha:** 2026-07-02. **Naturaleza:** cambio sobre **código de prueba** (`tests/j_surrogate/`), NO
  sobre el motor; `lumina/` intacto (freeze MATCH, 27/27). Se registra per §6 (cambio posterior a
  observar datos, con motivo y diff).
- **Observación (de-risk):** al montar J-SURROGATE, `r` y `ξ` rechazaban al **100 %** sobre
  `lin_coupled` — un nulo **lineal** —, lo que aparentaba un falso positivo grave del instrumento.
- **Causa (bug de diseño de la prueba, no hallazgo del motor):** el primer intento de "IAAFT
  multivariado" **no preservaba las diferencias de fase entre canales**: el ajuste conjunto colapsaba
  los canales hacia una fase común (alineación casi perfecta), de modo que el ensamble surrogate tenía
  sincronía/identidad **espuriamente altas** (r, ξ ≈ máximas). El valor real de `lin_coupled` (r
  moderado) quedaba muy por **debajo** de ese ensamble → rechazo bilateral falso. El nulo era inválido
  por construcción: destruía el espectro cruzado que debía preservar.
- **Corrección aplicada (`generate.py`):**
  1. `surrogate_multivariate` reescrita al **Prichard-Theiler correcto** (Prichard & Theiler 1994):
     suma el **mismo** campo de fase aleatorio ψ(f) a las fases **originales** de todos los canales →
     preserva exactamente el espectro por canal **y** el espectro cruzado (θ_c−θ_c′ invariante al sumar
     el mismo ψ), destruyendo solo la estructura entre-frecuencias (no-lineal).
  2. **Reasignación del nulo por métrica según su dominio:** multivariado (cruzado) para `r`, `ξ`, `τ_m`;
     IAAFT **univariado** (canal a canal, preserva amplitud+espectro por canal) para la métrica
     intra-canal `ν`.
  3. **Oráculo separado por tipo de nulo:** el multivariado verifica espectro por canal **y coherencia
     cruzada**; el univariado verifica espectro **y distribución de amplitudes**.
- **Validación de la corrección:** en `lin_coupled` desaparece el falso positivo (`r`_real≈`r`_surr
  0.199≈0.203; `ξ`_real≈`ξ`_surr 0.579≈0.579; coherencia cruzada 0.484=0.484; corr espectral=1.0000).
  Reconfirmado en la corrida **standard** (n=1000): FPR de `r`=0.045, `ξ`=0.032, `τ_m`=0.036 — los tres
  **controlados** (IC de Wilson incluyen α=0.05); oráculo multivariado |Δcoh|máx=5.55e-16 y corr_min=
  1.00000; oráculo univariado |Δamp|máx=0.0 y corr_min=0.99938.
- **Estado:** incorporado a `generate.py`/`run.py`/`analyze.py`; nulo por métrica y oráculo por tipo
  reflejados en `design.json` (`preregistered_criteria.nulo`). Habilita el veredicto de J-SURROGATE
  (que a su vez destapa F2-007).

---

## Observaciones de validez de constructo abiertas (a medir, ya en el protocolo)

- **H-MTMM-1** — ν⊥r: la ortogonalidad entre vitalidad y cohesión es decisión de diseño
  (media de SampEn por canal), no un teorema; se mide en J-MTMM.
- **H-VC-τ** — τ_m es un compuesto; solo C1 (volatilidad) es de tipo *critical slowing
  down* y no incluye término AR1; se descompone por componente en V-TAU.
- **H-ROC-1** — el ensamble multivariado debe igualar o superar al EWS clásico
  (varianza/AR1) en AUC o lead time; se mide en J-ROC. **RESUELTA (J-ROC → F2-006):** NO se cumple
  con la regla de ensamble de pesos iguales (AUC 0.794 vs 0.731, DeLong p=0.104; lead-time no mayor).
  Matiz clave: los canales ξ y r **individuales** SÍ superan al clásico (0.902 y 0.887); el rezago es
  de la regla de ensamble diluida por cx (no-discriminativo) y τ_m (débil). Ver F2-006.

---

## Hallazgos de ejecución (F2)

### F2-001 · V-TAU · τ_m no tiene término de autocorrelación (H-VC-τ confirmada)
- **Evidencia:** en el brazo `ar1_only` (varianza constante, autocorrelación AR1 subiendo
  a ≈1) τ_m NO sube — cambia Δτ_m=−0.0043 (frente a +0.0129 del brazo CSD), de hecho baja
  un poco (la varianza muestral en ventana corta se deprime con AR1 alto).
- **Implicación:** un sistema que se acerca a una transición SÓLO por *critical slowing down*
  de tipo autocorrelación no dispararía τ_m. Un EWS clásico (varianza + AR1) sí. τ_m sólo ve
  la mitad-varianza del CSD, vía su componente C1.
- **Severidad:** limitación de constructo (no defecto código↔spec). Motor congelado: informa
  la interpretación aguas abajo, no se parchea.

### F2-002 · V-TAU · magnitud de τ_m muy baja (consistente con F-03)
- **Evidencia:** τ_m máximo observado = 0.178, ≪ umbral típico 0.4.
- **Implicación:** cualquier uso de τ_m con umbral fijo 0.4 es inalcanzable; requiere
  calibración por dominio (P95 basal).

### F2-003 · V-TAU · τ_m es ruidoso por trayectoria individual
- **Evidencia:** la media del ensamble sube limpio (Kendall 0.954), pero la separación
  CSD-vs-nulo por una sola trayectoria da AUC ≈ 0.60 (apenas sobre el azar).
- **Implicación:** τ_m es indicador de tendencia poblacional/ensemble, no un detector fiable
  de aproximación en una serie individual corta. Relevante para J-ROC.

### Nota de criterio (V-TAU, pre-commit)
- El test de tendencia de Kendall con p-valor paramétrico NO se usa como compuerta: los τ_m
  consecutivos comparten 19/20 puntos de su ventana móvil (autocorrelación) e inflan los
  falsos positivos. Se usa: monotonía sobre la media del ensamble (C1), planitud del nulo por
  MAGNITUD (C3), y AUC de detección por trayectoria como caracterización.
- El generador AR(1) incluye burn-in para arrancar en régimen estacionario (sin él, el
  arranque en 0 producía una subida de varianza espuria — falsa tensión — en todos los brazos).

### F2-004 · J-MTMM · ξ se confunde con pérdida de sincronía en régimen oscilatorio
- **Evidencia:** al manipular solo la sincronía (perturb_r: dispersión de fase estática por canal),
  la identidad medida se mueve casi tanto como su propia diagonal: `perturb_r→ξ` |ρ|=0.87 (IC
  [−0.912, −0.828], excluye 0). El acoplamiento es **asimétrico**: rotar la identidad NO
  desincroniza (`perturb_xi→r`=0.00), porque perturb_xi mantiene un drive temporal común.
- **Mecanismo (verificado analítica y empíricamente, no supuesto):** una fase estática por canal
  δ_i convierte `a_i·cos(ω t + δ_i)` en `a_i cosδ_i·cos(ωt) − a_i sinδ_i·sin(ωt)`. La matriz de
  señal pasa a **rank-2** con ejes u1 = a⊙cosδ (en fase) y u2 = a⊙sinδ (en cuadratura),
  ortogonales en el tiempo. `compute_phi` (SVD sobre señal centrada) devuelve el primer vector
  singular izquierdo ≈ u1/‖u1‖ = (a⊙cosδ)/‖·‖, que **difiere del eje verdadero a** porque cosδ_i
  varía por canal. Medido: al subir perturb_r, `|cos(φ_medido, a)|` cae de 1.00 → 0.09, mientras
  `|cos(φ_medido, a⊙cosδ)|` se mantiene ~0.99 (con el cruce esperado en el nivel donde ‖u1‖≈‖u2‖).
- **Implicación:** ξ (identidad) **no es separable de la sincronía** en regímenes oscilatorios: un
  sistema que se desincroniza registra un cambio de identidad espurio. Aguas abajo, una caída de ξ
  puede reflejar desincronización y no pérdida de identidad; deben interpretarse juntas. Se
  cuantificará su efecto sobre la detección en J-ROC.
- **Severidad:** limitación de validez de constructo (propiedad real de `compute_phi`), no defecto
  código↔spec. Motor congelado: informa la interpretación, no se parchea.

### F2-005 · J-MTMM · τ_m es un composite de r y ξ, no un trasgo independiente
- **Evidencia:** τ_m no responde solo a «tensión». (a) Estructural por diseño: `perturb_xi→τ`
  |ρ|=0.46 (IC [0.329, 0.570], excluye 0), τ_m←ξ vía su componente C4. (b) Manipular la tensión
  arrastra r: `perturb_tau→r` |ρ|=0.87. Además `perturb_tau→ξ` mueve ξ de forma real pero
  sub-umbral (|ρ|=0.82, Δξ=0.022, gateado; ver CC-004) — o sea, la manipulación de tensión toca
  **r fuerte y ξ marginal** a la vez.
- **Mecanismo:** τ_m se computa a partir de `r_history` (C1 volatilidad, C2 proximidad) y de ξ (C4)
  — visible en `trajectory.py:236–270`. La celda `perturb_tau→r`=0.87 está dominada por que
  perturb_tau (épocas asimétricas de sincronía/desincronía) **baja la media de r** (medido: r
  1.00 → 0.62 monótono), no solo su volatilidad. La evidencia más limpia del carácter composite es
  el propio código + `perturb_xi→τ`=0.46 (mueve τ_m con r fijo).
- **Implicación:** τ_m es un **derivado** de la volatilidad de r y la pérdida de ξ, no una dimensión
  «tensión» separable u ortogonal a r/ξ. No debe interpretarse como un trasgo independiente.
  Coincide con V-TAU (H-VC-τ) y con la carve-out estructural que el propio protocolo anticipa
  (§J-MTMM: «el test discriminante real de τ_m es que no responda a complejidad» — y en efecto
  `perturb_cx→τ`=0.00).
- **Severidad:** limitación de validez de constructo. Motor congelado.

### F2-006 · J-ROC · LUMINA detecta transiciones, pero el ensamble de pesos iguales no supera al EWS clásico
- **Contexto:** banco de *critical slowing down* de pliegue (saddle-node) sobre señales multicanal;
  positivo = transición con CSD (varianza y AR1 subiendo), controles = acercamiento-sin-cruzar
  (CSD parcial, negativo DURO), transición-inducida-por-ruido (resiliente, sin precursor) y nulo.
  Ground truth por construcción; oráculo r-motor vs parámetro de orden numpy |Δ|=1.66e-05 (síntesis y
  medición consistentes). Tier standard: W=36, M=100/brazo, freeze MATCH.
- **Resultado (pre-registrado):** el test PASA (C1 AUC ensamble IC-inf=0.733 > 0.5; C3 especificidad
  en controles 0.91 ≥ 0.80) **con hallazgo F2**: NO se cumple H-ROC-1 (C2). AUC ensamble = **0.794**
  vs EWS clásico (varianza+AR1) = **0.731**; DeLong z=1.62, **p=0.104** (no significativo); lead-time
  del ensamble no mayor.
- **Lo importante detrás del titular:** el rezago es de la **regla de ensamble**, no de la información.
  - El ensamble de **pesos iguales** (pre-registrado para no inflar el AUC) queda **por debajo de su
    mejor canal**: **ξ solo AUC=0.902**, **r solo AUC=0.887** — cada uno **supera** al EWS clásico
    (0.731) e incluso a su mejor canal (varianza 0.877). Se diluye al incluir un canal
    no-discriminativo (**cx/ν AUC=0.507**, IC incluye 0.5) y uno débil (**τ_m AUC=0.751**).
  - **τ_m como alarma corriente NO se dispara** (lead-time 0 vs 21 ventanas del clásico): huella
    práctica directa de **F2-001** (ceguera al AR1) y **F2-002** (magnitud baja). Confirma también
    **F2-003** (τ_m poco fiable por trayectoria individual): como canal aislado, AUC 0.751.
  - **cx/ν no-discriminativo** para un colapso de sincronía: consistente con **H-MTMM-1** (ν⊥r).
- **De dónde viene la discriminación de LUMINA (declaración de validez):** r y ξ separan `transition`
  de `approach_stall` sobre todo por la **caída de nivel** de la coherencia (información de
  media/estado), NO por un precursor puro de varianza/AR1 — que es lo que el EWS clásico usa (y que
  descarta la media al quitar tendencia). La caída de ξ, además, es en parte la desincronización misma
  (mecanismo **F2-004**). Por tanto: la ventaja de las primitivas en este banco depende de que exista
  una caída de media antes de la transición; no debe leerse como que LUMINA capture el CSD de varianza
  mejor que el EWS clásico (no lo hace: τ_m ve media señal, F2-001).
- **Severidad:** limitación/caracterización de validez de constructo, no defecto código↔spec. Motor
  congelado: el hallazgo informa que (i) para detección tipo-CSD conviene usar ξ o r directamente,
  no el ensamble plano, y (ii) τ_m no sirve como alarma corriente de anticipación. No se parchea.

### F2-007 · J-SURROGATE · ν (SampEn) tiene FPR inflado y direccional bajo IAAFT sobre nulos lineales
- **Contexto:** J-SURROGATE contrasta el NIVEL de cada métrica sobre la serie real contra un ensamble
  surrogate que preserva lo lineal (espectro + amplitudes) y destruye lo no-lineal/de fase. Nulo por
  métrica (CC-005): multivariado para r,ξ,τ_m; **IAAFT univariado para ν**. Gate primario = especificidad
  (FPR controlado sobre nulos lineales). Tier standard: 199 surrogates/serie, 500 nulas/familia
  (1000 agrupadas), freeze MATCH, oráculo OK.
- **Evidencia:** sobre nulos **lineales** (ruido coloreado gaussiano, sin no-linealidad alguna) ν rechaza
  muy por encima de α: FPR = **0.554** en `lin_indep`, **0.338** en `lin_coupled`, **0.446 agrupado**
  (IC de Wilson [0.415, 0.477] — no incluye α=0.05 ni queda bajo el límite 0.075). Las otras tres métricas
  quedan controladas en el mismo run (r=0.045, ξ=0.032, τ_m=0.036). El rechazo es **direccional**: de los
  277 rechazos en `lin_indep`, los **277** son con ν_real > ν_surrogate; en `lin_coupled`, 165 de 169
  (media real−surr = +0.036 y +0.024). Es sesgo sistemático en una sola cola, no dispersión aleatoria.
- **Descartadas las causas no-motor (diligencia):** (a) generadores lineales legítimos (ruido coloreado
  gaussiano, cero no-linealidad); (b) IAAFT canónico (Schreiber-Schmitz) con oráculo OK — preserva
  espectro (corr≥0.99938) y distribución de amplitudes **exacta** (|Δamp|=0), luego la SD y por tanto la
  tolerancia `r=0.2·SD` de SampEn son **idénticas** entre real y surrogate (no es artefacto de vara);
  (c) harness simétrico — `stat_nu` aplica la misma `compute_complexity_multichannel` a real y surrogate;
  (d) no es muestra chica (n=1000, IC estrecho).
- **Mecanismo:** SampEn (m=2, r=0.2·SD; `lumina/core/complexity.py`) es exquisitamente sensible a la
  estructura fina. El paso de rank-ordering con que IAAFT clava el histograma de amplitudes exacto **alisa
  levemente** la señal, dejando a la gemela un poco **más regular** (SampEn menor) que el original. SampEn
  detecta ese residuo del propio algoritmo y lo lee como "la real es más irregular que su gemelo lineal" →
  rechazo, siempre en la misma dirección. Es la limitación de especificidad conocida de los estadísticos de
  entropía bajo AAFT/IAAFT: detectan el artefacto del surrogate, no no-linealidad genuina.
- **Implicación:** ν **no** es un test válido de no-linealidad **vía IAAFT**: una ν "significativa" contra
  este nulo NO autoriza afirmar estructura no-lineal genuina, porque también rechaza ruido lineal ~45 %. La
  potencia de ν sobre `logistic` = 1.000 (C2) **no lo rescata**: potencia sin especificidad no es
  interpretable (un estadístico con FPR 0.45 rechaza casi todo). Alcance acotado: esto NO invalida V-NU, que
  validó a ν para **detección de tendencia monótona** (afirmación distinta del nivel como marcador de
  no-linealidad). Converge con **F2-006** (ν/cx no-discriminativo en J-ROC, AUC 0.507) y con **H-MTMM-1**
  (ν⊥r) en señalar a ν como el canal más débil de la batería.
- **Caracterización (no fallo):** r, ξ, τ_m con FPR controlado; su potencia baja bajo el nulo multivariado
  (p. ej. r/kuramoto 0.33) es la ESPERADA — su estructura es lineal-espectral y el surrogate la preserva —,
  anticipada por el protocolo. τ_m/csd=0.005 consistente con F2-001/002/003.
- **Veredicto de la prueba:** **FAIL** (C1 no se cumple: FPR descontrolado en nulo lineal — hallazgo grave).
- **Severidad:** limitación de validez de constructo (propiedad de la pareja estadístico×surrogate, no
  defecto código↔spec). Motor **congelado**: se documenta y se ajusta la interpretación de ν; no se parchea.
  Trabajo futuro posible (pre-registrado aparte, sin tocar el motor): un test de ν **recalibrado** que
  re-ancle el umbral para FPR→α y mida la potencia residual — pendiente para trabajo futuro.

---

## Nota interpretativa · el modelo-como-geometría y los acoplamientos (frente G-\*)

Se ha planteado (con razón parcial) que LUMINA afirma leer un sistema como **una sola figura
geométrica** cuyas coordenadas son r (núcleo), ξ (toroide), ν/α (hélices) y τ_m (esfera); bajo esa
tesis, que las métricas **co-varíen** no sería defecto sino la afirmación central. Se registra aquí el
encuadre, **sin cambiar** ningún veredicto ni severidad anterior:

- **Compatible, pero no probado.** La co-variación estructurada que el modelo predice es *compatible*
  con lo que J-MTMM verificó (no-redundancia: diagonal fuerte + H-MTMM-1 ν⊥r). Pero J-MTMM prueba
  **no-redundancia**, no **existencia de variedad**. Campbell-Fiske nunca exigió ortogonalidad; sí
  distingue no-redundancia de inseparabilidad. La existencia de la figura es una hipótesis aparte.
- **F2-004 y F2-005 NO se reinterpretan como confirmaciones.** Son hechos que el modelo geométrico
  debe **acomodar y controlar**, no absorber:
  - **F2-005 = dependencia DEFINICIONAL:** τ_m se computa de r_history y ξ (código). La ESFERA no es
    coordenada libre; es cáscara derivada. Reduce la dimensión intrínseca por construcción.
  - **F2-004 = artefacto de MEDICIÓN:** ξ↔r por efecto rank-2 de la SVD (propiedad de compute_phi),
    no necesariamente del sistema.
- **Guardarraíl epistémico:** un modelo que «gana» con cualquier resultado (independencia → bien;
  correlación → también bien) es infalsable. El frente **G-\*** existe precisamente para hacer
  predicciones arriesgadas (variedad, morfologías, topología) **con un control de modelo nulo** que
  separe geometría real de dependencia definicional/instrumental. Ver
  `PROTOCOL/G-GEOMETRY-front-design-v0.1.md`.
- **Alcance:** G-\* es un frente posterior y en gran parte dependiente de **datos reales/ricos**; la
  batería de constructo (sintética, motor congelado) no lo cubre ni lo prejuzga.
