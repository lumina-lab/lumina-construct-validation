# MET — Caracterización metrológica transversal (hoja de especificaciones)

**Prueba:** MET (transversal, per protocolo §MET) · **Fecha:** 2026-07-02
**Motor:** LUMINA v2.2.1b (**CONGELADO**; freeze `5722c016…c10cbcf`, **MATCH**, 27/27)
**Naturaleza:** NO genera datos nuevos. Consolida las corridas de la capa de métricas
(V-R · V-NU · V-XI · V-TAU · J-MTMM · J-ROC · J-SURROGATE) en una hoja de especificaciones por
primitiva, y añade un **veredicto de aptitud por uso**.

---

## 0. Cómo leer esta hoja

**Dimensiones metrológicas (protocolo §MET):** *trueness* (sesgo medio por condición), *precisión*
(SD entre réplicas y entre semillas), *linealidad* (R²/monotonía medido vs verdadero), *LOD* (mínimo
cambio distinguible del nulo), *rango dinámico* (región monótona sin saturar), *resolución*. Se añade
*especificidad* = tasa de falsos positivos (FPR) bajo nulos lineales, tomada de J-SURROGATE.

**Veredicto de aptitud (capa normativa, añadida a la descriptiva).** Escala, **por uso**:
- **APTA** — validada para su uso primario, dentro de su rango declarado, sin reservas materiales.
- **APTA-CON-LÍMITES** — válida solo para usos específicos y/o bajo condiciones; con usos
  explícitamente marcados **NO aptos**.
- **NO-APTA** — no válida para el uso indicado.

Una misma primitiva puede ser APTA para un uso y NO-APTA para otro; por eso el veredicto se declara
por uso, no como etiqueta global. Todos los IC son al 95 %. Cada cifra remite a su prueba de origen.

---

## 1. Resumen ejecutivo — tabla de aptitud

| Primitiva | Uso primario validado | Aptitud | Límite(s) clave |
|---|---|---|---|
| **r** (sincronización) | medir cohesión/sincronía | **APTA** | comparte varianza con ξ en régimen oscilatorio (F2-004) |
| **ξ** (identidad) | modo dominante / detección de transición | **APTA** | degrada al cerrarse el gap espectral (SNR bajo); confusión con caída de sincronía (F2-004) |
| **ν** (complejidad) | tendencia monótona de complejidad | **APTA-CON-LÍMITES** | NO-APTA como test de no-linealidad vía IAAFT (F2-007) ni para detección tipo-CSD (F2-006) |
| **τ_m** (tensión) | nivel de tensión del ensamble | **APTA-CON-LÍMITES** (marginal) | NO-APTA como alarma temprana (F2-006), por trayectoria (F2-003) ni ante precursores AR1 (F2-001); es derivada de r,ξ (F2-005) |

---

## 2. r — cohesión / sincronización

**Definición operativa.** Parámetro de orden tipo Kuramoto sobre las fases instantáneas (Hilbert) de
los canales; `compute_icr`. Mide cuánta sincronía de fase lineal hay en el sistema.

**Especificaciones metrológicas**

| Dimensión | Valor | Fuente |
|---|---|---|
| Trueness | \|r_LUMINA − r_truephase\| = **3.06e-05** (criterio <0.02); oráculo vs orden numpy = 0.0e+00 | V-R (C1a) |
| Linealidad / monotonía | Kendall **τ = 1.000** (p = 8.2e-19) sobre la malla K/Kc | V-R (C2) |
| LOD | **LOD/Kc = 1.111** ∈ [1.0, 1.5] (Kc = 3.7699) — detecta sincronía desde ≈1.11·Kc | V-R (C3) |
| Rango dinámico | K/Kc ∈ [0.5, 10]; N ∈ {50, 100, 300, 1000}; monótona en todo el rango | V-R |
| Sesgo finito-N (caracterización) | piso incoherente ~ N^−β, **β = 0.489** (R² = 1.00); componente por N ≈ 0.115–0.117 (del generador, no del algoritmo) | V-R (C4/C1b) |
| Especificidad (FPR nulo lineal) | **0.045** [0.034, 0.060] — controlada | J-SURROGATE |
| Detección de transición (AUC) | r(−slope) = **0.887** [0.843, 0.928] — supera al EWS clásico (0.731) | J-ROC |
| Validez convergente/discriminante | diagonal perturb_r→r = **0.91**; ν⊥r = 0.00 (H-MTMM-1) | J-MTMM |

**Hallazgos que la acotan.** Acoplamiento **genuino** r↔ξ (|ρ| = 0.87, IC excluye 0; hallazgo F2 de
J-MTMM): se documenta, no se fuerza a cero. En régimen oscilatorio, r y ξ comparten varianza (F2-004).

**Veredicto de aptitud**
- **APTA** para su uso primario (medir cohesión/sincronización): trueness perfecta una vez aislada la
  fase verdadera, linealidad ideal, LOD dentro de spec, especificidad controlada y el mejor sustento
  de detección junto con ξ.
- **Reserva de interpretación (no de aptitud):** en régimen oscilatorio interpretar r **junto con** ξ,
  por el solape documentado en F2-004.

---

## 3. ξ — identidad / modo dominante

**Definición operativa.** Dirección dominante sobre el eje φ de LUMINA (`compute_phi`); ángulo del
subespacio de identidad. Mide qué modo estructural domina y cuán estable es.

**Especificaciones metrológicas**

| Dimensión | Valor | Fuente |
|---|---|---|
| Trueness | ángulo mediano = **0.521°** (< 10°, gap amplio/SNR alto); oráculo vs PCA numpy = 0.0e+00° | V-XI (C1/C3) |
| Precisión / robustez | fracción bajo la cota de Wedin = **1.000** (n = 242) | V-XI (C2) |
| Rango dinámico | gaps ∈ [1.0 … 0.05]; ruidos ∈ [0.05 … 0.4]; 8 canales, T = 200 | V-XI |
| Frontera de constructo | al ruido 0.40 con gap ≈ 0.05 la identidad **se degrada** (límite de validez) | V-XI (C4) |
| Especificidad (FPR nulo lineal) | **0.032** [0.023, 0.045] — controlada (la más estricta) | J-SURROGATE |
| Detección de transición (AUC) | ξ(−slope) = **0.902** [0.867, 0.933] — **mejor canal individual**; supera al clásico | J-ROC |
| Validez convergente/discriminante | diagonal perturb_xi→xi = **0.98** (la más alta); acoplamiento estructural ξ→τ_m = 0.46 | J-MTMM |

**Hallazgos que la acotan.** **F2-004:** en régimen oscilatorio ξ se confunde con pérdida de
sincronía (comparte varianza con r). Degradación esperada al cerrarse el gap espectral bajo SNR bajo
(caracterización V-XI C4).

**Veredicto de aptitud**
- **APTA** para su uso primario (identidad / modo dominante) y, además, es el **mejor discriminador
  de detección de transición** de toda la batería.
- **Límites de operación declarados:** validez condicionada a gap espectral suficiente y SNR no muy
  bajo; en régimen oscilatorio, confusión con caída de sincronía (F2-004) — interpretar con r.

---

## 4. ν — vitalidad / complejidad (dirección de complejidad)

**Definición operativa.** Media por canal de SampEn(m=2, r=0.2·SD) (`compute_complexity_multichannel`).
Mide riqueza dinámica intra-canal. Por diseño es **ortogonal a r** (§Definición de Salud §2.4/§4.3).

**Especificaciones metrológicas**

| Dimensión | Valor | Fuente |
|---|---|---|
| Recuperación de tendencia | acierto de signo up/down = **1.000** (ruido 0); Spearman **ρ = 0.914** | V-NU (C1/C2) |
| Falsa tendencia (nulo) | **0.048** (≤ 0.05); separación del nulo = 40.4×SD | V-NU (C3) |
| Ortogonalidad de diseño | ν⊥r confirmada: r→cx = 0.00, cx→r = 0.00 (**H-MTMM-1** PASS) | J-MTMM |
| **Especificidad como test de no-linealidad (FPR IAAFT)** | **0.446** [0.415, 0.477], **direccional** (277/277 y 165/169 en cola alta) — **DESCONTROLADA** | J-SURROGATE (**F2-007**) |
| Discriminación de transición tipo-CSD (AUC) | **0.507** [0.432, 0.583] — no-discriminativo | J-ROC (**F2-006**) |

**Hallazgos que la acotan.** **F2-007** (grave): el nivel de ν contra un nulo IAAFT rechaza ruido
**lineal** ~45 % de las veces, de forma sistemática — no certifica no-linealidad. **F2-006:** ν es
inerte para el colapso de sincronía (AUC ≈ 0.5), consistente con ν⊥r (la ortogonalidad es propiedad
**deseada** de diseño, no defecto). La potencia de ν sobre `logistic` = 1.000 **no** rescata el uso
como test de no-linealidad: potencia sin especificidad no es interpretable.

**Veredicto de aptitud**
- **APTA-CON-LÍMITES.**
- **APTA para:** detección de **tendencia monótona de complejidad intra-canal** (validado en V-NU con
  trueness de signo, correlación y control de falsa tendencia).
- **NO-APTA para:** (i) **test de no-linealidad vía surrogates IAAFT** — el nivel "significativo" no
  autoriza inferir estructura no-lineal (F2-007); (ii) **detección de transición por colapso de
  sincronía** tipo-CSD (F2-006, esperado por ν⊥r).

---

## 5. τ_m — tensión / proximidad a transición

**Definición operativa.** Índice compuesto de tensión de membrana (proximidad a transición crítica),
portado principalmente por su componente C1.

**Especificaciones metrológicas**

| Dimensión | Valor | Fuente |
|---|---|---|
| Monotonía del ensamble en CSD | Kendall **τ = 0.954**; Δτ_m = +0.0129 vs nulo plano −0.0017; portador C1 (ρ = 0.969) | V-TAU (C1–C3) |
| Magnitud / rango efectivo | τ_m máx observado = **0.178** ≪ umbral típico 0.4 (rango posible [0, 1.5]) — **rango comprimido** | V-TAU (**F2-002**) |
| Detección por trayectoria individual | AUC = **0.597** (Kendall mediano CSD 0.167 vs nulo −0.012) — ruidoso | V-TAU (**F2-003**) |
| Cobertura del constructo (AR1) | **no incluye término AR1**: en ar1_only Δ = −0.0043 (no sube) — ciego a precursores de autocorrelación | V-TAU (**F2-001**, H-VC-τ) |
| Composición | **composite de r y ξ** (perturb_tau→r = 0.87; perturb_xi→tau = 0.46); diagonal 0.81 | J-MTMM (**F2-005**) |
| Especificidad (FPR nulo lineal) | **0.036** [0.026, 0.049] — controlada | J-SURROGATE |
| Alarma corriente / lead-time | τ_m(slope) AUC = 0.751 pero **lead-time = 0** [0,0] vs 21 [17,24] del clásico — **no anticipa** | J-ROC (**F2-006**) |

**Hallazgos que la acotan.** Cuatro límites concurrentes: baja magnitud (F2-002), ruido por
trayectoria (F2-003), ceguera al AR1 (F2-001) y carácter derivado, no independiente (F2-005). Como
alarma corriente no se dispara a tiempo (F2-006).

**Veredicto de aptitud**
- **APTA-CON-LÍMITES (marginal).**
- **APTA para:** caracterización del **nivel de tensión del ensamble** (sube monótonamente en CSD, de
  baja magnitud), entendida como índice compuesto derivado.
- **NO-APTA para:** (i) **alarma temprana corriente** (lead-time 0; F2-006); (ii) **detección por
  trayectoria individual** (AUC ≈ 0.6; F2-003); (iii) captar **precursores de tipo AR1/varianza pura**
  (F2-001). Tratarla como índice compuesto de r y ξ (F2-005), no como precursor autónomo.

---

## 6. Fuera del alcance de MET (capa de calibración)

MET cubre las **4 primitivas**. Los **scores derivados** que el motor calcula sobre ellas tienen sus
propias pruebas de calibración y no forman parte de esta hoja metrológica:
- **Estabilidad de Φ** — C-PHI-STAB: **PASS** (freeze MATCH).
- **SCT (Score de Compatibilidad Técnica, 4 componentes)** — C-SCT: **PASS** (freeze MATCH).

---

## 7. Procedencia (corridas fuente)

Todas con freeze `5722c016…c10cbcf` = **MATCH**. Esta hoja no re-corre nada: cita los `report.md`/
`manifest.json` de:

| Prueba | Corrida | Veredicto |
|---|---|---|
| V-R | `run_20260630T000558Z_V-R` | PASS |
| V-NU | `run_20260630T011058Z_V-NU` | PASS |
| V-XI | `run_20260630T032025Z_V-XI` | PASS |
| V-TAU | `run_20260630T152027Z_V-TAU` | PASS (con F2) |
| J-MTMM | `run_20260701T155736Z_J-MTMM` | PASS (con F2) |
| J-ROC | `run_20260702T021738Z_J-ROC` | PASS (con F2) |
| J-SURROGATE | `run_20260702T041439Z_J-SURROGATE` | FAIL (F2-007) |

**Nota de integridad:** los veredictos y límites aquí declarados no modifican el motor congelado; son
la lectura consolidada de la validez de constructo. Las entradas de detalle viven en `FINDINGS.md`
(F2-001…F2-007, CC-001…CC-005, H-MTMM-1).
