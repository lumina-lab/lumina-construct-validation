# Resultados — Validación de constructo LUMINA v2.2.1b

> Reporte consolidado de las nueve pruebas de validación de constructo del motor
> **congelado** LUMINA v2.2.1b. Toda la evidencia es **sintética**, de respuesta conocida
> por construcción; nada aquí afirma algo sobre datos reales. Para el diseño, los criterios
> pre-registrados y los límites de cada prueba, ver `PROTOCOL/`; para empezar, `GUIA-DE-INICIO.md`.

## Resumen

Ocho de las nueve pruebas **pasan**; una **falla** de forma diagnosticada y honesta. Dos de
las que pasan traen un hallazgo secundario (F2) documentado. En todas, un *oráculo diferencial*
confirma que el motor mide lo mismo que una referencia independiente (numpy) sobre los mismos
datos — es decir, los resultados reflejan el concepto medido, no un artefacto de cómputo.

| Prueba | Métrica / propiedad | Veredicto | Resultado de cabecera |
|---|---|---|---|
| V-R | r (cohesión / sincronía) | **PASS** | trueness 3.1e-05 (<0.02); τ_Kendall=1.0; LOD/Kc=1.11; β=0.489 |
| V-XI | ξ (identidad) | **PASS** | ángulo mediano 0.52° (<10°); 100% bajo cota de Wedin |
| V-NU | ν (vitalidad / complejidad) | **PASS** | acierto de signo 100%; ρ_Spearman=0.914; falsa tendencia 4.75% |
| V-TAU | τ_m (tensión) | **PASS** | monotonía ensemble 0.954; nulo plano; AUC detección 0.597 |
| C-PHI-STAB | Φ (estabilidad de identidad) | **PASS** | estable 0.9995; monotonía θ τ=−1.0; margen vs switch +0.31 |
| C-SCT | score de compatibilidad | **PASS** | compatible 99.4/100; degradaciones 4/4 específicas |
| J-MTMM | especificidad multitrasgo | **PASS** *(F2)* | diagonal 0.815–0.886; índice de especificidad 5.08× |
| J-ROC | detección de transición | **PASS** *(F2)* | AUC 0.794 [0.733, 0.850]; especificidad 0.91 |
| J-SURROGATE | control de nulos / potencia | **FAIL** | FPR de ν = 44.6% en nulos lineales (descontrolado) |

---

## Resultados por prueba

### V-R — recuperación de r (cohesión / sincronía) · PASS
Osciladores de Kuramoto con acoplamiento K conocido; se contrasta r de LUMINA contra el
parámetro de orden verdadero.
- **Trueness** \|r_LUMINA − r_verdadero\| = **3.06e-05** (criterio <0.02), promediado en el
  régimen sincronizado K/Kc ≥ 1.5.
- **Monotonía** r vs K: **Kendall τ = 1.0000** (>0.95).
- **Límite de detección** LOD/Kc = **1.111** (en [1.0, 1.5]).
- **Exponente crítico** β = **0.489** (en [0.4, 0.6]; ajuste log-log r²=0.9998), consistente
  con el piso de Rayleigh ~N^(−1/2).
- **Oráculo diferencial** \|r_motor − r_numpy\| = **0** (exacto): la extracción de fase y el
  cómputo coinciden con la referencia.

### V-XI — recuperación del eje ξ (identidad) · PASS
Subespacios con ángulo conocido; cota de Wedin como referencia de perturbación.
- **Ángulo mediano** recuperado = **0.52°** (criterio <10°) en gap amplio y SNR alto.
- **Fracción bajo la cota de Wedin** = **1.00** (242/242; criterio ≥0.90).
- **Oráculo** \|ángulo_motor − ángulo_PCA_numpy\| = **0** (exacto).
- Breakdown del gap a SNR bajo caracterizado (0.05).

### V-NU — recuperación de ν (vitalidad / dirección de complejidad) · PASS
Mapa logístico con complejidad que sube/baja de forma conocida.
- **Acierto de signo** (ruido 0): **100%** arriba y abajo (criterio ≥0.95).
- **Concordancia** ν vs MSE (método independiente): **ρ_Spearman = 0.914** (≥0.7).
- **Falsa tendencia** bajo estacionariedad = **4.75%** (≤0.05), con separación 40× la
  desviación del nulo.
- Brazo no-monótono: reparto 50/50 (sin sesgo direccional).

### V-TAU — recuperación de τ_m (tensión) · PASS
Ralentización crítica (CSD) contra nulos planos y contra AR(1).
- **Monotonía ensemble** de τ_m (CSD): **Kendall = 0.954** (>0.8).
- **Portador**: la subida vive en el indicador C1 (**ρ = 0.969** con la varianza), no en los
  demás (ρ = 0).
- **Nulo plano**: Δ_null = −0.0017 vs Δ_CSD = +0.0129 (el nulo no sube).
- **Detección por trayectoria**: **AUC = 0.597** (CSD vs nulo).
- **F2 (ceguera AR1)**: sube el AR(1) sin que τ_m lo confunda (ρ_τ,AR1 = −0.10).

### C-PHI-STAB — estabilidad de identidad Φ · PASS
Brazos estable / deriva / switch a SNR alto.
- **Estable**: Φ medio **0.9995** (criterio ≥0.95).
- **Monotonía de deriva** vs θ: **Kendall τ = −1.0** (≤−0.9).
- **Estable vs switch disjuntos**: margen **+0.31** (P5_estable 0.9994 > P95_switch 0.6893).
- **Oráculo** \|Φ_motor − Φ_numpy\| = **0** (exacto).

### C-SCT — score de compatibilidad técnica · PASS
Dominios compatibles vs degradados.
- **Compatible pasa**: SCT medio **99.4/100**, P5 = 99.1, tasa de aborto **0%**.
- **Especificidad**: las 4 degradaciones caen en su componente objetivo — **4/4 específicas**.
- **La compuerta discrimina**: severo P95 = 39.6 vs compatible P5 = 99.1 (sin traslape).
- **Oráculo**: gaps Φ/SNR/estacionariedad = **0**.

### J-MTMM — especificidad multitrasgo-multimétodo · PASS (con hallazgo F2)
Matriz de efectos métrica × manipulación (|ρ Spearman| con gate de magnitud).
- **Diagonal** (cada métrica responde a su objetivo): mín **0.815**, media **0.886**.
- **Índice de especificidad** (diagonal/off-diagonal) = **5.08×**.
- **H-MTMM-1** (crosstalk r↔cx) = **0 / 0**.
- **F2 (hallazgo real):** dos celdas fuera de la diagonal muestran acoplamiento fuerte —
  ξ responde a `perturb_r` y r responde a `perturb_tau` (\|ρ\| ≈ 0.87). Documentado, no oculto.

### J-ROC — detección de transición crítica · PASS (con hallazgo F2)
Trayectorias con y sin transición; alerta temprana.
- **AUC ensamble LUMINA** = **0.794** [IC95 0.733, 0.850]; supera el azar (IC-inf > 0.5).
- **Especificidad en controles** = **0.91** (criterio ≥0.8).
- **F2 (hallazgo real):** el ensamble de pesos iguales **no supera** al EWS clásico
  (AUC 0.731) con significancia — **DeLong p = 0.104**, lead-time 0 vs 21. La información
  discriminante vive en los canales primitivos (ξ, r), no en el promedio ingenuo.

### J-SURROGATE — control de nulos y potencia · FAIL (hallazgo grave)
Surrogates lineales (nulos) vs series no-lineales (potencia).
- **Control de FPR**: r, ξ, τ quedan **cerca de α** (≈0.045, 0.032, 0.036), pero **ν se
  descontrola: FPR = 44.6%** sobre nulos lineales.
- **Potencia**: ν sobre la familia no-lineal (logística) = **1.00** (≥0.80).
- **Oráculo**: correlación espectral ≥ 0.999; coherencia y amplitud a nivel de máquina.
- **Diagnóstico:** ν detecta no-linealidad con potencia total, pero se dispara ante nulos
  lineales — su prueba de surrogate **no controla el error tipo I**. Marcado como hallazgo
  grave a propósito; es una limitación conocida, no un resultado escondido.

---

## Hallazgos transversales

1. **Integridad del motor.** En las nueve pruebas, los oráculos diferenciales confirman que el
   motor congelado mide lo mismo que una referencia numpy independiente (cero exacto, o del
   orden de 1e-5). Los resultados reflejan el concepto, no un artefacto de implementación.
2. **Honestidad de reporte.** Los resultados negativos (J-ROC F2, J-SURROGATE FAIL) se reportan
   de frente, con diagnóstico. Un paquete de validación que expone sus límites es más confiable
   que uno que solo muestra aciertos.
3. **Máscaras de régimen.** Algunos criterios (V-R C1a/C1b) promedian sobre una región donde la
   métrica tiene sentido (K/Kc ≥ 1.5), lo cual es correcto y pre-registrado, pero conviene
   declararlo explícitamente en cada número y considerar también el peor caso dentro del rango.

## Reproducibilidad

Cada resultado proviene de una corrida oficial con semillas registradas, entorno declarado y
freeze del motor recomputado (todas MATCH). Ver `EVIDENCE/<PRUEBA>/manifest.json` para los
valores exactos y `EVIDENCE/INDEX.md` para el índice de corridas.
