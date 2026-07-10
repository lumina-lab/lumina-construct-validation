# J-ROC — Detección de transición crítica · veredicto: **PASS con hallazgo F2 (ensamble no supera al EWS clásico)**

Tier **standard** · W=36 ventanas · M=100/brazo · roll_k=10 · freeze **MATCH**.

## Oráculo diferencial
- r del motor vs parámetro de orden numpy: |Δ| medio = **1.66e-05** (coinciden ⇒ la síntesis y la medición son consistentes).

## AUC (detección transition vs controles)
| indicador | AUC | IC95% |
|---|---|---|
| r(−slope) | 0.887 | [0.843, 0.928] |
| τ_m(slope) | 0.751 | [0.678, 0.821] |
| ξ(−slope) | 0.902 | [0.867, 0.933] |
| cx(slope) | 0.507 | [0.432, 0.583] |
| EWS_var(slope) | 0.877 | [0.826, 0.919] |
| EWS_ar1(slope) | 0.562 | [0.502, 0.627] |
| ENSAMBLE_LUMINA | 0.794 | [0.733, 0.850] |
| EWS_CLASICO | 0.731 | [0.669, 0.794] |

## H-ROC-1 · ensamble LUMINA vs EWS clásico (DeLong)
- AUC ensamble = **0.794** · AUC EWS clásico = **0.731** · z=1.62 · p=0.1042.
- Lead-time mediano: LUMINA (τ_m) = 0 [0,0] · clásico = 21 [17,24] ventanas.

## Youden / falsa alarma
- umbral=0.38 · sensibilidad=0.64 · especificidad global=0.91.
- especificidad en controles = **0.91** (criterio ≥ 0.8).
- por brazo: approach_stall=0.77 · noise_induced=0.98 · null=0.98.

## Criterios pre-registrados
- C1 AUC ensamble IC-inf > 0.5: **True** (IC-inf=0.733).
- C2 H-ROC-1 (DeLong o lead-time): **False** (DeLong=False, lead-time=False).
- C3 especificidad controles ≥ 0.8: **True**.
- cx/ν inerte para este banco de colapso de sincronía: **False** (esperable por ν⊥r).

## Lectura crítica
- **El ensamble (AUC 0.794) queda por debajo de su mejor canal** (ξ(−slope) = 0.902): el ensamble de pesos iguales se **diluye** (diluido=True).
- **Canales LUMINA individuales que superan al EWS clásico** (IC-inf > AUC clásico 0.731): r(−slope), ξ(−slope). O sea, la información SÍ está en las primitivas; el rezago es de la REGLA de ensamble (pesos iguales, pre-registrada para no inflar el AUC).
- **cx/ν no-discriminativo** (AUC 0.507, IC incluye 0.5: True): consistente con ν⊥r; añadirlo al ensamble lo penaliza.
- **τ_m como alarma corriente NO se dispara** (lead-time 0 vs 21 del clásico): huella práctica de F2-001 (ceguera al AR1) + F2-002 (magnitud baja).
- **De dónde viene la discriminación de LUMINA:** r y ξ detectan la **caída de nivel** de la coherencia (información de media/estado), que el EWS clásico de CSD descarta al quitar tendencia. La generalización depende de que haya caída de media antes de transiciones reales; no es un precursor de varianza/AR1 puro. Registrado como F2-006.