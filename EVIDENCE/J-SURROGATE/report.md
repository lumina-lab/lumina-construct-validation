# J-SURROGATE — Nulo por datos surrogate (IAAFT) · veredicto: **FAIL (FPR descontrolado en nulo lineal — hallazgo grave)**

Tier **standard** · 199 surrogates/serie · 500 nulas/familia · 200 estructuradas/familia · freeze **MATCH**.

## Qué prueba (en simple)
¿La estructura que ve LUMINA es genuina o un artefacto del espectro/autocorrelación lineal? Se contrasta cada métrica sobre la señal real contra un ensamble de gemelas IAAFT que preservan espectro y amplitudes pero destruyen la estructura no-lineal/de fase. Nulo MULTIVARIADO para r (preserva fase cruzada), univariado para ξ, ν, τ_m.

## Oráculo diferencial (¿el surrogate preserva lo lineal que debe?)
- Multivariado (r,ξ,τ_m) — espectro por canal mín **1.00000** (≥0.99) · |Δcoherencia cruzada| máx **5.55e-16** (<1e-3).
- Univariado (ν) — espectro por canal mín **0.99938** (≥0.99) · |amp ordenada real−surr| máx **0.00e+00** (<1e-6).
- Oráculo: **OK**.

## FPR — falsos positivos sobre nulos lineales (gate primario)
| métrica | lin_indep | lin_coupled | agrupado | IC95% agrupado | controlado |
|---|---|---|---|---|---|
| r (sincronía) | 0.040 | 0.050 | 0.045 | [0.034, 0.060] | sí |
| ξ (identidad/modo) | 0.032 | 0.032 | 0.032 | [0.023, 0.045] | sí |
| ν (complejidad) | 0.554 | 0.338 | 0.446 | [0.415, 0.477] | NO |
| τ_m (tensión) | 0.036 | 0.036 | 0.036 | [0.026, 0.049] | sí |

## Potencia sobre estructurados
| métrica | kuramoto | logistic | csd |
|---|---|---|---|
| r (sincronía) | 0.330 | 1.000 | 0.060 |
| ξ (identidad/modo) | 0.010 | 0.065 | 0.015 |
| ν (complejidad) | 1.000 | 1.000 | 1.000 |
| τ_m (tensión) | 0.055 | 0.045 | 0.005 |

## Lectura crítica (caracterización, no fallo)
- **r bajo nulo multivariado**: potencia sobre kuramoto = **0.330**. Baja ESPERADA: la sincronía de r es lineal-espectral (la fase cruzada la preserva el surrogate). Confirma el límite del protocolo — r requiere un surrogate distinto — y NO es un defecto del motor.
- **τ_m**: potencia sobre csd = **0.005**, consistente con F2-001/002/003.
- **ν sobre logistic** (test canónico de no-linealidad): potencia = **1.000** (umbral 0.8).

## Criterios pre-registrados
- **C1 (gate)** FPR controlado en las 4 métricas y ambos nulos lineales: **NO**.
- **C2** potencia de ν sobre logistic ≥ 0.8: **PASA**.
- **Oráculo** espectro+amplitudes preservados: **PASA**.

**Veredicto: FAIL (FPR descontrolado en nulo lineal — hallazgo grave).**

## Límite
IAAFT preserva el espectro (por eso r usa surrogate multivariado). No cubre no-estacionariedad fuerte intra-serie ni surrogates de mayor orden (bispectro). Todo sintético: no autoriza afirmación alguna sobre sistemas reales.