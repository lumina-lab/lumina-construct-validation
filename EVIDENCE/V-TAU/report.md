# V-TAU — Recuperación de τ_m (tensión / proximidad a transición)

- Brazos: ['csd', 'ar1_only', 'null'] · n_windows=60 · M=200 · ventana EWS=20
- τ_m máximo observado: 0.178 (de un rango posible [0, 1.5])

## Veredicto: **PASS** (pasa los criterios, con hallazgos F2 documentados abajo)

| Criterio | Valor | Resultado |
|---|---|---|
| C1 monotonía ensemble en CSD (Kendall τ >0.8) | 0.954 (Δτ_m=+0.0129) | PASS |
| C2 C1 portador (ρ C1↔var; otros) | ρ_C1=0.969; C2=0.00,C3=0.00,C4=0.00 | PASS |
| C3 nulo plano (Δτ_m nulo ≪ Δτ_m CSD) | Δ_nulo=-0.0017 vs Δ_CSD=+0.0129 | PASS |

## Caracterización — detección por trayectoria individual
- AUC (CSD vs nulo, por la tendencia de cada trayectoria) = **0.597**; Kendall mediano por réplica: CSD=0.167, nulo=-0.012.
  La media del ensamble sube limpio, pero **una sola trayectoria de τ_m apenas distingue** el acercamiento del nulo (AUC ≈ 0.6): es el CV de 20 puntos, muy ruidoso.

## Hallazgo F2 — H-VC-τ (sin término AR1)
- En el brazo **ar1_only** la autocorrelación verdadera sube hasta ≈1 (ρ(ventana,AR1)=1.00),
  pero τ_m NO sube: cambia Δ=-0.0043 (frente a +0.0129 del CSD) — de hecho baja levemente,
  porque la varianza muestral en ventana corta se deprime con autocorrelación alta. Un EWS clásico
  (que usa AR1) dispararía; τ_m no, porque su algoritmo no incluye término AR1.
- Además, τ_m máximo = 0.178 ≪ umbral típico 0.4: confirma la baja magnitud documentada (F-03).
  Nada de esto modifica el motor congelado: son observaciones de validez de constructo (→F2).

## Figuras
- `vtau_trayectoria` — τ_m por régimen.
- `vtau_componentes` — descomposición: sólo C1 responde al CSD.
- `vtau_c1_varianza` — C1 vs varianza independiente (convergente).
- `vtau_hallazgo_ar1` — AR1 sube, τ_m no (H-VC-τ).