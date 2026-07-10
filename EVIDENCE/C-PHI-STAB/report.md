# C-PHI-STAB — Estabilidad de identidad (Φ-stability · capa de calibración)

- Score bajo prueba: `_compute_phi_stability` (aporta 30 pts al SCT).
- n_canales=8 · T=200 · n_segments=10 · θ=[0, 15, 30, 45, 60, 90] · ruidos=[0.05, 0.1, 0.2, 0.4] · M=200 · tier=standard
- SNR alto = ruido mínimo = 0.05.

## Veredicto: **PASS**

| Criterio | Valor | Resultado |
|---|---|---|
| C1 estable ≥0.95 (SNR alto) | media=0.9995 (mediana=0.9995, P5=0.9994) | PASS |
| C2 monotonía θ (Kendall τ ≤ −0.9) | τ=-1.000 | PASS |
| C3 estable vs switch disjuntas | P5_est=0.999 > P95_sw=0.689 (margen +0.310) | PASS |
| C4 oráculo diferencial ≈0 | max gap = 0.0e+00 | PASS |
| C5 caracterización | predicción sin ruido + breakeven SCT | (sin compuerta) |

## C5 — Caracterización
- Φ-stability(θ) medido vs predicción sin ruido (deriva, SNR alto): θ=0°: 1.000 (sin ruido 1.000), θ=15°: 0.997 (sin ruido 0.997), θ=30°: 0.988 (sin ruido 0.989), θ=45°: 0.974 (sin ruido 0.974), θ=60°: 0.955 (sin ruido 0.955), θ=90°: 0.899 (sin ruido 0.900).
- Breakeven del SCT (aborta si SCT<40): con las otras 3 componentes aportando R pts, el umbral de Φ-stability es Φ*=(40−R)/30. R=10 → Φ*=1.000 (cruza en θ≈0°); R=15 → Φ*=0.833; R=20 → Φ*=0.667; R=25 → Φ*=0.500.
  Nota: con un dominio limpio (otras componentes altas, R≥40) Φ-stability por sí sola NO puede arrastrar el SCT bajo 40; la compuerta solo muerde si el dominio ya es débil en otros ejes.

## Figuras
- `cphistab_vs_theta` — Φ-stability vs θ por ruido + predicción sin ruido.
- `cphistab_estable_vs_switch` — distribuciones estable vs switch (P5/P95).
- `cphistab_oraculo` — Φ-stability LUMINA vs PCA numpy (identidad).
- `cphistab_aporte_sct` — aporte de 30 pts al SCT y breakeven del umbral 40.