# V-NU — Recuperación de ν (vitalidad / dirección de complejidad)

- Brazos: ['up', 'down', 'flat', 'nonmono'] · ruidos: [0.0, 0.05, 0.1] · M=120 (nulo M=400)

## Veredicto: **PASS**

| Criterio | Valor | Resultado |
|---|---|---|
| C1 acierto signo ≥0.95 (ruido=0) | up=1.000, down=1.000 | PASS |
| C2 Spearman ρ≥0.7 | 0.914 (p=2.9e-284) | PASS |
| C3 falsa tendencia ≤0.05 | 0.048 (sep=40.4×SD) | PASS |
| C4 no-monótono (frac signo) | pos=0.50, neg=0.50 | caracterización |

## Figuras
- `vnu_distribucion_nu` — ν por brazo (up>0, down<0, flat≈0).
- `vnu_convergente` — ν vs tendencia-MSE (método independiente).
- `vnu_acierto_signo` — acierto de signo vs ruido con IC de Wilson.
- `vnu_nulo` — distribución nula y separación respecto a brazos monótonos.