# V-R — Recuperación de r (cohesión / sincronización)

- Réplicas M/celda: **100** · N: [50, 100, 300, 1000] · 20 puntos K/Kc · Kc=3.7699
- Oráculo diferencial (|compute_icr − orden numpy|): max = 0.00e+00

## Veredicto: **PASS**

| Criterio | Valor | Resultado |
|---|---|---|
| C1a trueness \|r_LUMINA−r_truephase\|<0.02 | 3.06e-05 | PASS |
| C1b r_truephase−r* por N (generador) | {'50': 0.11534460785856418, '100': 0.11689267192998498, '300': 0.11688717255806068, '1000': 0.1167287506302747} | caracterización |
| C2 Kendall τ>0.95 | 1.0000 (p=8.2e-19) | PASS |
| C3 LOD/Kc∈[1.0,1.5] | 1.1111111111111112 | PASS |
| C4 β∈[0.4,0.6] (piso ~N^−β) | 0.489 (R²=1.00) | PASS |

## Figuras
- `vr_recuperacion` — r_LUMINA vs r* por N, con bandas IC y piso 1/√N.
- `vr_descomposicion_error` — sesgo finito-N vs sesgo Hilbert vs total.
- `vr_aislamiento_hilbert` — r_LUMINA vs r_truephase (identidad).
- `vr_piso_finitoN` — piso incoherente ~ N^(−β) en log-log.