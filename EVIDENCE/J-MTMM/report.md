# J-MTMM — Matriz de especificidad multitrasgo-multimétodo

- Manipula un constructo a la vez; mide las 4 métricas. Efecto = |ρ de Spearman| (nivel↔métrica).
- n_canales=8 · T=1600 · M=30 · tier=standard.

## Veredicto: **PASS con hallazgos F2**

### Matriz 4×4 de |ρ|  (◆ diagonal/objetivo · ▲ estructural τ_m←r,ξ)
| manip \ métrica | r | xi | cx | tau |
|---|---|---|---|---|
| perturb_r | 0.91◆ | 0.87 | 0.00 | 0.01▲ |
| perturb_xi | 0.00 | 0.98◆ | 0.00 | 0.46▲ |
| perturb_cx | 0.00 | 0.00 | 0.84◆ | 0.00 |
| perturb_tau | 0.87 | 0.00 | 0.00 | 0.81◆ |

### Criterios
| Criterio | Valor | Resultado |
|---|---|---|
| Diagonal > 0.5 | min=0.81, media=0.89 | PASS |
| Off-diagonal discrim. < 0.2 (IC∋0) | max=0.87, flagged=2 | HALLAZGO |
| H-MTMM-1 (ν⊥r) | r→cx=0.00, cx→r=0.00 | PASS |
| Índice de especificidad | diag/off = 5.1 | — |

### Acoplamientos estructurales (reportados, no evaluados)
- perturb_r->tau: |ρ|=0.01 (IC [-0.15, 0.12])
- perturb_xi->tau: |ρ|=0.46 (IC [0.33, 0.57])

### Hallazgos F2 (off-diagonal discriminante con acoplamiento real)
- **perturb_r→xi**: |ρ|=0.87, IC [-0.91, -0.83] (excluye 0). Acoplamiento genuino entre métricas; se documenta, no se fuerza a cero.
- **perturb_tau→r**: |ρ|=0.87, IC [-0.90, -0.83] (excluye 0). Acoplamiento genuino entre métricas; se documenta, no se fuerza a cero.

## Figuras
- `jmtmm_matriz` — matriz 4×4 de |ρ| (diagonal, estructural, discriminante).
- `jmtmm_diagonal` — respuesta de cada métrica a su propia manipulación.