# C-SCT — Score de Compatibilidad Técnica (SCT · capa de calibración)

- Score bajo prueba: `compute_sct` (SCT∈[0,100], aborta si <40).
- n_canales=8 · T=4000 · f0=0.01 · M=200 · tier=standard · statsmodels=sí.

## Veredicto: **PASS**

### Matriz de dominios (medias)
| Dominio | SCT | Φ/30 | r/25 | SNR/25 | estac./20 | compuerta |
|---|---|---|---|---|---|---|
| compatible | 99.4 | 30.0 | 24.4 | 25.0 | 20.0 | pasa |
| deg_phi | 78.6 | 19.2 | 22.3 | 25.0 | 12.0 | pasa |
| deg_r | 83.5 | 27.3 | 11.2 | 25.0 | 20.0 | pasa |
| deg_snr | 65.7 | 26.9 | 11.3 | 7.5 | 20.0 | pasa |
| deg_stat | 79.0 | 30.0 | 24.0 | 25.0 | 0.0 | pasa |
| severe | 35.1 | 9.0 | 20.0 | 6.0 | 0.0 | ABORTA |

### Criterios
| Criterio | Valor | Resultado |
|---|---|---|
| S1 compatible pasa (media≥80, P5≥40, no aborta) | media=99.4, P5=99.1, aborta=0% | PASS |
| S2 especificidad (caída objetivo > no-objetivo) | deg_phi:sí, deg_r:sí, deg_snr:sí, deg_stat:sí | PASS |
| S3 compuerta discrimina (P95 severo < 40 ≤ P5 compatible) | P95_sev=39.6, P5_cmp=99.1, severo aborta=97% | PASS |
| S4 oráculo (invariante + Φ/SNR/estac.) | sum_gap=1.4e-14, Φ=0e+00, SNR=0e+00, estac=0e+00 | PASS |

### S2 — Matriz de especificidad (caída de puntos vs compatible; **objetivo** en negrita)
| Brazo (objetivo) | ΔΦ | Δr | ΔSNR | Δestac. | específico |
|---|---|---|---|---|---|
| deg_phi (**phi**) | 10.8 | 2.1 | 0.0 | 8.0 | sí |
| deg_r (**r**) | 2.7 | 13.2 | 0.0 | 0.0 | sí |
| deg_snr (**snr**) | 3.1 | 13.1 | 17.5 | 0.0 | sí |
| deg_stat (**stat**) | -0.0 | 0.5 | 0.0 | 20.0 | sí |

### S4 — Caracterización: desborde SNR→r
- El brazo `deg_snr` baja SNR en 17.5 pts (su objetivo) y arrastra r en 13.1 pts: es un acoplamiento físico (un SNR muy bajo ensucia la estimación de r), no un fallo. La especificidad se mantiene porque la caída de SNR sigue siendo la mayor.

## Figuras
- `csct_componentes` — los 4 componentes por dominio.
- `csct_sct_por_dominio` — distribución del SCT por dominio y umbral de aborto.
- `csct_especificidad` — matriz de caídas (diagonal = componente objetivo).
- `csct_oraculo` — componentes LUMINA vs numpy independiente.