# V-XI — Recuperación de ξ/φ (identidad / modo dominante)

- n_canales=8 · T=200 · gaps=[1.0, 0.8, 0.6, 0.4, 0.2, 0.05] · ruidos=[0.05, 0.1, 0.2, 0.4] · M=200
- Oráculo diferencial (|ángulo LUMINA − ángulo PCA numpy|): max = 0.00e+00°

## Veredicto: **PASS**

| Criterio | Valor | Resultado |
|---|---|---|
| C1 ángulo mediano <10° (gap amplio, SNR alto) | 0.521° | PASS |
| C2 fracción bajo Wedin ≥0.90 | 1.000 (n=242) | PASS |
| C3 oráculo diferencial ≈0 | 0.0e+00° | PASS |
| C4 frontera del constructo (al ruido 0.40) | gap≈0.05 | caracterización |

## Figuras
- `vxi_recuperacion` — ángulo mediano vs SNR, por gap.
- `vxi_wedin` — sin∠ vs ||E||/gap (cota de perturbación de subespacios).
- `vxi_oraculo` — ángulo LUMINA vs PCA numpy (identidad).
- `vxi_degradacion` — pérdida de identidad al cerrarse el gap (al SNR más bajo).