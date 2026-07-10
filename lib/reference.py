"""
reference.py — Implementaciones de referencia INDEPENDIENTES del motor.

No importan LUMINA: sirven como segundo método (validez convergente). En V-NU,
la tendencia de MSE (entropía multiescala, Costa–Goldberger–Peng) es el método
convergente contra el que se contrasta ν.

  - sampen(x, m, r_factor)                : SampEn estándar (numpy puro)
  - mse_curve(x, scales, m, r_factor)     : SampEn por escala (coarse-grain no solapado)
  - mse_summary_multichannel(sig, scales) : resumen MSE por ventana (media canales×escalas)
"""
from __future__ import annotations
import numpy as np


def sampen(x, m=2, r_factor=0.2):
    """Sample Entropy (Richman & Moorman 2000), implementación independiente."""
    x = np.asarray(x, float)
    N = x.size
    if N < m + 2 or x.std() < 1e-12:
        return 0.0
    r = r_factor * x.std()

    def count(mm):
        templ = np.array([x[i:i + mm] for i in range(N - mm + 1)])
        tot = 0
        for i in range(len(templ)):
            d = np.max(np.abs(templ - templ[i]), axis=1)
            tot += int(np.sum(d <= r) - 1)  # excluye auto-coincidencia
        return tot

    B = count(m)
    A = count(m + 1)
    if B <= 0 or A <= 0:
        return 0.0
    return float(-np.log(A / B))


def coarse_grain(x, scale):
    """Promedio no solapado a la escala dada (Costa et al.)."""
    x = np.asarray(x, float)
    n = (x.size // scale) * scale
    if n < scale:
        return x[:0]
    return x[:n].reshape(-1, scale).mean(axis=1)


def mse_curve(x, scales, m=2, r_factor=0.2):
    """SampEn en cada escala 1..scales (entropía multiescala de una señal)."""
    out = []
    for s in range(1, scales + 1):
        cg = coarse_grain(x, s)
        out.append(sampen(cg, m=m, r_factor=r_factor) if cg.size >= m + 2 else 0.0)
    return np.array(out)


def mse_summary_multichannel(signals, scales=5, m=2, r_factor=0.2):
    """
    Resumen MSE por ventana: media (sobre canales y escalas) de la SampEn multiescala.
    Es el escalar de complejidad del método convergente, análogo a la complejidad de LUMINA.
    """
    sig = np.asarray(signals, float)
    if sig.ndim == 1:
        sig = sig[np.newaxis, :]
    per_channel = [mse_curve(row, scales, m, r_factor).mean() for row in sig]
    return float(np.mean(per_channel))
