"""
stats.py — Utilidades estadísticas para la salida de las pruebas.

bias / rmse / nrmse, IC de Wilson (proporciones), IC bootstrap (media),
Kendall tau (monotonía), tasa de acierto de signo, ajuste de ley de potencia.
Sin dependencias fuera de numpy/scipy.
"""

from __future__ import annotations
import numpy as np
from scipy import stats as sps


def bias(measured, true):
    measured = np.asarray(measured, float); true = np.asarray(true, float)
    return float(np.mean(measured - true))


def rmse(measured, true):
    measured = np.asarray(measured, float); true = np.asarray(true, float)
    return float(np.sqrt(np.mean((measured - true) ** 2)))


def nrmse(measured, true):
    true = np.asarray(true, float)
    rng = np.ptp(true)
    return float(rmse(measured, true) / rng) if rng > 0 else float("nan")


def wilson_ci(k, n, z=1.96):
    """IC de Wilson para una proporción k/n (robusto cerca de 0 y 1)."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    denom = 1 + z**2 / n
    center = (p + z**2 / (2 * n)) / denom
    half = (z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2))) / denom
    return (float(center - half), float(center + half))


def bootstrap_ci(data, stat=np.mean, n_boot=5000, alpha=0.05, seed=0):
    """IC bootstrap percentil para un estadístico escalar."""
    rng = np.random.default_rng(seed)
    data = np.asarray(data, float)
    boots = np.array([stat(rng.choice(data, size=data.size, replace=True))
                      for _ in range(n_boot)])
    lo, hi = np.percentile(boots, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(lo), float(hi)


def kendall_tau(x, y):
    """Kendall tau-b (monotonía). Devuelve (tau, p)."""
    tau, p = sps.kendalltau(x, y)
    return float(tau), float(p)


def sign_hit_rate(nu_values, true_sign):
    """Fracción de ν con el signo correcto. true_sign in {+1,-1}."""
    nu = np.asarray(nu_values, float)
    if true_sign > 0:
        k = int(np.sum(nu > 0))
    else:
        k = int(np.sum(nu < 0))
    n = nu.size
    lo, hi = wilson_ci(k, n)
    return {"rate": k / n if n else float("nan"), "k": k, "n": n, "ci": (lo, hi)}


def fit_power_law(x, y):
    """
    Ajuste log-log y ~ C * x^(-beta). Devuelve beta y R² del ajuste lineal en log-log.
    Útil para el decaimiento de dispersión finito-N (~1/sqrt(N) => beta≈0.5).
    """
    x = np.asarray(x, float); y = np.asarray(y, float)
    mask = (x > 0) & (y > 0)
    lx, ly = np.log(x[mask]), np.log(y[mask])
    slope, intercept, r, p, se = sps.linregress(lx, ly)
    return {"beta": float(-slope), "r2": float(r**2), "se": float(se)}


def detection_limit(K_grid, r_meas_by_K, floor, floor_std_by_K, z=3.0):
    """
    LOD = mínimo K donde la media de r medido supera el piso por z desviaciones:
        mean_r(K) - floor > z * floor_std(K).
    Devuelve K_LOD o None.
    """
    for K, r_arr, s in zip(K_grid, r_meas_by_K, floor_std_by_K):
        if np.mean(r_arr) - floor > z * (s if s > 0 else 1e-9):
            return float(K)
    return None
