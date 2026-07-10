"""
generators.py — Generadores sintéticos de respuesta conocida.

Cada generador produce datos cuya VERDAD por construcción se conoce, para
contrastar contra las métricas de LUMINA. No depende de LUMINA: es ground truth.

Contenido:
  - kuramoto_signals(...)  -> señales cos(theta_i(t)) + verdad de orden (V-R)
  - mean_field_r_star(...) -> r* = sqrt(1 - Kc/K) (anclaje teórico de Kuramoto)
  - order_parameter(...)   -> parámetro de orden a partir de fases (oráculo diferencial)
  - logistic_series(...)   -> mapa logístico con parámetro a (control de complejidad, V-NU)
  - complexity_trend_signals(...) -> ventanas con tendencia de complejidad impuesta (V-NU)
"""

from __future__ import annotations
import numpy as np


# ---------------------------------------------------------------------------
# Kuramoto (V-R)
# ---------------------------------------------------------------------------

def sample_lorentzian_frequencies(n, gamma, carrier, rng, trunc=5.0):
    """
    Frecuencias naturales omega_i = carrier + delta_i, con delta_i ~ Cauchy(0, gamma)
    (lorentziana, HWHM = gamma, en rad/s). Se trunca |delta| <= trunc*gamma para
    mantener la señal en banda estrecha alrededor del carrier (Hilbert fiable) y por
    debajo de Nyquist. La truncación desplaza levemente el Kc efectivo: por eso el
    ground truth operativo es el parámetro de orden de las FASES VERDADERAS del
    integrador (order_parameter sobre theta), y r* es el anclaje teórico idealizado.

    Kc teórico (lorentziana no truncada) = 2*gamma.
    """
    deltas = rng.standard_cauchy(n) * gamma
    lim = trunc * gamma
    # re-muestrear la cola que excede el truncado
    while np.any(np.abs(deltas) > lim):
        mask = np.abs(deltas) > lim
        deltas[mask] = rng.standard_cauchy(mask.sum()) * gamma
    return carrier + deltas


def kuramoto_signals(
    n, K, gamma=2 * np.pi * 0.3, carrier=2 * np.pi * 10.0,
    fs=200.0, t_transient=20.0, t_measure=20.0, seed=0,
):
    """
    Integra Kuramoto de n osciladores (forma de campo medio, O(n) por paso, RK4) y
    devuelve las señales x_i(t) = cos(theta_i(t)) de la ventana de medición, más la
    verdad por construcción.

    dtheta_i/dt = omega_i + K * R * sin(psi - theta_i),  (R, psi) = parámetro de orden.

    Retorna dict:
        signals      : (n, T) señales cos(theta) en la ventana de medición
        theta_meas   : (n, T) fases verdaderas en la ventana (para el oráculo diferencial)
        fs           : frecuencia de muestreo
        Kc           : 2*gamma (umbral teórico)
        r_star       : sqrt(1 - Kc/K) si K>Kc, si no 0  (anclaje teórico)
        r_truephase  : parámetro de orden sobre theta_meas (ground truth operativo finito-N)
    """
    rng = np.random.default_rng(seed)
    omega = sample_lorentzian_frequencies(n, gamma, carrier, rng)
    theta = rng.uniform(0, 2 * np.pi, n)
    dt = 1.0 / fs
    n_trans = int(round(t_transient * fs))
    n_meas = int(round(t_measure * fs))

    def rhs(th):
        z = np.mean(np.exp(1j * th))
        R, psi = np.abs(z), np.angle(z)
        return omega + K * R * np.sin(psi - th)

    # transitorio (sin guardar)
    for _ in range(n_trans):
        k1 = rhs(theta)
        k2 = rhs(theta + 0.5 * dt * k1)
        k3 = rhs(theta + 0.5 * dt * k2)
        k4 = rhs(theta + dt * k3)
        theta = theta + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

    # ventana de medición (guardando theta)
    theta_meas = np.empty((n, n_meas))
    for j in range(n_meas):
        theta_meas[:, j] = theta
        k1 = rhs(theta)
        k2 = rhs(theta + 0.5 * dt * k1)
        k3 = rhs(theta + 0.5 * dt * k2)
        k4 = rhs(theta + dt * k3)
        theta = theta + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)

    signals = np.cos(theta_meas)
    Kc = 2.0 * gamma
    r_star = float(np.sqrt(1.0 - Kc / K)) if K > Kc else 0.0
    r_truephase = order_parameter(theta_meas)
    return {
        "signals": signals, "theta_meas": theta_meas, "fs": fs,
        "Kc": Kc, "r_star": r_star, "r_truephase": r_truephase,
    }


def mean_field_r_star(K, gamma=2 * np.pi * 0.3):
    """r* = sqrt(1 - Kc/K), Kc = 2*gamma (lorentziana). 0 por debajo del umbral."""
    Kc = 2.0 * gamma
    return float(np.sqrt(1.0 - Kc / K)) if K > Kc else 0.0


def order_parameter(phases):
    """
    Parámetro de orden de Kuramoto por timestep, promediado en tiempo, calculado de
    forma INDEPENDIENTE de LUMINA (oráculo diferencial):
        R(t) = |mean_i exp(i*phase_i(t))| ;  r = mean_t R(t)
    phases: (n, T).
    """
    phases = np.asarray(phases, dtype=np.float64)
    R_t = np.abs(np.mean(np.exp(1j * phases), axis=0))
    return float(np.mean(R_t))


# ---------------------------------------------------------------------------
# Mapa logístico / tendencia de complejidad (V-NU)
# ---------------------------------------------------------------------------

def logistic_series(a, length, x0=0.5, burn=200):
    """Serie del mapa logístico x_{t+1} = a x_t (1 - x_t). 'burn' descarta el transitorio."""
    x = x0
    for _ in range(burn):
        x = a * x * (1.0 - x)
    out = np.empty(length)
    for t in range(length):
        x = a * x * (1.0 - x)
        out[t] = x
    return out


def complexity_trend_signals(
    direction, n_windows, window_len, n_channels=3,
    a_start=3.2, a_end=3.9, noise=0.0, seed=0, a_flat=3.7,
):
    """
    Genera una secuencia de ventanas con una TENDENCIA DE COMPLEJIDAD impuesta y conocida,
    barriendo el parámetro 'a' del mapa logístico (más alto = más caótico = más complejo).

    direction:
        "up"      -> a de a_start a a_end (complejidad sube; signo verdadero ν = +1)
        "down"    -> a de a_end a a_start (complejidad baja; signo verdadero ν = -1)
        "flat"    -> a constante = a_flat (nulo ESTACIONARIO no degenerado; signo ν = 0).
                     a_flat se fija en régimen caótico (def. 3.7) para que la entropía sea
                     alta y fluctúe ventana a ventana: un nulo realista, no una ventana
                     periódica de entropía ~0 (que daría ν idénticamente 0).
        "nonmono" -> a sube y luego baja (no monótona; sin signo verdadero definido)

    Retorna dict:
        windows   : lista de (n_channels, window_len) — una por ventana de observación
        a_values  : el parámetro a impuesto en cada ventana (la trayectoria de complejidad)
        true_sign : +1 / -1 / 0 / None  (verdad por construcción)
    """
    rng = np.random.default_rng(seed)
    if direction == "up":
        a_vals = np.linspace(a_start, a_end, n_windows); true_sign = +1
    elif direction == "down":
        a_vals = np.linspace(a_end, a_start, n_windows); true_sign = -1
    elif direction == "flat":
        a_vals = np.full(n_windows, a_flat); true_sign = 0
    elif direction == "nonmono":
        half = n_windows // 2
        a_vals = np.concatenate([
            np.linspace(a_start, a_end, half),
            np.linspace(a_end, a_start, n_windows - half),
        ]); true_sign = None
    else:
        raise ValueError(f"direction desconocida: {direction}")

    windows = []
    for a in a_vals:
        chans = []
        for c in range(n_channels):
            s = logistic_series(a, window_len, x0=rng.uniform(0.1, 0.9))
            if noise > 0:
                s = s + rng.normal(0, noise, size=s.shape)
            chans.append(s)
        windows.append(np.vstack(chans))
    return {"windows": windows, "a_values": a_vals, "true_sign": true_sign}
