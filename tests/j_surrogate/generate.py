"""
J-SURROGATE · generate.py — Nulos surrogate IAAFT + bancos de señal (ground truth, sin LUMINA).

Pregunta de la prueba (en simple): ¿la estructura que "ve" LUMINA es genuina, o es un espejismo
que aparecería en CUALQUIER señal con el mismo espectro de potencia y el mismo histograma de
amplitudes? El método surrogate (Theiler et al. 1992; Schreiber & Schmitz 1996) fabrica gemelas
"barajadas" (IAAFT) de la señal real que PRESERVAN sus propiedades lineales (espectro + distribución
de amplitudes) y DESTRUYEN la estructura no-lineal / de fase. Si la métrica sobre la real no se
distingue del ensamble surrogate, no mide estructura genuina: mide lineal.

Este archivo NO importa LUMINA. Contiene:
  - IAAFT univariado  (Schreiber & Schmitz 1996): surrogate por canal → nulo para ν (métrica
    INTRA-canal). Preserva espectro Y distribución de amplitudes por canal; destruye la
    no-linealidad intra-canal (y toda relación cruzada).
  - Surrogate multivariado de fase (Prichard & Theiler 1994): suma el MISMO campo de fase
    aleatorio a todos los canales → preserva el espectro por canal Y el espectro CRUZADO / fase
    relativa → nulo para las métricas CRUZADAS (r, ξ, τ_m). "Significativo" = estructura MÁS ALLÁ
    del acoplamiento LINEAL (auto y cruzado). El protocolo lo anticipa: "una métrica puramente
    espectral requiere un surrogate distinto".
  - Bancos de señal:
      · FPR (nulo lineal, NO debe rechazar):
          "lin_indep"  — ruido coloreado INDEPENDIENTE por canal (AR-espectral, sin cross-coupling).
          "lin_coupled"— gaussiano coloreado ACOPLADO (mezcla lineal de factores comunes → espectro
                         cruzado real). Nulo lineal DIFÍCIL: autocorrelación Y correlación cruzada.
      · Potencia (estructurado, SÍ debe rechazar):
          "kuramoto"   — sincronía no-lineal de fase (reúsa lib.generators.kuramoto_signals) → r, ξ.
          "logistic"   — dinámica caótica multicanal (reúsa lib.generators.complexity_trend) → ν.
          "csd"        — colapso de sincronía tipo pliegue (reúsa el banco J-ROC) → objetivo real.

Diseño de decisión (ver FINDINGS.md · CC-005 y el pre-registro abajo):
  - Nulo multivariado por métrica para r; univariado para ξ, ν, τ_m.
  - Estadístico = NIVEL propio de cada constructo, computado por el MOTOR (no un proxy):
    r=compute_icr; ξ=fracción de energía sobre el eje φ de LUMINA; ν=SampEn media por canal;
    τ_m=τ_m terminal sobre trayectoria de ≥5 ventanas. (Nivel, no pendiente: J-SURROGATE pregunta
    "¿el valor es estructura o artefacto lineal?", una pregunta POR REALIZACIÓN, distinta de la
    tendencia-detección de J-ROC.)
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir           # noqa: E402
from lib import generators as GEN             # noqa: E402  (kuramoto_signals, complexity_trend_signals)
import importlib.util as _ilu                 # noqa: E402

# Cargar el generador del banco J-ROC (make_trajectory) sin duplicar física CSD.
_JROC_GEN = CV / "tests" / "j_roc" / "generate.py"
_spec = _ilu.spec_from_file_location("jroc_generate", _JROC_GEN)
JROC = _ilu.module_from_spec(_spec); _spec.loader.exec_module(JROC)  # noqa: E402

# ----------------------------- parámetros globales -----------------------------
N_CH = 8                      # canales (>=3 exigido por el motor; 8 como en J-ROC)
FS = 200.0                    # Hz
F0 = 10.0                     # portadora nominal (Hz), consistente con el resto de la batería
PREREGISTERED_BASE_SEED = 20240609

FPR_FAMILIES = ["lin_indep", "lin_coupled"]        # nulos lineales (deben NO rechazar)
POWER_FAMILIES = ["kuramoto", "logistic", "csd"]   # estructurados (deben rechazar)

# ----------------------------- IAAFT -----------------------------

def iaaft_1d(x, n_iter=100, rng=None, tol=1e-8):
    """
    IAAFT univariado (Schreiber & Schmitz 1996). Devuelve UN surrogate de x que preserva
    (aprox.) el espectro de amplitud |FFT| y EXACTAMENTE la distribución de amplitudes de x.

    Idea: alterna dos proyecciones hasta converger —
      (1) imponer el espectro de amplitud objetivo (conservando las fases actuales),
      (2) imponer la distribución de amplitudes objetivo (rank-ordering).
    Al converger, el surrogate tiene el MISMO periodograma y el MISMO histograma que x, pero
    fases de Fourier revueltas (destruye no-linealidad / acoplamiento entre frecuencias).
    """
    rng = rng or np.random.default_rng()
    x = np.asarray(x, float)
    n = x.size
    amp_target = np.abs(np.fft.rfft(x))          # espectro de amplitud objetivo
    sorted_x = np.sort(x)                         # distribución de amplitudes objetivo
    # arranque: permutación aleatoria (misma distribución, fases destruidas)
    s = rng.permutation(x)
    prev_err = np.inf
    for _ in range(n_iter):
        # (1) imponer espectro de amplitud, conservar fases
        S = np.fft.rfft(s)
        phases = np.angle(S)
        s = np.fft.irfft(amp_target * np.exp(1j * phases), n=n)
        # (2) imponer distribución de amplitudes por rank-ordering
        ranks = np.argsort(np.argsort(s))
        s = sorted_x[ranks]
        # convergencia: cambio del espectro
        err = float(np.mean((np.abs(np.fft.rfft(s)) - amp_target) ** 2))
        if abs(prev_err - err) < tol * (amp_target ** 2).mean():
            break
        prev_err = err
    return s


def surrogate_multivariate(X, rng=None):
    """
    Surrogate MULTIVARIADO de fase (Prichard & Theiler 1994): a las fases ORIGINALES de Fourier
    de TODOS los canales se les suma EL MISMO campo de fase aleatorio ψ(f). Esto:
      - preserva EXACTAMENTE el espectro de potencia de cada canal (|FFT| intacto),
      - preserva EXACTAMENTE el espectro CRUZADO / la fase relativa entre canales (θ_c−θ_c'
        no cambia al sumar el mismo ψ a ambos) → conserva la sincronía LINEAL,
      - randomiza la fase COMÚN por frecuencia → destruye la estructura ENTRE frecuencias
        (donde vive la no-linealidad / el bispectro) y el bloqueo de fase no-lineal.

    Nulo apropiado para las métricas CRUZADAS (r, ξ, τ_m): si su estructura es puramente
    lineal-espectral, valor(surrogate) ≈ valor(real) y NO resulta significativa; solo rechaza si
    hay estructura de orden superior más allá del espectro (auto y cruzado) lineal.

    NOTA (propiedad conocida del surrogate FT, no IAAFT): NO impone la distribución de amplitudes
    por rank-ordering, así que la gaussianiza levemente. Es el precio de preservar el espectro
    cruzado EXACTO (la etapa de rank-ordering perturbaría la fase relativa). Por eso el oráculo
    del nulo multivariado verifica ESPECTRO (auto y cruzado), no la distribución de amplitudes;
    la distribución sí se verifica en el nulo univariado (IAAFT), usado para ν.
    """
    rng = rng or np.random.default_rng()
    X = np.asarray(X, float)                      # (n_ch, T)
    n_ch, n = X.shape
    Xf = np.fft.rfft(X, axis=1)
    amp = np.abs(Xf); theta = np.angle(Xf)
    nfreq = amp.shape[1]
    psi = rng.uniform(0, 2 * np.pi, nfreq)        # campo de fase COMÚN a todos los canales
    psi[0] = 0.0                                  # DC real
    if n % 2 == 0:
        psi[-1] = 0.0                             # Nyquist real (longitud par)
    s = np.fft.irfft(amp * np.exp(1j * (theta + psi[None, :])), n=n, axis=1)
    return s


def make_surrogates(X, n_surr, kind, base_rng):
    """
    Genera n_surr surrogates de X (n_ch, T).
      kind="uni"   -> IAAFT univariado independiente por canal (nulo para ν; preserva
                      espectro Y distribución de amplitudes por canal, destruye no-linealidad
                      intra-canal Y toda relación cruzada).
      kind="multi" -> surrogate multivariado de fase (Prichard-Theiler; nulo para r, ξ, τ_m;
                      preserva espectro por canal Y espectro cruzado, destruye estructura
                      entre-frecuencias / no-lineal).
    Devuelve arreglo (n_surr, n_ch, T).
    """
    X = np.asarray(X, float)
    n_ch, T = X.shape
    out = np.empty((n_surr, n_ch, T))
    for k in range(n_surr):
        rng = np.random.default_rng(base_rng.integers(0, 2**63 - 1))
        if kind == "uni":
            for c in range(n_ch):
                out[k, c] = iaaft_1d(X[c], rng=rng)
        elif kind == "multi":
            out[k] = surrogate_multivariate(X, rng=rng)
        else:
            raise ValueError(kind)
    return out


# ----------------------------- bancos de señal -----------------------------

def _colored_noise_1d(T, beta, rng):
    """Ruido coloreado 1-D con espectro de potencia ∝ f^{-beta} (0=blanco,1=rosa,2=browniano).
    Gaussiano puro (LINEAL, sin no-linealidad): base honesta del nulo lineal."""
    freqs = np.fft.rfftfreq(T, d=1.0 / FS)
    scale = np.ones_like(freqs)
    scale[1:] = freqs[1:] ** (-beta / 2.0)
    ph = rng.uniform(0, 2 * np.pi, size=freqs.size)
    spec = scale * np.exp(1j * ph)
    spec[0] = 0.0
    x = np.fft.irfft(spec, n=T)
    return x / (x.std() + 1e-12)


def signal_lin_indep(T, seed):
    """Nulo lineal: ruido coloreado INDEPENDIENTE por canal (sin acoplamiento cruzado).
    Espectro no-plano (autocorrelación real) pero sin estructura no-lineal ni cross-coupling."""
    rng = np.random.default_rng(seed)
    betas = rng.uniform(0.5, 1.5, size=N_CH)      # mezcla rosa/browniano por canal
    X = np.vstack([_colored_noise_1d(T, b, rng) for b in betas])
    return np.ascontiguousarray(X, dtype=np.float64)


def signal_lin_coupled(T, seed, n_factors=2):
    """Nulo lineal DIFÍCIL: gaussiano coloreado ACOPLADO. Cada canal = mezcla lineal de pocos
    factores coloreados comunes + ruido propio. Tiene autocorrelación Y correlación cruzada
    lineal (espectro cruzado real), pero NINGUNA estructura no-lineal. Es el nulo que separa
    'falso positivo por autocorrelación' de 'falso positivo por acoplamiento lineal de fase'
    (crítico para r bajo el nulo multivariado)."""
    rng = np.random.default_rng(seed)
    factors = np.vstack([_colored_noise_1d(T, rng.uniform(0.5, 1.5), rng) for _ in range(n_factors)])
    W = rng.standard_normal((N_CH, n_factors))    # cargas lineales
    idio = 0.4
    X = W @ factors + idio * np.vstack([_colored_noise_1d(T, rng.uniform(0.5, 1.5), rng)
                                        for _ in range(N_CH)])
    X = (X - X.mean(axis=1, keepdims=True)) / (X.std(axis=1, keepdims=True) + 1e-12)
    return np.ascontiguousarray(X, dtype=np.float64)


def signal_kuramoto(T, seed):
    """Estructurado: sincronía no-lineal de fase (Kuramoto). Reúsa el generador de V-R.
    Estructura genuina para r y ξ. K en régimen parcialmente sincronizado (K~2.5·Kc)."""
    gamma = 2 * np.pi * 0.3
    Kc = 2.0 * gamma
    t_meas = T / FS
    d = GEN.kuramoto_signals(N_CH, K=2.5 * Kc, gamma=gamma, carrier=2 * np.pi * F0,
                             fs=FS, t_transient=10.0, t_measure=t_meas, seed=seed)
    sig = d["signals"][:, :T]
    return np.ascontiguousarray(sig, dtype=np.float64)


def signal_logistic(T, seed):
    """Estructurado: dinámica caótica multicanal (mapa logístico, a=3.9). Reúsa complexity_trend.
    Estructura NO-LINEAL genuina para ν (SampEn distingue caos de su surrogate lineal: Theiler 92).
    Se re-muestrea a la portadora vía interpolación suave para respetar la banda del motor."""
    d = GEN.complexity_trend_signals("flat", n_windows=1, window_len=T, n_channels=N_CH,
                                     a_flat=3.9, noise=0.0, seed=seed)
    sig = d["windows"][0][:, :T]
    return np.ascontiguousarray(sig, dtype=np.float64)


def signal_csd(T, seed):
    """Estructurado: colapso de sincronía tipo pliegue (banco J-ROC 'transition'). Objetivo real
    del instrumento. Se toma la trayectoria y se recorta a T muestras."""
    W = max(6, T // JROC.WINDOW_LEN)
    sig, rho, label, tip = JROC.make_trajectory("transition", W, N_CH, seed)
    return np.ascontiguousarray(sig[:, :T], dtype=np.float64)


SIGNAL_FUNCS = {
    "lin_indep": signal_lin_indep, "lin_coupled": signal_lin_coupled,
    "kuramoto": signal_kuramoto, "logistic": signal_logistic, "csd": signal_csd,
}

# ----------------------------- pre-registro -----------------------------

PREREGISTERED_CRITERIA = {
    "nulo": "Surrogate por métrica según su dominio (ver CC-005): MULTIVARIADO de fase "
            "(Prichard-Theiler, preserva espectro cruzado) para las métricas CRUZADAS r, ξ, τ_m; "
            "IAAFT univariado (canal a canal, preserva amplitud+espectro por canal) para la métrica "
            "INTRA-canal ν. 199 surrogates/serie → resolución de p = 1/200 = 0.005 (bilateral).",
    "estadistico": "NIVEL propio del constructo, computado por el motor: r=compute_icr(serie); "
                   "ξ=fracción de energía sobre el eje φ de LUMINA (‖φᵀX_c‖²/‖X_c‖²); "
                   "ν=media de SampEn por canal (compute_complexity_multichannel); "
                   "τ_m=τ_m terminal sobre trayectoria de ≥5 ventanas. p bilateral por percentil "
                   "del valor real en el ensamble surrogate (rank-based, corrección +1).",
    "FPR": "Sobre nulos LINEALES (lin_indep + lin_coupled) la tasa de rechazo (p<0.05) debe estar "
           "CONTROLADA: IC de Wilson que incluye α=0.05, o límite superior < 0.075. Rechazar el "
           "nulo lineal es HALLAZGO GRAVE. Gate primario de la prueba.",
    "potencia": "Sobre estructurados, potencia = fracción de rechazos. ν sobre 'logistic' (test "
                "canónico de no-linealidad intra-canal) debe dar potencia ALTA (≥0.80). r, ξ y τ_m "
                "bajo el nulo MULTIVARIADO se reportan como CARACTERIZACIÓN: como el surrogate "
                "preserva el espectro cruzado, potencia baja = la estructura es lineal-espectral "
                "(esperado; el protocolo lo anticipa para r). τ_m además esperado bajo por "
                "F2-001/002/003.",
    "oraculo": "2º cómputo independiente por tipo de nulo. UNIVARIADO (ν): verifica que preserva "
               "(a) periodograma (corr real vs surrogate ≥0.99) y (b) distribución de amplitudes "
               "(|amp ordenada real−surrogate|máx <1e-6). MULTIVARIADO (r,ξ,τ_m): verifica que "
               "preserva (a) periodograma por canal (≥0.99) y (b) el espectro CRUZADO / coherencia "
               "media entre canales (|Δcoherencia|máx <1e-3). Si el surrogate no preserva lo lineal "
               "que debe, el nulo es inválido.",
    "veredicto": "PASS si el FPR está controlado para las 4 métricas en AMBOS nulos lineales Y la "
                 "potencia de ν sobre 'logistic' ≥ 0.80. Lo demás es caracterización. Un FPR "
                 "descontrolado en ruido lineal ⇒ FAIL (hallazgo grave).",
    "limite": "IAAFT preserva el espectro; por eso r usa un surrogate multivariado distinto. No "
              "cubre no-estacionariedad fuerte dentro de la serie ni surrogates de mayor orden "
              "(bispectro). Todo sintético: no afirma nada sobre sistemas reales.",
}


def build_design(tier="standard"):
    common = {
        "test_id": "J-SURROGATE", "family": "J (conjunta)",
        "n_channels": N_CH, "fs": FS, "f0": F0,
        "fpr_families": FPR_FAMILIES, "power_families": POWER_FAMILIES,
        "base_seed": PREREGISTERED_BASE_SEED,
        "seed_rule": "seed = SeedSequence([base_seed, family_idx, rep]).generate_state(1)[0]",
        "ground_truth": "nulo lineal (sin no-linealidad) vs estructurado (no-lineal/fase). "
                        "IAAFT preserva espectro+amplitudes por construcción (verificado por oráculo).",
        "measurement": "por serie: r=compute_icr∘extract_phases; ξ=frac. energía sobre compute_phi; "
                       "ν=compute_complexity_multichannel; τ_m=compute_tau_membrane terminal "
                       "(trayectoria de ventanas). Surrogates IAAFT uni/multi por métrica.",
        "preregistered_criteria": PREREGISTERED_CRITERIA,
    }
    if tier == "quick":
        cfg = {"tier": "quick", "n_surr": 19, "n_null_per_family": 30,
               "n_struct_per_family": 20, "T": 768, "n_windows": 6, "window_len": 128}
    elif tier == "full":
        cfg = {"tier": "full", "n_surr": 199, "n_null_per_family": 1000,
               "n_struct_per_family": 400, "T": 1024, "n_windows": 8, "window_len": 128}
    else:
        cfg = {"tier": "standard", "n_surr": 199, "n_null_per_family": 500,
               "n_struct_per_family": 200, "T": 768, "n_windows": 6, "window_len": 128}
    common.update(cfg)
    return common


def series_seed(base_seed, family, rep):
    idx = (FPR_FAMILIES + POWER_FAMILIES).index(family)
    return int(np.random.SeedSequence([base_seed, idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("J-SURROGATE")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
