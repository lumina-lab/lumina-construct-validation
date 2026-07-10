"""
J-ROC · generate.py — Baterías de transición crítica (ground truth, sin LUMINA).

Prueba del INSTRUMENTO como detector de transiciones críticas. Se generan trayectorias
multicanal cuya coherencia por ventana ρ_w sigue un modelo de *critical slowing down* (CSD)
canónico de pliegue (saddle-node): la tasa de retorno κ=2√μ→0 al acercarse (μ→0), de modo que
las fluctuaciones del parámetro de orden crecen en VARIANZA y en AUTOCORRELACIÓN (AR1). Es la
misma física CSD de V-TAU (φ_w = exp(−2√μ_w)), pero aquí se sintetizan SEÑALES multicanal
(no una serie 1-D) para poder medir las 4 métricas del motor sobre datos reales.

Cuatro brazos (ground truth por construcción):
  - "transition"    (POSITIVO): μ rampa μ_hi→~0; sube varianza Y AR1 (CSD real) + leve caída de
                    la coherencia media; TIPPING al final (ventana W). Debe detectarse.
  - "approach_stall"(NEGATIVO): μ rampa μ_hi→μ_stall (>0) y se detiene; CSD parcial, SIN tipping.
                    El control "se acerca pero no transiciona" (la literatura advierte que los
                    EWS pueden no distinguirlo).
  - "noise_induced" (NEGATIVO): μ fijo ALTO (resiliente, φ bajo constante); un golpe de ruido raro
                    produce un salto abrupto de nivel en una ventana w* SIN precursor CSD. Un buen
                    detector NO debe dispararse temprano aquí (transición sin pérdida de resiliencia).
  - "null"          (NEGATIVO): estacionario, lejos de la bifurcación. Control de falsos positivos.

Síntesis coherencia→señal: en la ventana w, cada canal i tiene una dispersión de fase estática
σ_φ(w)·b_i con σ_φ(w)=√(−2 ln ρ_w) (normal envuelta → parámetro de orden ≈ exp(−σ²/2) = ρ_w).
Las cargas a_i (eje/identidad) quedan fijas: al crecer la dispersión, ξ deriva (mecanismo F2-004),
lo cual es realista. Autocontenido: NO importa LUMINA, NO modifica lib/.
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402

N_DEFAULT, FS, F0, WINDOW_LEN = 8, 200.0, 10.0, 256
PREREGISTERED_BASE_SEED = 20240607
ARMS = ["transition", "approach_stall", "noise_induced", "null"]
POSITIVE = {"transition": 1, "approach_stall": 0, "noise_induced": 0, "null": 0}

# Física CSD / niveles (calibrados en humo)
RHO_BASE = 0.86        # coherencia basal (sistema resiliente)
PHI_LO = 0.20          # AR1 basal (resiliente, lejos de la bifurcación)
PHI_HI = 0.82          # AR1 al borde del pliegue (transition): resolvable en ventana rodante
PHI_STALL = 0.55       # AR1 tope del control que se acerca pero no cruza (CSD parcial)
SIGMA0 = 0.015         # escala basal del ruido sobre ρ
VAR_GAIN_TRANS = 3.5   # envolvente: std sube (1+3.5)× en transition → varianza ~20×
VAR_GAIN_STALL = 1.0   # envolvente parcial en approach_stall → varianza ~4×
DRIFT_TRANS = 0.10     # caída media pre-tip (transition) — secundaria a la subida de varianza/AR1
DRIFT_STALL = 0.04     # caída parcial (approach_stall)
NOISE_AMP = 0.03       # ruido de medición por muestra
RHO_FLOOR, RHO_CEIL = 0.06, 0.985


def _phi_ramp(W, phi_lo, phi_hi, expo=0.6):
    """φ_w concavo: sube pronto y se sostiene alto."""
    frac = (np.arange(W) / max(W - 1, 1)) ** expo
    return phi_lo + (phi_hi - phi_lo) * frac


def _unit_ar1(W, phi, rng, burn=80):
    """AR(1) de varianza ~unitaria con φ variable: u_w = φ_w u_{w-1} + √(1−φ_w²) ε.
    Desacopla la AUTOCORRELACIÓN (φ) de la VARIANZA (envolvente externa)."""
    u = 0.0
    for _ in range(burn):
        u = phi[0] * u + np.sqrt(1 - phi[0] ** 2) * rng.standard_normal()
    out = np.empty(W)
    for w in range(W):
        u = phi[w] * u + np.sqrt(1 - phi[w] ** 2) * rng.standard_normal()
        out[w] = u
    return out


def _rho_series(arm, W, rng):
    """Serie de coherencia por ventana ρ_w (W,) con estructura CSD por brazo + su tip index.

    CSD = subida CONJUNTA de varianza y autocorrelación al acercarse al pliegue. Se construye
    con un AR(1) de varianza unitaria (autocorrelación φ_w creciente) modulado por una envolvente
    de desviación estándar creciente env_w. Ambas señales de alerta suben, como en la teoría
    (Scheffer 2009; Dakos 2008). El AR(1) con φ variable NO alcanza por sí solo su varianza
    estacionaria en W~30 ventanas (defecto detectado en calibración); la envolvente lo corrige.
    """
    frac = np.arange(W) / max(W - 1, 1)
    if arm == "transition":
        phi = _phi_ramp(W, PHI_LO, PHI_HI)                 # AR1 0.20→0.96
        env = SIGMA0 * (1.0 + VAR_GAIN_TRANS * frac)       # std sube ~4.5× → varianza ~20×
        base = RHO_BASE - DRIFT_TRANS * frac
        tip = W
    elif arm == "approach_stall":
        phi = _phi_ramp(W, PHI_LO, PHI_STALL)              # AR1 parcial 0.20→0.58
        env = SIGMA0 * (1.0 + VAR_GAIN_STALL * frac)       # varianza sube ~4× (parcial)
        base = RHO_BASE - DRIFT_STALL * frac
        tip = -1
    elif arm == "noise_induced":
        phi = np.full(W, PHI_LO)                            # resiliente: sin CSD, sin precursor
        env = np.full(W, SIGMA0)                            # varianza plana
        base = np.full(W, RHO_BASE)
        tip = W                                             # tip inducido por ruido en el borde:
        #  la ventana observada [0,W) es plana → un buen detector NO debe alertar (sin CSD previo).
    else:  # null
        phi = np.full(W, PHI_LO)
        env = np.full(W, SIGMA0)
        base = np.full(W, RHO_BASE)
        tip = -1
    delta = env * _unit_ar1(W, phi, rng)
    rho = np.clip(base + delta, RHO_FLOOR, RHO_CEIL)
    return rho, tip


def make_trajectory(arm, W, n, seed):
    """Genera (signals (n, W*WINDOW_LEN), rho_w (W,), label, tip_window) para un brazo."""
    rng = np.random.default_rng(seed)
    # Base fija de la trayectoria: eje de carga a_i (identidad) y patrón de dispersión b_i.
    a = np.abs(rng.standard_normal(n)) + 0.3            # cargas positivas
    b = rng.standard_normal(n); b = b - b.mean()        # patrón de dispersión (media 0)
    rho, tip = _rho_series(arm, W, rng)
    T = W * WINDOW_LEN
    t = np.arange(T) / FS
    sig = np.empty((n, T))
    for w in range(W):
        sl = slice(w * WINDOW_LEN, (w + 1) * WINDOW_LEN)
        sigma_phi = np.sqrt(max(-2.0 * np.log(rho[w]), 1e-6))
        psi = sigma_phi * b                              # dispersión de fase de la ventana
        for i in range(n):
            sig[i, sl] = a[i] * np.cos(2 * np.pi * F0 * t[sl] + psi[i])
    sig = sig + NOISE_AMP * rng.standard_normal((n, T))
    return np.ascontiguousarray(sig, dtype=np.float64), rho, POSITIVE[arm], tip


PREREGISTERED_CRITERIA = {
    "auc_ensemble": "AUC del ensamble LUMINA con IC inferior (bootstrap) > 0.5.",
    "H_ROC_1": "AUC(ensamble) ≥ AUC(EWS clásico var+AR1) por prueba de DeLong (p<0.05) O "
               "lead-time mediano mayor con IC disjunto. Si el ensamble NO supera al EWS clásico, "
               "es HALLAZGO (F2), no fallo (cuantifica la implicación de F2-001: τ_m es ciego al AR1).",
    "falsa_alarma": "Especificidad en el umbral de Youden ≥ 0.80 en el conjunto de controles "
                    "(approach_stall + noise_induced + null).",
    "oraculo": "El AR1 y la varianza del EWS clásico se recomputan por un 2º método independiente "
               "(definición directa vs numpy) y deben coincidir; el instante crítico detectado se "
               "contrasta con el tip verdadero del generador.",
    "ensamble_regla": "Score de ensamble = suma de indicadores z-estandarizados (pooled) con PESOS "
                      "IGUALES fijos, orientados por la dirección CSD teórica conocida (sin usar "
                      "etiquetas): −tendencia(r), +tendencia(τ_m), −tendencia(ξ), +tendencia(cx). "
                      "Sin entrenamiento (evita inflar el AUC por sobreajuste).",
    "positivo": "transition (CSD→tip). Negativos: approach_stall, noise_induced, null.",
    "limite": "No cubre transiciones sin CSD ni la generalización a sistemas reales; el banco es "
              "un colapso de sincronía (la complejidad/ν puede resultar inerte: es esperable por ν⊥r).",
}


def build_design(tier="standard"):
    common = {
        "test_id": "J-ROC", "family": "J (conjunta)",
        "n_channels": N_DEFAULT, "fs": FS, "f0": F0, "window_len": WINDOW_LEN,
        "arms": ARMS, "positive_map": POSITIVE,
        "physics": {"rho_base": RHO_BASE, "phi_lo": PHI_LO, "phi_hi": PHI_HI, "phi_stall": PHI_STALL,
                    "sigma0": SIGMA0, "var_gain_trans": VAR_GAIN_TRANS, "var_gain_stall": VAR_GAIN_STALL,
                    "drift_trans": DRIFT_TRANS, "drift_stall": DRIFT_STALL,
                    "note": "CSD = AR(1) varianza-unitaria (φ_w↑) × envolvente de std creciente; "
                            "ambas alertas (varianza y AR1) suben, como en la teoría de pliegue"},
        "base_seed": 20240607,
        "seed_rule": "traj_seed = SeedSequence([base_seed, arm_idx, rep]).generate_state(1)[0]",
        "ground_truth": "transición CSD (saddle-node) sí/no + instante del tip; 4 brazos por construcción",
        "measurement": "por ventana: r=compute_icr∘extract_phases; ξ=compute_xi(compute_phi,φ_ref w0); "
                       "cx=media SampEn; τ_m=compute_tau_membrane(r_w,r_hist,ξ_w,energy_ratio=1.0,cfg). "
                       "EWS clásico = tendencia(varianza)+tendencia(AR1) del parámetro de orden numpy (oráculo).",
        "preregistered_criteria": PREREGISTERED_CRITERIA,
    }
    if tier == "quick":
        cfg = {"tier": "quick", "W": 24, "M": 15, "roll_k": 8}
    elif tier == "full":
        cfg = {"tier": "full", "W": 44, "M": 250, "roll_k": 12}
    else:
        cfg = {"tier": "standard", "W": 36, "M": 100, "roll_k": 10}
    common.update(cfg)
    return common


def traj_seed(base_seed, arm_idx, rep):
    return int(np.random.SeedSequence([base_seed, arm_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("J-ROC")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
