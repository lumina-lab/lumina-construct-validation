"""
C-PHI-STAB · generate.py — Eje dominante con estabilidad CONOCIDA (ground truth, sin LUMINA).

Capa de calibración (familia C). Valida el score Φ-stability de `lumina/doc/validator.py`
(`_compute_phi_stability`), que aporta 30 de los 100 puntos del SCT. El score parte la señal
en segmentos, calcula la identidad Φ (1er vector singular, vía SVD) por segmento y vs la señal
completa, y promedia |cos(Φ_seg, Φ_full)| ∈ [0,1]. Debe valer ≈1 cuando la dirección dominante
se mantiene en el tiempo y caer cuando deriva.

Construcción (un solo modo dominante MÓVIL, sin segundo modo: la inestabilidad es, por diseño,
puramente el movimiento del eje, parametrizado por θ):

    X[:, t] = s(t) · W(t) + ruido         con W(t) unitario y s(t) curso temporal (RMS=1)

Brazos:
  - "stable"  : W(t) = w1 (fijo)                              → Φ-stability ≈ 1
  - "drift"   : el eje ROTA un ángulo total θ a lo largo de la señal
                W(t) = cos(θ·f)·w1 + sin(θ·f)·w2,  f = t/T ∈ [0,1)
                (θ=0 ≡ stable; θ creciente ⇒ Φ-stability decreciente)
  - "switch"  : cambio ABRUPTO a un eje ortogonal a la mitad
                W(t) = w1 si t < T/2 ; w2 si t ≥ T/2          → identidad claramente inestable

Reúsa el patrón del eje plantado de V-XI (base ortonormal por QR, convención w1[0] > 0.2 para
que la identidad sea interpretable; curso temporal de media cero y RMS=1 para que 'noise' sea
un SNR por-muestra interpretable). Autocontenido: NO importa LUMINA, NO modifica lib/.
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402

# Códigos de brazo (para la matriz de resultados, que es numérica)
ARM_CODE = {"stable": 0, "drift": 1, "switch": 2}
CODE_ARM = {v: k for k, v in ARM_CODE.items()}


def _planted_basis(n_channels, rng):
    """Base ortonormal (w1, w2) con convención w1[0] > 0.2 (idéntica a V-XI)."""
    Q, _ = np.linalg.qr(rng.standard_normal((n_channels, n_channels)))
    w1, w2 = Q[:, 0].copy(), Q[:, 1].copy()
    if w1[0] < 0:
        w1 = -w1
    if abs(w1[0]) < 0.2:
        idx = int(np.argmax(np.abs(w1)))
        w1[[0, idx]] = w1[[idx, 0]]
        w2[[0, idx]] = w2[[idx, 0]]
        if w1[0] < 0:
            w1 = -w1
    return w1, w2


def _time_course(T, rng):
    """Curso temporal escalar de media cero y RMS=1 (norma sqrt(T))."""
    s = rng.standard_normal(T)
    s -= s.mean()
    nrm = np.linalg.norm(s)
    if nrm < 1e-12:
        s = np.ones(T)
        s -= s.mean()
        nrm = np.linalg.norm(s) + 1e-12
    return s / nrm * np.sqrt(T)


def phi_stab_signals(arm, theta_deg, n_channels, T, noise, seed):
    """
    Genera X con estabilidad de identidad CONOCIDA. Retorna dict:
        X        : (n_channels, T) señales (con ruido)
        X_clean  : (n_channels, T) la MISMA señal sin ruido (predicción geométrica / sin ruido)
        w1       : eje inicial verdadero (unitario)
        arm, theta_deg
    """
    rng = np.random.default_rng(seed)
    w1, w2 = _planted_basis(n_channels, rng)
    s = _time_course(T, rng)                         # (T,)
    f = np.arange(T) / float(T)                      # fracción temporal ∈ [0,1)

    if arm == "stable":
        W = np.tile(w1[:, None], (1, T))             # (n_channels, T)
    elif arm == "drift":
        th = np.radians(theta_deg)
        ang = th * f                                 # (T,)
        W = np.cos(ang)[None, :] * w1[:, None] + np.sin(ang)[None, :] * w2[:, None]
    elif arm == "switch":
        W = np.tile(w1[:, None], (1, T))
        half = T // 2
        W[:, half:] = w2[:, None]
    else:
        raise ValueError(f"arm desconocido: {arm}")

    X_clean = W * s[None, :]                          # un modo dominante móvil
    E = noise * rng.standard_normal((n_channels, T))
    X = X_clean + E
    return {"X": X, "X_clean": X_clean, "w1": w1, "arm": arm, "theta_deg": float(theta_deg)}


def build_conditions(thetas):
    """
    Lista ordenada de condiciones (arm, theta):
      - stable (θ=0)
      - drift en toda la rejilla de θ (incluye 0 ≡ stable, como ancla de la curva C2)
      - switch (abrupto, θ=90 nominal)
    """
    conds = [("stable", 0.0)]
    conds += [("drift", float(t)) for t in thetas]
    conds += [("switch", 90.0)]
    return conds


# Criterios PRE-REGISTRADOS (protocolo v0.2 §C-PHI-STAB). Se embeben en design.json
# para que cada corrida lleve una copia inmutable y fechada de aquello contra lo que se juzga.
PREREGISTERED_CRITERIA = {
    "C1": "Φ-stability >= 0.95 en el brazo estable a SNR alto (ruido mínimo).",
    "C2": "Decrece monótona con θ en el brazo deriva (Kendall τ(θ, Φ-stability) <= -0.9) a SNR alto.",
    "C3": "Estable vs switch(90°) con distribuciones disjuntas: P5(estable) > P95(switch) a SNR alto.",
    "C4": "Oráculo diferencial: max |Φ-stability_LUMINA - Φ-stability_numpy| < 1e-6 (todas las condiciones).",
    "C5": "Caracterización (sin compuerta): Φ-stability(θ) vs predicción sin ruido; "
          "θ a partir del cual el aporte de 30 pts arrastraría el SCT bajo 40.",
    "escalation_rule": "Si en estándar el margen P5(estable)-P95(switch) es marginal o algún "
                       "criterio queda al límite, se re-corre --full (M=500) como oficial.",
}


def build_design(tier="standard"):
    """tier: 'quick' (humo, NO veredicto), 'standard' (veredicto), 'full' (archival)."""
    common = {
        "test_id": "C-PHI-STAB",
        "family": "C (capa de calibración)",
        "n_channels": 8,
        "n_segments": 10,                 # default del motor (_compute_phi_stability)
        "fs": 100.0,                      # nominal; _compute_phi_stability no lo usa
        "thetas_deg": [0, 15, 30, 45, 60, 90],
        "base_seed": 20240605,
        "seed_rule": "SeedSequence([base_seed, cond_idx, noise_idx, rep]).generate_state(1)[0]",
        "ground_truth": "eje dominante con estabilidad conocida: estable / deriva(θ) / switch(90°)",
        "score_under_test": "_compute_phi_stability (doc/validator.py) — aporta 30 pts al SCT",
        "preregistered_criteria": PREREGISTERED_CRITERIA,
    }
    if tier == "quick":
        cfg = {"tier": "quick", "T": 120, "noises": [0.05, 0.2], "M": 20}
    elif tier == "full":
        cfg = {"tier": "full", "T": 256, "noises": [0.02, 0.05, 0.1, 0.2, 0.4], "M": 500}
    else:  # standard
        cfg = {"tier": "standard", "T": 200, "noises": [0.05, 0.1, 0.2, 0.4], "M": 200}
    common.update(cfg)
    common["conditions"] = [[a, t] for (a, t) in build_conditions(common["thetas_deg"])]
    return common


def seed_for(base_seed, cond_idx, noise_idx, rep):
    return int(np.random.SeedSequence([base_seed, cond_idx, noise_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa (M=500)")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("C-PHI-STAB")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
