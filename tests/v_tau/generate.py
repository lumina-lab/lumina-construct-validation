"""
V-TAU · generate.py — Conducción hacia una bifurcación (ground truth, sin LUMINA).

Genera la serie del parámetro de orden r ventana a ventana bajo tres regímenes:

  'csd'      — acercamiento a un pliegue (saddle-node): la tasa de retorno κ=2√μ → 0 al
               bajar μ→0, así que SUBEN la varianza Y la autocorrelación (critical slowing
               down canónico, Scheffer/Dakos). r modelado como AR(1) de φ y varianza
               crecientes.
  'ar1_only' — la autocorrelación sube (φ→1) pero la varianza se mantiene constante
               (innovación escalada). Aísla el término AR1: un EWS clásico dispararía,
               pero τ_m (basado en CV/varianza, SIN término AR1) no debería. Prueba directa
               de H-VC-τ.
  'null'     — estacionario lejos de la bifurcación (φ bajo constante). Control de falsos
               positivos.

r se mantiene en rango medio (≈0.5) para que los componentes C2/C3/C4 no se activen y la
respuesta de τ_m provenga, por construcción de la función, sólo de C1 (volatilidad).
Autocontenido: no modifica lib/.
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402


def r_series(arm, n_windows, r_base, mu_hi, mu_lo, sigma, seed, n_burn=60):
    """
    Devuelve (r, distance, ar1_true):
        r         : (n_windows,) parámetro de orden por ventana
        distance  : distancia a la bifurcación (μ) — sólo significativa en 'csd'
        ar1_true  : autocorrelación verdadera impuesta (φ) por ventana

    Incluye burn-in (n_burn pasos al φ/σ inicial) para que el AR(1) arranque YA en su
    régimen estacionario; sin esto, el arranque en 0 produce una subida de varianza
    espuria (falsa tensión) en todos los brazos.
    """
    rng = np.random.default_rng(seed)
    mus = np.linspace(mu_hi, mu_lo, n_windows)
    phi_csd = np.exp(-2.0 * np.sqrt(mus))          # dt=1; κ=2√μ
    if arm == "csd":
        phi = phi_csd
        sig = np.full(n_windows, sigma)
        distance = mus
    elif arm == "ar1_only":
        phi = phi_csd
        v0 = sigma**2 / (1 - phi[0]**2)            # varianza estacionaria fija
        sig = np.sqrt(np.clip(v0 * (1 - phi**2), 1e-12, None))
        distance = np.full(n_windows, np.nan)
    elif arm == "null":
        phi = np.full(n_windows, phi_csd[0])       # φ bajo constante
        sig = np.full(n_windows, sigma)
        distance = np.full(n_windows, mu_hi)
    else:
        raise ValueError(arm)
    d = 0.0
    for _ in range(n_burn):                        # burn-in al régimen inicial
        d = phi[0] * d + sig[0] * rng.standard_normal()
    delta = np.empty(n_windows)
    for i in range(n_windows):
        d = phi[i] * d + sig[i] * rng.standard_normal()
        delta[i] = d
    r = np.clip(r_base + delta, 0.05, 0.95)
    return r, distance, phi


def build_design(tier="standard"):
    common = {
        "test_id": "V-TAU", "arms": ["csd", "ar1_only", "null"],
        "r_base": 0.5, "mu_hi": 0.5, "mu_lo": 0.02, "sigma": 0.035,
        "ews_window": 20, "xi_const": 0.95, "energy_const": 1.0,
        "base_seed": 20240604,
        "seed_rule": "SeedSequence([base_seed, arm_idx, rep]).generate_state(1)[0]",
        "ground_truth": "acercamiento a pliegue (μ→0): suben varianza y AR1; τ_m sólo ve C1 (volatilidad)",
    }
    if tier == "quick":
        common.update({"n_windows": 40, "M": 20})
    elif tier == "full":
        common.update({"n_windows": 80, "M": 500})
    else:
        common.update({"n_windows": 60, "M": 200})
    return common


def seed_for(base_seed, arm_idx, rep):
    return int(np.random.SeedSequence([base_seed, arm_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("V-TAU")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
