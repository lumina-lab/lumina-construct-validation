"""
J-MTMM · generate.py — Substrato común, 4 perturbaciones aisladas (ground truth, sin LUMINA).

Matriz multitrasgo-multimétodo: se manipula UN constructo a la vez y se registran las 4
métricas; la diagonal (respuesta propia) debe ser grande y el exterior (respuesta cruzada)
pequeño, salvo los acoplamientos ESTRUCTURALES conocidos (τ_m lee r y ξ por diseño).

Substrato común: N canales oscilatorios a f0 con carga (eje) w1 y cargas positivas a>0.
Cada perturbación altera SOLO su constructo (verificado en prototipo):

  - "perturb_r"  (→ r):   dispersión de fase estática por canal, cos(2πf0 t + level·φ_i).
                          Desincroniza (r baja) manteniendo el drive; cx plana.
                          NOTA: por álgebra del SVD, la dispersión de fase crea un eje en
                          cuadratura que desplaza φ; si aparece acoplamiento r↔ξ es REAL.
  - "perturb_xi" (→ ξ):   rota el eje de carga w(t)=cos(θf)w1+sin(θf)w2 sobre un drive común.
                          La identidad cambia; r (drive compartido) y cx quedan fijos.
  - "perturb_cx" (→ complejidad): drive caótico (logístico) rank-1 sobre el MISMO eje w1.
                          La complejidad sube; r=1 y ξ=1 fijos (rank-1).
  - "perturb_tau"(→ τ_m): volatilidad de sincronía POR ÉPOCAS (onda cuadrada), swing creciente.
                          La CV de r(t) sube → C1 sube → τ_m sube. Arrastra el r medio
                          (acoplamiento estructural τ_m←r; C1 lee la volatilidad de r).

Autocontenido: NO importa LUMINA, NO modifica lib/.
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402
from lib.generators import logistic_series  # noqa: E402

N_DEFAULT, FS, F0 = 8, 200.0, 10.0
MANIPS = ["perturb_r", "perturb_xi", "perturb_cx", "perturb_tau"]
MANIP_CODE = {m: i for i, m in enumerate(MANIPS)}
METRICS = ["r", "xi", "cx", "tau"]
METRIC_CODE = {m: i for i, m in enumerate(METRICS)}
TARGET = {"perturb_r": "r", "perturb_xi": "xi", "perturb_cx": "cx", "perturb_tau": "tau"}
# Celdas estructurales (τ_m responde a r y ξ por diseño): (manip, metric)
STRUCTURAL = [("perturb_r", "tau"), ("perturb_xi", "tau")]


def _cell_params(n, seed):
    """Base fija por celda (manip, rep): eje w1/w2, cargas positivas a, offsets de fase."""
    rng = np.random.default_rng(seed)
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    w1, w2 = Q[:, 0].copy(), Q[:, 1].copy()
    if w1[0] < 0:
        w1 = -w1
    a = np.abs(rng.standard_normal(n)) + 0.3          # cargas positivas (r basal alto)
    phi = rng.uniform(-np.pi, np.pi, n)               # offsets de fase por canal
    x0 = rng.uniform(0.3, 0.7)                         # semilla logística
    noise = 0.03 * rng.standard_normal((n, len(np.arange(int(FS * 8)))))  # ruido fijo por celda
    return w1, w2, a, phi, x0, noise


def make_substrate(manip, level, n, T, cell_seed):
    """Genera la señal del substrato para (manip, level) con la base fija de la celda."""
    w1, w2, a, phi, x0, noise = _cell_params(n, cell_seed)
    noise = noise[:, :T]
    t = np.arange(T) / FS
    if manip == "perturb_r":
        S = np.array([a[i] * np.cos(2 * np.pi * F0 * t + level * phi[i]) for i in range(n)])
    elif manip == "perturb_xi":
        f = t / t[-1]; ang = np.radians(level) * f
        W = np.cos(ang) * w1[:, None] + np.sin(ang) * w2[:, None]
        S = W * np.sin(2 * np.pi * F0 * t)[None, :]
    elif manip == "perturb_cx":
        ls = logistic_series(level, T, x0=x0); dc = (ls - ls.mean()) / (ls.std() + 1e-9)
        S = np.outer(w1, dc)
    elif manip == "perturb_tau":
        beta = level * (np.sin(2 * np.pi * 4 * t / t[-1]) > 0).astype(float)  # épocas
        S = np.array([a[i] * np.cos(2 * np.pi * F0 * t + beta * phi[i]) for i in range(n)])
    else:
        raise ValueError(f"manip desconocida: {manip}")
    return np.ascontiguousarray(S + noise, dtype=np.float64), FS


PREREGISTERED_CRITERIA = {
    "diagonal": "Cada métrica responde con fuerza a su propio constructo: |ρ| diagonal > 0.5.",
    "off_diagonal_discriminante": "Sin respuesta cruzada espuria: |ρ| off-diagonal < 0.2 con IC "
                                  "bootstrap que incluye 0 (excluyendo las celdas estructurales).",
    "estructurales": "τ_m←r y τ_m←ξ (celdas perturb_r→tau, perturb_xi→tau) se reportan aparte por "
                     "ser acoplamientos de diseño (C1 lee la volatilidad de r; C4 lee ξ).",
    "H_MTMM_1": "ν⊥r: las celdas cruzadas r↔complejidad (perturb_r→cx y perturb_cx→r) ≈ 0.",
    "indice_especificidad": "media(diagonal)/media(off-diagonal discriminante), con IC bootstrap.",
    "nota": "Cualquier off-diagonal discriminante con |ρ|≥0.2 e IC que excluye 0 se documenta como "
            "hallazgo F2 (acoplamiento real entre métricas), no se fuerza a cero.",
}


def build_design(tier="standard"):
    common = {
        "test_id": "J-MTMM", "family": "J (conjunta)",
        "n_channels": N_DEFAULT, "fs": FS, "f0": F0,
        "manips": MANIPS, "metrics": METRICS, "target": TARGET,
        "structural_cells": STRUCTURAL,
        "levels": {
            "perturb_r": [0.0, 0.25, 0.5, 0.9, 1.5],
            "perturb_xi": [0, 20, 40, 60, 90],
            "perturb_cx": [3.3, 3.6, 3.8, 3.95, 4.0],
            "perturb_tau": [0.0, 0.3, 0.7, 1.2, 2.0],
        },
        "base_seed": 20240607,
        "seed_rule": "cell_seed = SeedSequence([base_seed, manip_idx, rep]).generate_state(1)[0]",
        "ground_truth": "substrato común perturbado en 4 constructos aislados; matriz 4×4 de especificidad",
        "measurement": "r=compute_icr∘extract_phases; ξ=compute_xi(φ,φ_ref nivel0); "
                       "cx=media SampEn; τ_m=compute_tau_membrane(energy_ratio=1.0 fijo)",
        "preregistered_criteria": PREREGISTERED_CRITERIA,
    }
    if tier == "quick":
        cfg = {"tier": "quick", "T": 1200, "M": 8}
    elif tier == "full":
        cfg = {"tier": "full", "T": 1600, "M": 60}
    else:
        cfg = {"tier": "standard", "T": 1600, "M": 30}
    common.update(cfg)
    return common


def cell_seed(base_seed, manip_idx, rep):
    return int(np.random.SeedSequence([base_seed, manip_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("J-MTMM")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
