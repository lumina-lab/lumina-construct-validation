"""
V-XI · generate.py — Diseño, generador de eje plantado y semillas (ground truth, sin LUMINA).

Construye señales con una dirección dominante conocida w1 y un segundo modo w2 cuya fuerza
relativa (sigma2/sigma1) controla la SEPARACIÓN ESPECTRAL (el "gap" = sigma1 - sigma2).
Al cerrar el gap (sigma2->sigma1) la identidad deja de ser un constructo medible: ese es
el régimen multi-rango que la prueba caracteriza.

    X = sigma1 * w1 s1^T + sigma2 * w2 s2^T + ruido      (w1⊥w2, s1⊥s2, sigma1=1)

Autocontenido: no modifica lib/. Reusa lib.stats / lib.harness (solo lectura).
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402


def planted_axis_signals(n_channels, T, sigma2_ratio, noise, seed):
    """
    Genera X con eje dominante w1 conocido. Retorna dict:
        X       : (n_channels, T) señales
        w1      : eje verdadero (unitario, w1[0] > 0.2 para que xi sea interpretable)
        gap     : sigma1 - sigma2  (= 1 - sigma2_ratio)
        E_spec  : norma espectral del ruido ||E||_2 (para la cota de Wedin)
    """
    rng = np.random.default_rng(seed)
    # Ejes ortonormales w1, w2 (primeras dos columnas de una base ortonormal aleatoria)
    Q, _ = np.linalg.qr(rng.standard_normal((n_channels, n_channels)))
    w1, w2 = Q[:, 0].copy(), Q[:, 1].copy()
    if w1[0] < 0:
        w1 = -w1
    if abs(w1[0]) < 0.2:  # asegura primer componente claro -> xi (con cos firmado) interpretable
        idx = int(np.argmax(np.abs(w1)))
        w1[[0, idx]] = w1[[idx, 0]]
        w2[[0, idx]] = w2[[idx, 0]]
        if w1[0] < 0:
            w1 = -w1
    # Cursos temporales ortonormales de media cero, normalizados a RMS=1 (norma sqrt(T))
    # para que 'noise' sea un SNR por-muestra interpretable (amplitud de señal ~ O(1)).
    s = rng.standard_normal((2, T))
    s -= s.mean(axis=1, keepdims=True)
    s[0] /= np.linalg.norm(s[0])
    s[1] -= np.dot(s[1], s[0]) * s[0]
    s[1] /= np.linalg.norm(s[1])
    s *= np.sqrt(T)   # RMS = 1 por muestra
    sigma1, sigma2 = 1.0, float(sigma2_ratio)
    E = noise * rng.standard_normal((n_channels, T))
    X = sigma1 * np.outer(w1, s[0]) + sigma2 * np.outer(w2, s[1]) + E
    E_spec = float(np.linalg.norm(E, 2))
    return {"X": X, "w1": w1, "gap": sigma1 - sigma2, "E_spec": E_spec}


def build_design(tier="standard"):
    """tier: 'quick' (humo), 'standard' (veredicto), 'full' (archival)."""
    common = {
        "test_id": "V-XI", "n_channels": 8,
        "base_seed": 20240603,
        "seed_rule": "SeedSequence([base_seed, ratio_idx, noise_idx, rep]).generate_state(1)[0]",
        "ground_truth": "eje dominante w1 plantado; gap = 1 - sigma2/sigma1",
    }
    if tier == "quick":
        cfg = {"T": 120, "ratios": [0.0, 0.4, 0.8], "noises": [0.05, 0.2], "M": 20}
    elif tier == "full":
        cfg = {"T": 256, "ratios": [0.0, 0.1, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95],
               "noises": [0.02, 0.05, 0.1, 0.2, 0.4], "M": 500}
    else:  # standard
        cfg = {"T": 200, "ratios": [0.0, 0.2, 0.4, 0.6, 0.8, 0.95],
               "noises": [0.05, 0.1, 0.2, 0.4], "M": 200}
    common.update(cfg)
    return common


def seed_for(base_seed, ratio_idx, noise_idx, rep):
    return int(np.random.SeedSequence([base_seed, ratio_idx, noise_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("V-XI")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
