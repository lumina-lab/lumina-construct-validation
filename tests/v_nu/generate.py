"""
V-NU · generate.py — Diseño y registro de semillas (ground truth, sin LUMINA).

Brazos: 'up' (ν>0), 'down' (ν<0), 'flat' (nulo, ν=0), 'nonmono' (no monótono).
Barre niveles de ruido (proxy inverso de SNR).
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402


def build_design(tier="standard"):
    """tier: 'quick' (humo), 'standard' (veredicto, ~5-10 min), 'full' (archival, lento)."""
    common = {
        "test_id": "V-NU", "tier": tier,
        "arms": ["up", "down", "flat", "nonmono"],
        "n_channels": 3, "a_start": 3.2, "a_end": 3.9, "a_flat": 3.7,
        "base_seed": 20240602,
        "seed_rule": "SeedSequence([base_seed, arm_idx, noise_idx, rep]).generate_state(1)[0]",
        "ground_truth": "signo de ν impuesto por la dirección del barrido de 'a' (regular<->caótico)",
    }
    if tier == "quick":
        cfg = {"noises": [0.0, 0.1], "M": 15, "M_null": 40,
               "n_windows": 10, "window_len": 200, "nu_window": 10, "mse_scales": 3}
    elif tier == "full":
        cfg = {"noises": [0.0, 0.03, 0.08, 0.15], "M": 500, "M_null": 2000,
               "n_windows": 12, "window_len": 400, "nu_window": 12, "mse_scales": 5}
    else:  # standard
        cfg = {"noises": [0.0, 0.05, 0.10], "M": 120, "M_null": 400,
               "n_windows": 12, "window_len": 300, "nu_window": 12, "mse_scales": 4}
    common.update(cfg)
    return common


def seed_for(base_seed, arm_idx, noise_idx, rep):
    return int(np.random.SeedSequence([base_seed, arm_idx, noise_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa (lenta)")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("V-NU")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
