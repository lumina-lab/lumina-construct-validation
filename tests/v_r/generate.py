"""
V-R · generate.py — Diseño y registro de semillas (ground truth, sin LUMINA).

Construye la malla de condiciones (K/Kc × N) y el esquema reproducible de semillas,
y lo escribe como design.json dentro de un run dir nuevo. La medición ocurre en run.py.

Uso:
    python generate.py            # diseño completo (protocolo)
    python generate.py --quick    # diseño reducido para humo/CI
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402

GAMMA = 2 * np.pi * 0.3          # HWHM lorentziana (rad/s)
CARRIER = 2 * np.pi * 10.0       # portadora (rad/s) -> banda estrecha p/ Hilbert
KC = 2 * GAMMA                   # umbral teórico de Kuramoto


def build_design(tier="standard"):
    """tier: 'quick' (humo), 'standard' (veredicto, ~20 min), 'full' (archival, lento)."""
    if tier == "quick":
        ratios = np.concatenate([[0.0], np.linspace(0.5, 10.0, 6)])
        N_list = [50, 100]; M = 8
        t_transient, t_measure = 5.0, 5.0
    elif tier == "full":
        ratios = np.concatenate([[0.0], np.linspace(0.5, 10.0, 30)])
        N_list = [50, 100, 300, 1000]; M = 500
        t_transient, t_measure = 20.0, 20.0
    else:  # standard (predeterminado)
        ratios = np.concatenate([[0.0], np.linspace(0.5, 6.0, 19)])
        N_list = [50, 100, 300, 1000]; M = 100
        t_transient, t_measure = 10.0, 10.0
    return {
        "test_id": "V-R", "tier": tier,
        "constants": {"gamma": GAMMA, "carrier": CARRIER, "Kc": KC,
                      "fs": 200.0, "t_transient": t_transient, "t_measure": t_measure},
        "K_over_Kc": ratios.tolist(),
        "K_values": (ratios * KC).tolist(),
        "N_list": N_list,
        "M": M,
        "base_seed": 20240601,
        "seed_rule": "SeedSequence([base_seed, n_idx, k_idx, rep]).generate_state(1)[0]",
        "ground_truth": "r* = sqrt(1 - Kc/K) (anclaje); r_truephase = orden sobre fases verdaderas (operativo)",
    }


def seed_for(base_seed, n_idx, k_idx, rep):
    """Semilla reproducible y registrada por condición/réplica."""
    return int(np.random.SeedSequence([base_seed, n_idx, k_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa (lenta)")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("V-R")
    with open(run_dir / "design.json", "w") as fh:
        json.dump(design, fh, indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
