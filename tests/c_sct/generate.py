"""
C-SCT · generate.py — Dominios de compatibilidad CONOCIDA (ground truth, sin LUMINA).

Capa de calibración (familia C). Valida el SCT (Score de Compatibilidad Técnica, 0–100) y sus
4 componentes de `lumina/doc/validator.py` (`compute_sct`):
    Φ-stability (30) + predictibilidad de r (25) + SNR (25) + estacionariedad (20).
La calibración ABORTA si SCT < 40.

Se fabrican 6 dominios oscilatorios multicanal de compatibilidad conocida:
  - "compatible"  : oscilatorio limpio, eje estable, coherencia que deriva LENTO (r con memoria),
                    SNR alto, estacionario  →  SCT alto (≈Excelente), pasa la compuerta.
  - "deg_phi"     : SWITCH abrupto del eje a la mitad (identidad inestable)   → degrada Φ-stability.
  - "deg_r"       : coherencia que salta por bloque al azar (r impredecible)  → degrada predictib. r.
  - "deg_snr"     : tono débil ahogado en ruido de banda ancha (sin pico)     → degrada SNR.
  - "deg_stat"    : varianza ×k en la segunda mitad (no estacionario)         → degrada estacionariedad.
  - "severe"      : mezcla aleatoria por segmento + ruido blanco + salto de media (todo bajo) → ABORTA.

Diseño (mini-MTMM de la calibración): cada brazo degrada PRINCIPALMENTE su componente; el desborde
inherente (p. ej. SNR muy bajo arrastra la estimación de r) se caracteriza, no se fuerza a cero. El
dominio "severo" combina degradaciones para cruzar el umbral 40 y ejercitar la compuerta (una sola
degradación no basta: 100 pts repartidos dejan margen sobre 40).

Autocontenido: NO importa LUMINA, NO modifica lib/.
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import new_run_dir  # noqa: E402

# Dominios y su componente OBJETIVO (para la especificidad). None = sin objetivo único.
DOMAINS = ["compatible", "deg_phi", "deg_r", "deg_snr", "deg_stat", "severe"]
DOMAIN_CODE = {d: i for i, d in enumerate(DOMAINS)}
TARGET = {"deg_phi": "phi", "deg_r": "r", "deg_snr": "snr", "deg_stat": "stat"}


def _basis(n, rng):
    Q, _ = np.linalg.qr(rng.standard_normal((n, n)))
    return Q[:, 0].copy(), Q[:, 1].copy()


def make_domain(domain, n_channels, T, fs, f0, seed):
    """
    Genera un dominio oscilatorio multicanal de compatibilidad conocida.
    Retorna (signals (n_channels, T), fs).
    """
    rng = np.random.default_rng(seed)
    t = np.arange(T) / fs
    n = n_channels
    snr_db_clean = 20.0
    noise_clean = np.sqrt(10 ** (-snr_db_clean / 10))

    if domain == "compatible":
        # Coherencia que deriva LENTO -> r(t) suave (autocorrelado) -> predictibilidad alta.
        spread = 0.15 + 0.10 * np.sin(2 * np.pi * t / (T / fs))
        off = rng.uniform(-1, 1, n)
        S = np.array([np.sin(2 * np.pi * f0 * t + off[i] * spread) for i in range(n)])
        S = S + rng.standard_normal((n, T)) * noise_clean

    elif domain == "deg_phi":
        # SWITCH abrupto del eje dominante a la mitad: oscilación común proyectada en un eje que salta.
        w1, w2 = _basis(n, rng)
        osc = np.sin(2 * np.pi * f0 * t)
        W = np.tile(w1[:, None], (1, T)); half = T // 2; W[:, half:] = w2[:, None]
        S = W * osc[None, :]
        S = S + rng.standard_normal((n, T)) * noise_clean

    elif domain == "deg_r":
        # Coherencia que salta por bloque (coherente/descoherente al azar) -> r(t) sin memoria.
        nseg = 40; seg = max(1, T // nseg); S = np.empty((n, T))
        for k in range(nseg + 1):
            a = k * seg; b = min(a + seg, T)
            if a >= T:
                break
            off = rng.uniform(-0.2, 0.2, n) if rng.random() < 0.5 else rng.uniform(0, 2 * np.pi, n)
            for i in range(n):
                S[i, a:b] = np.sin(2 * np.pi * f0 * t[a:b] + off[i])
        S = S + rng.standard_normal((n, T)) * noise_clean

    elif domain == "deg_snr":
        # Tono débil ahogado en ruido de banda ancha: el pico espectral casi desaparece.
        off = rng.uniform(-0.2, 0.2, n)
        S = np.array([0.3 * np.sin(2 * np.pi * f0 * t + off[i]) for i in range(n)])
        S = S + rng.standard_normal((n, T)) * 1.0

    elif domain == "deg_stat":
        # Varianza ×2.5 en la segunda mitad: falla split-half de varianza (no estacionario),
        # con media ≈0 (no crea eje espurio) y banda estrecha (SNR y coherencia intactas).
        off = rng.uniform(-0.2, 0.2, n)
        S = np.array([np.sin(2 * np.pi * f0 * t + off[i]) for i in range(n)])
        half = T // 2; S[:, half:] *= 2.5
        S = S + rng.standard_normal((n, T)) * noise_clean

    elif domain == "severe":
        # Todo bajo: mezcla aleatoria por segmento (mata Φ), ruido blanco (sin pico -> SNR baja,
        # r impredecible), salto de media en la 2a mitad (no estacionario). Nota: un salto de media
        # MUY grande crea un escalón de baja frecuencia que paradójicamente sube Φ/SNR; (2,6) deja
        # el SCT holgadamente bajo 40 sin ese efecto.
        nseg = 20; seg = max(1, T // nseg); S = np.empty((n, T))
        for k in range(nseg + 1):
            a = k * seg; b = min(a + seg, T)
            if a >= T:
                break
            M = rng.standard_normal((n, n)); src = rng.standard_normal((n, b - a)); mix = M @ src
            if k >= nseg // 2:
                for i in range(n):
                    mix[i] += rng.uniform(2, 6) * ((-1) ** i)
            S[:, a:b] = mix
    else:
        raise ValueError(f"dominio desconocido: {domain}")

    return np.ascontiguousarray(S, dtype=np.float64), fs


PREREGISTERED_CRITERIA = {
    "S1_compatible_pasa": "SCT(compatible) >= 40 con margen amplio (≈Excelente >=80) y la compuerta "
                          "NO aborta ninguna réplica compatible (P5(SCT) >= 40).",
    "S2_especificidad": "Mini-MTMM: en cada brazo de degradación, la CAÍDA de su componente objetivo "
                        "(vs compatible) es mayor que la de cualquier componente no-objetivo.",
    "S3_compuerta_discrimina": "SCT(severo) < 40 (aborta) y SCT(compatible) >= 40 (pasa), con "
                               "distribuciones disjuntas: P95(severo) < P5(compatible).",
    "S4_oraculo": "Invariante de suma exacto (Σcomponentes == SCT, gap < 1e-3) y re-derivación "
                  "independiente de Φ-stability/SNR/estacionariedad coincide < 1e-6 (esta última si "
                  "statsmodels ausente; si presente, se caracteriza). Predictibilidad de r: caracterización.",
    "S4_caracterizacion": "Desborde inherente SNR→r (un SNR muy bajo arrastra la estimación de r) se "
                          "reporta como caracterización, no como fallo.",
}


def build_design(tier="standard"):
    common = {
        "test_id": "C-SCT",
        "family": "C (capa de calibración)",
        "n_channels": 8, "fs": 1.0, "f0": 0.01,
        "domains": DOMAINS,
        "target": TARGET,
        "abort_threshold": 40.0,
        "component_ceiling": {"phi": 30.0, "r": 25.0, "snr": 25.0, "stat": 20.0},
        "base_seed": 20240606,
        "seed_rule": "SeedSequence([base_seed, domain_idx, rep]).generate_state(1)[0]",
        "ground_truth": "6 dominios de compatibilidad conocida (compatible + 4 degradaciones específicas + severo)",
        "score_under_test": "compute_sct (doc/validator.py): SCT∈[0,100], aborta si <40",
        "preregistered_criteria": PREREGISTERED_CRITERIA,
    }
    if tier == "quick":
        cfg = {"tier": "quick", "T": 2000, "M": 20}
    elif tier == "full":
        cfg = {"tier": "full", "T": 4000, "M": 500}
    else:
        cfg = {"tier": "standard", "T": 4000, "M": 200}
    common.update(cfg)
    return common


def seed_for(base_seed, domain_idx, rep):
    return int(np.random.SeedSequence([base_seed, domain_idx, rep]).generate_state(1)[0])


def tier_from_args(args):
    return "quick" if args.quick else ("full" if args.full else "standard")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa (M=500)")
    args = ap.parse_args()
    design = build_design(tier=tier_from_args(args))
    run_dir = new_run_dir("C-SCT")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)
    print(str(run_dir))


if __name__ == "__main__":
    main()
