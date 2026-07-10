"""
C-PHI-STAB · run.py — Medición: Φ-stability con LUMINA vs oráculo numpy por segmento.

Por cada condición (arm, θ) × ruido × réplica:
    phi_L   = _compute_phi_stability(X, fs, n_segments)        (LUMINA, motor congelado)
    phi_O   = oracle_phi_stability(X, n_segments)              (numpy puro, MISMA segmentación)
    phi_C   = _compute_phi_stability(X_clean, fs, n_segments)  (sin ruido: predicción geométrica)

El oráculo reimplementa el score con PCA de numpy por segmento, replicando EXACTAMENTE la
segmentación del motor (incluido el guard adaptativo si un segmento queda más corto que el
número de canales). No importa LUMINA: es el segundo método independiente (debe coincidir ≈0).

Uso: python3 run.py [RUN_DIR] | --quick | --full [--jobs N]
"""
from __future__ import annotations
import sys, json, argparse, pathlib, time
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.doc.validator import _compute_phi_stability   # noqa: E402

import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("cps_gen", pathlib.Path(__file__).resolve().parent / "generate.py")
cps_gen = _ilu.module_from_spec(_spec); _spec.loader.exec_module(cps_gen)


def _phi_numpy(signals):
    """1er vector singular izquierdo por numpy, con la convención de signo del motor (phi[0] >= 0)."""
    centered = signals - signals.mean(axis=1, keepdims=True)
    U, _, _ = np.linalg.svd(centered, full_matrices=False)
    phi = U[:, 0] / np.linalg.norm(U[:, 0])
    if phi[0] < 0:
        phi = -phi
    return phi


def oracle_phi_stability(signals, n_segments=10):
    """
    Reimplementación INDEPENDIENTE de _compute_phi_stability (numpy puro).
    Replica la MISMA segmentación que el motor (mismo guard adaptativo, mismo |cos|, media, clip).
    """
    signals = signals.astype(np.float64)
    n_signals, n_samples = signals.shape
    seg_len = n_samples // n_segments
    if seg_len < n_signals:
        n_segments = max(2, n_samples // n_signals)
        seg_len = n_samples // n_segments
    try:
        phi_full = _phi_numpy(signals)
    except Exception:
        return 0.0
    cos_sims = []
    for k in range(n_segments):
        start = k * seg_len
        end = start + seg_len
        if end > n_samples:
            break
        segment = signals[:, start:end]
        if segment.shape[1] < segment.shape[0]:
            continue
        try:
            phi_seg = _phi_numpy(segment)
            cos_sims.append(abs(float(np.dot(phi_seg, phi_full))))
        except Exception:
            continue
    if not cos_sims:
        return 0.0
    return float(np.clip(np.mean(cos_sims), 0.0, 1.0))


def measure_one(task):
    (ci, arm, theta, ni, rep, cfg, seed) = task
    ensure_lumina_path()
    from lumina.doc.validator import _compute_phi_stability
    gen = cps_gen.phi_stab_signals(arm, theta, cfg["n_channels"], cfg["T"], cfg["noise"], seed)
    X = np.ascontiguousarray(gen["X"], dtype=np.float64)
    Xc = np.ascontiguousarray(gen["X_clean"], dtype=np.float64)
    fs = cfg["fs"]; nseg = cfg["n_segments"]
    phi_L = float(_compute_phi_stability(X, fs, nseg))
    phi_O = float(oracle_phi_stability(X, nseg))
    phi_C = float(_compute_phi_stability(Xc, fs, nseg))
    arm_code = cps_gen.ARM_CODE[arm]
    return (ci, arm_code, float(theta), ni, rep, phi_L, phi_O, phi_C)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()

    if args.run_dir:
        run_dir = pathlib.Path(args.run_dir); design = json.load(open(run_dir / "design.json"))
    else:
        design = cps_gen.build_design(tier=cps_gen.tier_from_args(args))
        run_dir = new_run_dir("C-PHI-STAB"); json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    conditions = design["conditions"]; noises = design["noises"]; M = design["M"]
    base = design["base_seed"]

    tasks = []
    for ci, (arm, theta) in enumerate(conditions):
        for ni, noise in enumerate(noises):
            cfg = {"n_channels": design["n_channels"], "T": design["T"],
                   "fs": design["fs"], "n_segments": design["n_segments"], "noise": noise}
            for rep in range(M):
                tasks.append((ci, arm, float(theta), ni, rep, cfg,
                              cps_gen.seed_for(base, ci, ni, rep)))

    rows = []
    t0 = time.time()
    print(f"[C-PHI-STAB] tier={design.get('tier','?')} · {len(tasks)} tareas · "
          f"conds={len(conditions)} · ruidos={noises} · jobs={args.jobs}")
    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            for i, res in enumerate(ex.map(measure_one, tasks, chunksize=16)):
                rows.append(res)
                if (i + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")
    else:
        for i, task in enumerate(tasks):
            rows.append(measure_one(task))
            if (i + 1) % max(1, len(tasks) // 10) == 0:
                print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")

    rows = np.array(rows, dtype=float)  # ci, arm_code, theta, ni, rep, phi_L, phi_O, phi_C
    np.savez_compressed(run_dir / "raw" / "results.npz",
                        rows=rows, noises=np.array(noises))
    print(f"[C-PHI-STAB] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[C-PHI-STAB] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
