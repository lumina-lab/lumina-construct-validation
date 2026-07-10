"""
V-XI · run.py — Medición: recuperación del eje con LUMINA vs PCA independiente.

Por cada (gap, ruido, réplica):
    phi_hat   = compute_phi(X)                  (LUMINA)
    phi_ref   = 1er vector singular por numpy    (oráculo diferencial, mismas señales)
    angle_L   = ángulo entre phi_hat y w1 (grados, sobre la recta: usa |cos|)
    angle_R   = ángulo entre phi_ref y w1
    xi_L      = compute_xi(phi_hat, w1)          (afín (cos+1)/2)
    sin_L     = sin(angle_L);  wedin = ||E||/gap (cota de Davis-Kahan/Wedin)

Uso: python3 run.py [RUN_DIR] | --quick | --full [--jobs N]
"""
from __future__ import annotations
import sys, json, argparse, pathlib, time
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.core.phases import compute_phi      # noqa: E402
from lumina.core.trajectory import compute_xi   # noqa: E402

import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("vxi_gen", pathlib.Path(__file__).resolve().parent / "generate.py")
vxi_gen = _ilu.module_from_spec(_spec); _spec.loader.exec_module(vxi_gen)


def independent_axis(X):
    """1er vector singular izquierdo por numpy (independiente de LUMINA), misma convención."""
    centered = X - X.mean(axis=1, keepdims=True)
    U, S, Vt = np.linalg.svd(centered, full_matrices=False)
    phi = U[:, 0] / np.linalg.norm(U[:, 0])
    if phi[0] < 0:
        phi = -phi
    return phi


def line_angle_deg(a, b):
    """Ángulo entre rectas (usa |cos|, robusto al signo): 0° = mismo eje."""
    c = float(np.clip(abs(np.dot(a, b)), 0.0, 1.0))
    return float(np.degrees(np.arccos(c)))


def measure_one(task):
    (ri, ni, rep, ratio, noise, cfg, seed) = task
    ensure_lumina_path()
    from lumina.core.phases import compute_phi
    from lumina.core.trajectory import compute_xi
    gen = vxi_gen.planted_axis_signals(cfg["n_channels"], cfg["T"], ratio, noise, seed)
    X = np.ascontiguousarray(gen["X"], dtype=np.float64)
    w1 = gen["w1"]
    phi_hat = compute_phi(X)
    phi_ref = independent_axis(X)
    angle_L = line_angle_deg(phi_hat, w1)
    angle_R = line_angle_deg(phi_ref, w1)
    xi_L = compute_xi(phi_hat, w1 / np.linalg.norm(w1))
    sin_L = float(np.sin(np.radians(angle_L)))
    gap = gen["gap"]
    wedin = float(gen["E_spec"] / gap) if gap > 1e-9 else float("inf")
    return (ri, ni, rep, angle_L, angle_R, xi_L, sin_L, wedin, gap)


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
        design = vxi_gen.build_design(tier=vxi_gen.tier_from_args(args))
        run_dir = new_run_dir("V-XI"); json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    ratios = design["ratios"]; noises = design["noises"]; M = design["M"]
    cfg = {"n_channels": design["n_channels"], "T": design["T"]}
    base = design["base_seed"]

    tasks = []
    for ri, ratio in enumerate(ratios):
        for ni, noise in enumerate(noises):
            for rep in range(M):
                tasks.append((ri, ni, rep, ratio, noise, cfg,
                              vxi_gen.seed_for(base, ri, ni, rep)))

    rows = []
    t0 = time.time()
    print(f"[V-XI] tier={design.get('tier','?')} · {len(tasks)} tareas · gaps={len(ratios)} · ruidos={noises} · jobs={args.jobs}")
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

    rows = np.array(rows, dtype=float)  # ri, ni, rep, angle_L, angle_R, xi_L, sin_L, wedin, gap
    np.savez_compressed(run_dir / "raw" / "results.npz",
                        rows=rows, ratios=np.array(ratios), noises=np.array(noises))
    print(f"[V-XI] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[V-XI] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
