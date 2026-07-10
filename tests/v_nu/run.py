"""
V-NU · run.py — Medición: ν de LUMINA vs tendencia de MSE (método convergente).

Por cada (brazo, ruido, réplica):
  - genera n_windows ventanas con tendencia de complejidad impuesta;
  - history_LUMINA = compute_complexity_multichannel por ventana;
  - nu = compute_nu(history_LUMINA, nu_window);
  - mse_trend = pendiente OLS de la serie de MSE independiente (lib.reference).

Uso: python run.py [RUN_DIR] | python run.py --quick [--jobs N]
"""
from __future__ import annotations
import sys, json, argparse, pathlib, time
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import generators as G, reference as R       # noqa: E402
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.core.complexity import compute_complexity_multichannel  # noqa: E402
from lumina.core.trajectory import compute_nu                       # noqa: E402

import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("vnu_gen", pathlib.Path(__file__).resolve().parent / "generate.py")
vnu_gen = _ilu.module_from_spec(_spec); _spec.loader.exec_module(vnu_gen)


def measure_one(task):
    (ai, arm, ni_noise, noise, rep, seed, cfg) = task
    ensure_lumina_path()
    from lumina.core.complexity import compute_complexity_multichannel
    from lumina.core.trajectory import compute_nu
    gen = G.complexity_trend_signals(
        arm, cfg["n_windows"], cfg["window_len"], cfg["n_channels"],
        a_start=cfg["a_start"], a_end=cfg["a_end"], noise=noise, seed=seed,
        a_flat=cfg["a_flat"],
    )
    hist_lumina = np.array([compute_complexity_multichannel(w) for w in gen["windows"]])
    nu = compute_nu(hist_lumina, cfg["nu_window"])
    mse_hist = np.array([R.mse_summary_multichannel(w, scales=cfg["mse_scales"]) for w in gen["windows"]])
    t = np.arange(mse_hist.size, dtype=float)
    mse_trend = float(np.polyfit(t, mse_hist, 1)[0]) if mse_hist.size >= 2 else 0.0
    true_sign = {"up": 1, "down": -1, "flat": 0, "nonmono": 99}[arm]
    return (ai, ni_noise, rep, float(nu), mse_trend, true_sign,
            float(hist_lumina.mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None)
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa (lenta)")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()

    if args.run_dir:
        run_dir = pathlib.Path(args.run_dir); design = json.load(open(run_dir / "design.json"))
    else:
        design = vnu_gen.build_design(tier=vnu_gen.tier_from_args(args))
        run_dir = new_run_dir("V-NU"); json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    arms = design["arms"]; noises = design["noises"]
    cfg = {k: design[k] for k in ("n_windows", "window_len", "n_channels",
                                  "nu_window", "mse_scales", "a_start", "a_end", "a_flat")}
    base = design["base_seed"]

    tasks = []
    for ai, arm in enumerate(arms):
        M = design["M_null"] if arm == "flat" else design["M"]
        for ni_noise, noise in enumerate(noises):
            for rep in range(M):
                seed = vnu_gen.seed_for(base, ai, ni_noise, rep)
                tasks.append((ai, arm, ni_noise, noise, rep, seed, cfg))

    rows = []
    t0 = time.time()
    print(f"[V-NU] tier={design.get('tier','?')} · {len(tasks)} tareas · arms={arms} · noises={noises} · jobs={args.jobs}")
    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            for i, res in enumerate(ex.map(measure_one, tasks, chunksize=8)):
                rows.append(res)
                if (i + 1) % max(1, len(tasks) // 20) == 0:
                    print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")
    else:
        for i, task in enumerate(tasks):
            rows.append(measure_one(task))
            if (i + 1) % max(1, len(tasks) // 20) == 0:
                print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")

    rows = np.array(rows, dtype=float)  # cols: arm_idx, noise_idx, rep, nu, mse_trend, true_sign, cmean
    np.savez_compressed(
        run_dir / "raw" / "results.npz",
        rows=rows, arms=np.array(arms), noises=np.array(noises),
    )
    print(f"[V-NU] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[V-NU] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
