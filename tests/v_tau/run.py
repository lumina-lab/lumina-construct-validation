"""
V-TAU · run.py — Medición: τ_m y sus 4 componentes (vía la función congelada) + EWS clásico.

Cada componente se extrae llamando a compute_tau_membrane con configuraciones de peso
AISLADAS (w=1 en un componente, 0 en el resto) — no se reimplementa el motor:
    C_k = compute_tau_membrane(..., config_k) / 1.5
τ_m completo usa los pesos por defecto (0.25 c/u).

EWS clásico independiente por ventana (sobre la propia serie r):
    varianza y autocorrelación de lag-1 en una ventana móvil.

Salida por (brazo, réplica, ventana): tau_full, C1..C4, var, ar1, distance, ar1_true.

Uso: python3 run.py [RUN_DIR] | --quick | --full [--jobs N]
"""
from __future__ import annotations
import sys, json, argparse, pathlib, time
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.core.trajectory import compute_tau_membrane   # noqa: E402
from lumina.core.contracts import TauMConfig              # noqa: E402

import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("vtau_gen", pathlib.Path(__file__).resolve().parent / "generate.py")
vtau_gen = _ilu.module_from_spec(_spec); _spec.loader.exec_module(vtau_gen)

CFG_FULL = TauMConfig()
CFG = {
    "C1": TauMConfig(w_volatility=1.0, w_proximity=0.0, w_energy=0.0, w_xi=0.0),
    "C2": TauMConfig(w_volatility=0.0, w_proximity=1.0, w_energy=0.0, w_xi=0.0),
    "C3": TauMConfig(w_volatility=0.0, w_proximity=0.0, w_energy=1.0, w_xi=0.0),
    "C4": TauMConfig(w_volatility=0.0, w_proximity=0.0, w_energy=0.0, w_xi=1.0),
}


def ews(window):
    """Varianza y autocorrelación de lag-1 (EWS clásico) de un tramo."""
    w = np.asarray(window, float)
    if w.size < 5 or w.std() < 1e-9:
        return float(w.var()), 0.0
    a = w[:-1] - w[:-1].mean()
    b = w[1:] - w[1:].mean()
    denom = np.sqrt((a**2).sum() * (b**2).sum())
    ar1 = float((a * b).sum() / denom) if denom > 0 else 0.0
    return float(w.var()), ar1


def measure_one(task):
    (ai, arm, rep, cfg, seed) = task
    ensure_lumina_path()
    from lumina.core.trajectory import compute_tau_membrane
    r, distance, ar1_true = vtau_gen.r_series(
        arm, cfg["n_windows"], cfg["r_base"], cfg["mu_hi"], cfg["mu_lo"], cfg["sigma"], seed)
    W = cfg["ews_window"]; xi_c = cfg["xi_const"]; en_c = cfg["energy_const"]
    out = []
    for i in range(5, cfg["n_windows"]):           # r_history requiere >= 5
        hist = r[: i + 1]
        tau_full = compute_tau_membrane(float(r[i]), hist, xi_c, en_c, CFG_FULL)
        comps = {k: compute_tau_membrane(float(r[i]), hist, xi_c, en_c, c) / 1.5
                 for k, c in CFG.items()}
        var, ar1 = ews(r[max(0, i - W): i + 1])
        out.append((ai, rep, i, tau_full, comps["C1"], comps["C2"], comps["C3"],
                    comps["C4"], var, ar1, float(distance[i]), float(ar1_true[i])))
    return out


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
        design = vtau_gen.build_design(tier=vtau_gen.tier_from_args(args))
        run_dir = new_run_dir("V-TAU"); json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    arms = design["arms"]; M = design["M"]
    cfg = {k: design[k] for k in ("n_windows", "r_base", "mu_hi", "mu_lo", "sigma",
                                  "ews_window", "xi_const", "energy_const")}
    base = design["base_seed"]
    tasks = [(ai, arm, rep, cfg, vtau_gen.seed_for(base, ai, rep))
             for ai, arm in enumerate(arms) for rep in range(M)]

    rows = []
    t0 = time.time()
    print(f"[V-TAU] tier={design.get('tier','?')} · {len(tasks)} réplicas · arms={arms} · jobs={args.jobs}")
    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            for k, res in enumerate(ex.map(measure_one, tasks, chunksize=8)):
                rows.extend(res)
                if (k + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  {k+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")
    else:
        for k, task in enumerate(tasks):
            rows.extend(measure_one(task))
            if (k + 1) % max(1, len(tasks) // 10) == 0:
                print(f"  {k+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")

    rows = np.array(rows, dtype=float)
    np.savez_compressed(run_dir / "raw" / "results.npz", rows=rows, arms=np.array(arms))
    print(f"[V-TAU] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[V-TAU] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
