"""
V-R · run.py — Medición: genera Kuramoto por condición y mide con LUMINA.

Por cada (N, K, réplica) registra cuatro cantidades:
    r_star          : sqrt(1 - Kc/K)            (anclaje teórico)
    r_truephase     : orden sobre fases verdaderas del integrador (ground truth operativo)
    r_lumina        : compute_icr sobre fases de Hilbert (LUMINA, extremo-a-extremo)
    r_numpy_hilbert : orden por rutina numpy sobre las MISMAS fases de Hilbert (oráculo diferencial)

La comparación r_lumina vs r_truephase aísla el error introducido por Hilbert;
r_numpy_hilbert vs r_lumina confirma que compute_icr no añade error propio.

Uso:
    python run.py [RUN_DIR]      # si no se da RUN_DIR, crea uno con diseño completo
    python run.py --quick        # crea run dir con diseño reducido y lo corre
    python run.py RUN_DIR --jobs 4
"""
from __future__ import annotations
import sys, os, json, argparse, pathlib, time
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import generators as G          # noqa: E402
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.core.phases import extract_phases, compute_icr  # noqa: E402

import importlib.util as _ilu
_gen_path = pathlib.Path(__file__).resolve().parent / "generate.py"
_spec = _ilu.spec_from_file_location("vr_generate", _gen_path)
vr_generate = _ilu.module_from_spec(_spec); _spec.loader.exec_module(vr_generate)


def measure_one(task):
    """Unidad de trabajo (picklable): genera y mide una réplica."""
    (n_idx, k_idx, rep, N, K, seed, c) = task
    ensure_lumina_path()
    from lumina.core.phases import extract_phases, compute_icr  # re-import en worker
    gen = G.kuramoto_signals(
        N, K, gamma=c["gamma"], carrier=c["carrier"], fs=c["fs"],
        t_transient=c["t_transient"], t_measure=c["t_measure"], seed=seed,
    )
    signals = np.ascontiguousarray(gen["signals"], dtype=np.float64)
    phases_h = extract_phases(signals, c["fs"])
    r_lumina = compute_icr(phases_h)
    r_numpy_hilbert = G.order_parameter(phases_h)
    return (n_idx, k_idx, rep,
            gen["r_star"], gen["r_truephase"], float(r_lumina), float(r_numpy_hilbert))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None)
    ap.add_argument("--quick", action="store_true", help="prueba de humo (rápida, no veredicto)")
    ap.add_argument("--full", action="store_true", help="campaña archival completa (lenta)")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()

    if args.run_dir:
        run_dir = pathlib.Path(args.run_dir)
        design = json.load(open(run_dir / "design.json"))
    else:
        design = vr_generate.build_design(tier=vr_generate.tier_from_args(args))
        run_dir = new_run_dir("V-R")
        json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    c = design["constants"]
    K_values = design["K_values"]
    N_list = design["N_list"]
    M = design["M"]
    base = design["base_seed"]

    tasks = []
    for ni, N in enumerate(N_list):
        for ki, K in enumerate(K_values):
            for rep in range(M):
                seed = vr_generate.seed_for(base, ni, ki, rep)
                tasks.append((ni, ki, rep, N, K, seed, c))

    nN, nK = len(N_list), len(K_values)
    shape = (nN, nK, M)
    r_star = np.zeros(shape); r_true = np.zeros(shape)
    r_lum = np.zeros(shape); r_np = np.zeros(shape)

    t0 = time.time()
    print(f"[V-R] tier={design.get('tier','?')} · {len(tasks)} tareas · N={N_list} · {nK} K · M={M} · jobs={args.jobs}")
    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            for i, res in enumerate(ex.map(measure_one, tasks, chunksize=8)):
                ni, ki, rep, rs, rt, rl, rn = res
                r_star[ni, ki, rep] = rs; r_true[ni, ki, rep] = rt
                r_lum[ni, ki, rep] = rl; r_np[ni, ki, rep] = rn
                if (i + 1) % max(1, len(tasks) // 20) == 0:
                    print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")
    else:
        for i, task in enumerate(tasks):
            ni, ki, rep, rs, rt, rl, rn = measure_one(task)
            r_star[ni, ki, rep] = rs; r_true[ni, ki, rep] = rt
            r_lum[ni, ki, rep] = rl; r_np[ni, ki, rep] = rn
            if (i + 1) % max(1, len(tasks) // 20) == 0:
                print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")

    np.savez_compressed(
        run_dir / "raw" / "results.npz",
        r_star=r_star, r_truephase=r_true, r_lumina=r_lum, r_numpy_hilbert=r_np,
        K_values=np.array(K_values), K_over_Kc=np.array(design["K_over_Kc"]),
        N_list=np.array(N_list), Kc=c["Kc"],
    )
    print(f"[V-R] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[V-R] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
