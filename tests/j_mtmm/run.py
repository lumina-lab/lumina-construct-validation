"""
J-MTMM · run.py — Mide las 4 métricas del motor en cada celda (manip, rep) × nivel.

Por celda (manip, rep): base fija; se calcula φ_ref del nivel 0; se barren los niveles y en
cada uno se registran las 4 métricas del motor congelado:
    r   = compute_icr(extract_phases(sig, fs))
    ξ   = compute_xi(compute_phi(sig), φ_ref)          (identidad vs nivel 0 de la celda)
    cx  = media de compute_complexity_multichannel(sig)  (nivel de complejidad; ν lee su pendiente)
    τ_m = compute_tau_membrane(r_last, r_series, ξ, energy_ratio=1.0, cfg)

energy_ratio se fija en 1.0 en TODAS las celdas para neutralizar C3 como confundidor, de modo
que τ_m responda por C1 (volatilidad de r) y C4 (pérdida de ξ) — donde vive la señal (V-TAU).

Uso: python3 run.py [RUN_DIR] | --quick | --full [--jobs N]
"""
from __future__ import annotations
import sys, json, argparse, pathlib, time
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.core.phases import compute_phi, extract_phases, compute_icr        # noqa: E402
from lumina.core.trajectory import compute_xi, compute_tau_membrane            # noqa: E402
from lumina.core.complexity import compute_complexity_multichannel            # noqa: E402
from lumina.core.contracts import TauMConfig                                   # noqa: E402

import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("jm_gen", pathlib.Path(__file__).resolve().parent / "generate.py")
jm_gen = _ilu.module_from_spec(_spec); _spec.loader.exec_module(jm_gen)

_CFG = TauMConfig()


def _r_series(sig, fs, nwin=22):
    T = sig.shape[1]; w = max(64, T // nwin); step = max(1, w // 2); rs = []
    for a in range(0, T - w + 1, step):
        try:
            rs.append(compute_icr(extract_phases(sig[:, a:a + w].astype(np.float64), fs)))
        except Exception:
            pass
    return np.array(rs) if len(rs) >= 5 else np.array([0.5] * 5)


def _four_metrics(sig, fs, phi_ref):
    sig = sig.astype(np.float64)
    r = float(compute_icr(extract_phases(sig, fs)))
    xi = float(compute_xi(compute_phi(sig), phi_ref))
    cx = float(np.mean(compute_complexity_multichannel(sig)))
    rs = _r_series(sig, fs)
    tau = float(compute_tau_membrane(float(rs[-1]), rs, xi, 1.0, _CFG))
    return r, xi, cx, tau


def measure_cell(task):
    (mi, manip, rep, cfg, cseed) = task
    ensure_lumina_path()
    from lumina.core.phases import compute_phi
    levels = cfg["levels_for_manip"]
    T = cfg["T"]; n = cfg["n_channels"]; fs = cfg["fs"]
    sig0, _ = jm_gen.make_substrate(manip, levels[0], n, T, cseed)
    phi_ref = compute_phi(sig0.astype(np.float64))
    rows = []
    for li, lvl in enumerate(levels):
        sig, _ = jm_gen.make_substrate(manip, lvl, n, T, cseed)
        r, xi, cx, tau = _four_metrics(sig, fs, phi_ref)
        rows.append((mi, rep, li, r, xi, cx, tau))
    return rows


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
        design = jm_gen.build_design(tier=jm_gen.tier_from_args(args))
        run_dir = new_run_dir("J-MTMM"); json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    manips = design["manips"]; M = design["M"]; base = design["base_seed"]
    tasks = []
    for mi, manip in enumerate(manips):
        cfg = {"T": design["T"], "n_channels": design["n_channels"], "fs": design["fs"],
               "levels_for_manip": design["levels"][manip]}
        for rep in range(M):
            tasks.append((mi, manip, rep, cfg, jm_gen.cell_seed(base, mi, rep)))

    rows = []
    t0 = time.time()
    print(f"[J-MTMM] tier={design.get('tier','?')} · {len(tasks)} celdas · manips={manips} · jobs={args.jobs}")
    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            for i, cell_rows in enumerate(ex.map(measure_cell, tasks, chunksize=4)):
                rows.extend(cell_rows)
                if (i + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  {i+1}/{len(tasks)} celdas  ({time.time()-t0:.0f}s)")
    else:
        for i, task in enumerate(tasks):
            rows.extend(measure_cell(task))
            if (i + 1) % max(1, len(tasks) // 10) == 0:
                print(f"  {i+1}/{len(tasks)} celdas  ({time.time()-t0:.0f}s)")

    rows = np.array(rows, dtype=float)  # mi, rep, li, r, xi, cx, tau
    np.savez_compressed(run_dir / "raw" / "results.npz", rows=rows, manips=np.array(manips))
    print(f"[J-MTMM] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[J-MTMM] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
