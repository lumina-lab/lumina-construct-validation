"""
J-ROC · run.py — Mide el instrumento (motor CONGELADO) sobre cada trayectoria.

Por ventana w de cada trayectoria mide, con LUMINA:
  r_w   = compute_icr(extract_phases(signal_w, fs))            (sincronía)
  ξ_w   = compute_xi(compute_phi(signal_w), φ_ref=φ de w0)     (deriva de identidad)
  cx_w  = compute_complexity_multichannel(signal_w)            (complejidad → ν)
  τ_w   = compute_tau_membrane(r_w, r_hist[:w+1], ξ_w, 1.0, cfg) (tensión)
Y el EWS clásico (baseline, 2º método INDEPENDIENTE): parámetro de orden por numpy-Hilbert por
ventana → serie op_w (para tendencias de varianza y AR1 aguas abajo).

No modifica el motor ni lib/. Paraleliza por trayectoria (--jobs). --quick = humo.
"""
from __future__ import annotations
import sys, json, argparse, time, pathlib
import numpy as np
from concurrent.futures import ProcessPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
CV = HERE.parents[1]
sys.path.insert(0, str(CV))
sys.path.insert(0, str(HERE))
from lib.harness import ensure_lumina_path, latest_run_dir, new_run_dir  # noqa: E402
import generate as G  # noqa: E402

ensure_lumina_path()
from scipy.signal import hilbert  # noqa: E402
from lumina.core.phases import extract_phases, compute_icr, compute_phi  # noqa: E402
from lumina.core.trajectory import compute_xi, compute_tau_membrane  # noqa: E402
from lumina.core.complexity import compute_complexity_multichannel  # noqa: E402
from lumina.core.contracts import TauMConfig  # noqa: E402

WL = G.WINDOW_LEN
FS = G.FS
_CFG = TauMConfig()  # pesos default (0.25 c/u)


def _numpy_order_parameter(seg):
    """Parámetro de orden independiente (oráculo del EWS clásico): numpy-Hilbert → |media exp(iφ)|."""
    ana = hilbert(seg - seg.mean(axis=1, keepdims=True), axis=1)
    ph = np.angle(ana)
    return float(np.mean(np.abs(np.mean(np.exp(1j * ph), axis=0))))


def measure_trajectory(args):
    arm, rep, W, n = args
    seed = G.traj_seed(G.PREREGISTERED_BASE_SEED, G.ARMS.index(arm), rep)
    sig, rho, label, tip = G.make_trajectory(arm, W, n, seed)
    r = np.empty(W); xi = np.empty(W); cx = np.empty(W); tau = np.empty(W); op = np.empty(W)
    phi_ref = None
    for w in range(W):
        seg = np.ascontiguousarray(sig[:, w * WL:(w + 1) * WL])
        ph = extract_phases(seg, FS)
        r[w] = compute_icr(ph)
        phi_w = compute_phi(seg)
        if phi_ref is None:
            phi_ref = phi_w
        xi[w] = compute_xi(phi_w, phi_ref)
        cx[w] = compute_complexity_multichannel(seg)
        op[w] = _numpy_order_parameter(seg)
        if w + 1 >= 5:  # compute_tau_membrane exige >=5 valores de historia de r
            tau[w] = compute_tau_membrane(float(r[w]), r[:w + 1].copy(), float(xi[w]), 1.0, _CFG)
        else:
            tau[w] = np.nan
    # forward-fill de las primeras ventanas (sin historia suficiente) con el primer τ válido
    first_valid = np.argmax(np.isfinite(tau))
    tau[:first_valid] = tau[first_valid]
    return dict(arm=arm, rep=rep, label=int(label), tip=int(tip),
                r=r, xi=xi, cx=cx, tau=tau, op=op)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    tier = G.tier_from_args(args)
    design = G.build_design(tier=tier)
    W, M, n = design["W"], design["M"], design["n_channels"]

    run_dir = new_run_dir("J-ROC")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    tasks = [(arm, rep, W, n) for arm in G.ARMS for rep in range(M)]
    total = len(tasks)
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        for i, res in enumerate(ex.map(measure_trajectory, tasks), 1):
            results.append(res)
            if i % max(1, total // 10) == 0:
                print(f"  {i}/{total} trayectorias  ({int(time.time()-t0)}s)")

    # empaquetar arreglos (orden estable por arm, rep)
    results.sort(key=lambda d: (G.ARMS.index(d["arm"]), d["rep"]))
    arms = np.array([d["arm"] for d in results])
    labels = np.array([d["label"] for d in results])
    tips = np.array([d["tip"] for d in results])
    R = np.stack([d["r"] for d in results]); XI = np.stack([d["xi"] for d in results])
    CX = np.stack([d["cx"] for d in results]); TAU = np.stack([d["tau"] for d in results])
    OP = np.stack([d["op"] for d in results])
    np.savez_compressed(run_dir / "raw" / "results.npz",
                        arms=arms, labels=labels, tips=tips, R=R, XI=XI, CX=CX, TAU=TAU, OP=OP,
                        W=W, M=M, roll_k=design["roll_k"])
    print(f"[J-ROC] listo en {int(time.time()-t0)}s -> {run_dir}")
    print(f"[J-ROC] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
