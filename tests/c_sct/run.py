"""
C-SCT · run.py — Medición: SCT y sus 4 componentes (motor congelado) + oráculos independientes.

Por cada (dominio, réplica):
    sct = compute_sct(X, fs, base_params)            (LUMINA: total + 4 componentes en pts)
    oráculos numpy independientes (NO importan compute_sct):
        orc_phi  = 30 · Φ-stability por PCA-segmento (réplica del oráculo de C-PHI-STAB)
        orc_snr  = 25 · SNR(Welch peak/median, cap 20 dB)
        orc_stat = 20 · fracción estacionaria por split-half (mean & var)
    sum_gap = | (phi+r+snr+stat) − sct |             (invariante de composición del motor)

`base_params` se construye con el patrón canónico del motor (compute_phi + r de Hilbert/ICR;
umbrales derivados). El oráculo de estacionariedad reproduce la ruta split-half; si statsmodels
está presente, el motor añade ADF y el oráculo se reporta como caracterización (no compuerta).

Uso: python3 run.py [RUN_DIR] | --quick | --full [--jobs N]
"""
from __future__ import annotations
import sys, json, argparse, pathlib, time
import numpy as np
from scipy.signal import welch

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402

ensure_lumina_path()
from lumina.core.phases import compute_phi, extract_phases, compute_icr   # noqa: E402
from lumina.doc.validator import compute_sct                              # noqa: E402
from lumina.doc.models import BaseParameterSet                            # noqa: E402

import importlib.util as _ilu
_spec = _ilu.spec_from_file_location("csct_gen", pathlib.Path(__file__).resolve().parent / "generate.py")
csct_gen = _ilu.module_from_spec(_spec); _spec.loader.exec_module(csct_gen)

try:
    import statsmodels  # noqa: F401
    STATSMODELS = True
except Exception:
    STATSMODELS = False


def build_base_params(signals, fs):
    """Patrón canónico del motor (tests/doc): φ baseline + r de referencia + umbrales."""
    phi = compute_phi(signals.astype(np.float64))
    try:
        r = compute_icr(extract_phases(signals.astype(np.float64), fs))
    except Exception:
        r = 0.5
    r_sub = max(0.01, min(r - 0.15, r - 0.05))
    r_super = min(0.99, max(r + 0.15, r + 0.05))
    return BaseParameterSet(
        phi_baseline=phi.tolist(), phi_stability=0.8, r_ref=r,
        r_sub_threshold=r_sub, r_super_threshold=r_super,
        K_matrix=[[0.0] * signals.shape[0]] * signals.shape[0],
        r_distribution=[r] * 10, n_windows_analyzed=10,
    )


# ----- Oráculos independientes (numpy puro) -----
def _phi_numpy(sig):
    c = sig - sig.mean(axis=1, keepdims=True)
    U, _, _ = np.linalg.svd(c, full_matrices=False)
    v = U[:, 0] / np.linalg.norm(U[:, 0])
    return -v if v[0] < 0 else v


def oracle_phi_stability(signals, n_segments=10):
    """Réplica exacta de _compute_phi_stability (segmentación + guard + |cos| + media + clip)."""
    signals = signals.astype(np.float64)
    n_signals, n_samples = signals.shape
    seg_len = n_samples // n_segments
    if seg_len < n_signals:
        n_segments = max(2, n_samples // n_signals); seg_len = n_samples // n_segments
    try:
        phi_full = _phi_numpy(signals)
    except Exception:
        return 0.0
    cs = []
    for k in range(n_segments):
        start = k * seg_len; end = start + seg_len
        if end > n_samples:
            break
        segment = signals[:, start:end]
        if segment.shape[1] < segment.shape[0]:
            continue
        try:
            cs.append(abs(float(np.dot(_phi_numpy(segment), phi_full))))
        except Exception:
            continue
    if not cs:
        return 0.0
    return float(np.clip(np.mean(cs), 0.0, 1.0))


def oracle_snr(signals, fs):
    """Réplica de _compute_snr: por canal Welch peak/median (dB), media, cap 20 dB -> [0,1]."""
    vals = []
    for i in range(signals.shape[0]):
        _, psd = welch(signals[i], fs=fs)
        if len(psd) <= 1:
            vals.append(0.0); continue
        peak = float(np.max(psd[1:])); floor = float(np.median(psd[1:])) + 1e-12
        snr_lin = peak / floor
        vals.append(float(10.0 * np.log10(snr_lin)) if snr_lin > 0 else 0.0)
    snr_mean = float(np.mean(vals))
    return float(np.clip(snr_mean / 20.0, 0.0, 1.0))


def oracle_stationary_fraction(signals):
    """Réplica de la ruta split-half de _fraction_stationary (mean_ratio<0.5 y var_ratio<2)."""
    n_signals, n_samples = signals.shape
    half = n_samples // 2; n_pass = 0
    for i in range(n_signals):
        sig = signals[i]; a = sig[:half]; b = sig[half:]
        std_full = float(np.std(sig))
        if std_full < 1e-10:
            n_pass += 1; continue
        mean_ratio = abs(float(np.mean(a)) - float(np.mean(b))) / std_full
        s1, s2 = float(np.std(a)), float(np.std(b))
        var_ratio = max(s1, s2) / (min(s1, s2) + 1e-12)
        if (mean_ratio < 0.5) and (var_ratio < 2.0):
            n_pass += 1
    return float(n_pass / n_signals) if n_signals > 0 else 0.0


def measure_one(task):
    (di, domain, rep, cfg, seed) = task
    ensure_lumina_path()
    from lumina.doc.validator import compute_sct
    S, fs = csct_gen.make_domain(domain, cfg["n_channels"], cfg["T"], cfg["fs"], cfg["f0"], seed)
    bp = build_base_params(S, fs)
    sct = compute_sct(S, fs, bp)
    phi_s = float(sct.phi_stability_score); r_s = float(sct.r_predictability_score)
    snr_s = float(sct.snr_score); stat_s = float(sct.stationarity_score); total = float(sct.sct_score)
    # El motor redondea cada componente a 4 decimales (compute_sct) para preservar el invariante
    # de suma; el oráculo replica ese redondeo para una comparación apples-to-apples.
    orc_phi = round(30.0 * oracle_phi_stability(S), 4)
    orc_snr = round(25.0 * oracle_snr(S, fs), 4)
    orc_stat = round(20.0 * oracle_stationary_fraction(S), 4)
    sum_gap = abs((phi_s + r_s + snr_s + stat_s) - total)
    return (di, rep, total, phi_s, r_s, snr_s, stat_s, orc_phi, orc_snr, orc_stat, sum_gap)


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
        design = csct_gen.build_design(tier=csct_gen.tier_from_args(args))
        run_dir = new_run_dir("C-SCT"); json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    domains = design["domains"]; M = design["M"]
    cfg = {"n_channels": design["n_channels"], "T": design["T"], "fs": design["fs"], "f0": design["f0"]}
    base = design["base_seed"]
    tasks = [(di, dom, rep, cfg, csct_gen.seed_for(base, di, rep))
             for di, dom in enumerate(domains) for rep in range(M)]

    rows = []
    t0 = time.time()
    print(f"[C-SCT] tier={design.get('tier','?')} · {len(tasks)} tareas · dominios={domains} · "
          f"statsmodels={'sí' if STATSMODELS else 'no'} · jobs={args.jobs}")
    if args.jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            for i, res in enumerate(ex.map(measure_one, tasks, chunksize=8)):
                rows.append(res)
                if (i + 1) % max(1, len(tasks) // 10) == 0:
                    print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")
    else:
        for i, task in enumerate(tasks):
            rows.append(measure_one(task))
            if (i + 1) % max(1, len(tasks) // 10) == 0:
                print(f"  {i+1}/{len(tasks)}  ({time.time()-t0:.0f}s)")

    rows = np.array(rows, dtype=float)
    np.savez_compressed(run_dir / "raw" / "results.npz", rows=rows,
                        domains=np.array(domains), statsmodels=np.array([STATSMODELS]))
    print(f"[C-SCT] listo en {time.time()-t0:.0f}s -> {run_dir}")
    print("[C-SCT] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
