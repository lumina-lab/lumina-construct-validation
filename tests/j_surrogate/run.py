"""
J-SURROGATE · run.py — Mide el instrumento (motor CONGELADO) sobre cada serie real y su
ensamble surrogate IAAFT. Por serie calcula, para las 4 métricas, el estadístico de NIVEL
propio del constructo (computado por LUMINA) sobre la real y sobre cada surrogate, y guarda
el p-valor bilateral por percentil + la verificación del oráculo (espectro + amplitudes).

Nulo por métrica (decisión de diseño, ver generate.py / FINDINGS.md · CC-005):
  r    -> IAAFT MULTIVARIADO (preserva espectro cruzado / fase relativa)
  ξ,ν,τ_m -> IAAFT univariado (canal a canal)

No modifica el motor ni lib/. Paraleliza por serie (--jobs). --quick = humo (NO veredicto).
"""
from __future__ import annotations
import sys, json, argparse, time, pathlib
import numpy as np
from concurrent.futures import ProcessPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
CV = HERE.parents[1]
sys.path.insert(0, str(CV))
sys.path.insert(0, str(HERE))
from lib.harness import ensure_lumina_path, new_run_dir  # noqa: E402
import generate as G  # noqa: E402

ensure_lumina_path()
from lumina.core.phases import extract_phases, compute_icr, compute_phi  # noqa: E402
from lumina.core.trajectory import compute_xi, compute_tau_membrane      # noqa: E402
from lumina.core.complexity import compute_complexity_multichannel       # noqa: E402
from lumina.core.contracts import TauMConfig                             # noqa: E402

_CFG = TauMConfig()


# ---------------- estadísticos de NIVEL por constructo (vía el motor) ----------------

def stat_r(X):
    """r = parámetro de orden de Kuramoto sobre la serie completa (compute_icr)."""
    return float(compute_icr(extract_phases(np.ascontiguousarray(X), G.FS)))


def stat_xi(X):
    """ξ-familia = fracción de energía capturada por el eje φ de LUMINA (compute_phi).
    Mide 'identidad / modo dominante' como escalar anclado al motor: qué tan concentrada
    está la señal multicanal sobre su primer eje LUMINA. Ruido lineal sin modo común → baja."""
    phi = compute_phi(np.ascontiguousarray(X))          # (n_ch,) eje dominante de LUMINA
    Xc = X - X.mean(axis=1, keepdims=True)
    proj = phi @ Xc                                      # (T,) energía sobre φ
    num = float(np.sum(proj ** 2))
    den = float(np.sum(Xc ** 2)) + 1e-12
    return num / den


def stat_nu(X):
    """ν-familia = SampEn media por canal (compute_complexity_multichannel). Estadístico
    canónico de no-linealidad de la tradición surrogate (Theiler 1992)."""
    return float(compute_complexity_multichannel(np.ascontiguousarray(X)))


def stat_tau(X, n_windows, window_len):
    """τ_m terminal sobre una trayectoria de ventanas de la serie (τ_m exige historia de r≥5).
    r_history se acumula ventana a ventana con el motor; ξ por ventana vs φ de la 1ª ventana."""
    r_hist = []
    xi_last = 1.0
    phi_ref = None
    tau_val = np.nan
    for w in range(n_windows):
        seg = np.ascontiguousarray(X[:, w * window_len:(w + 1) * window_len])
        if seg.shape[1] < 10:
            break
        r_w = compute_icr(extract_phases(seg, G.FS))
        r_hist.append(float(r_w))
        phi_w = compute_phi(seg)
        if phi_ref is None:
            phi_ref = phi_w
        xi_last = compute_xi(phi_w, phi_ref)
        if len(r_hist) >= 5:
            tau_val = compute_tau_membrane(float(r_w), np.array(r_hist), float(xi_last), 1.0, _CFG)
    return float(tau_val) if np.isfinite(tau_val) else 0.0


def measure_all(X, n_windows, window_len):
    return {"r": stat_r(X), "xi": stat_xi(X), "nu": stat_nu(X),
            "tau": stat_tau(X, n_windows, window_len)}


# ---------------- oráculo diferencial (espectro + amplitudes) ----------------

def _cross_coherence(A):
    """Coherencia media (magnitud) entre el canal 0 y los demás, sobre frecuencias. Proxy escalar
    del espectro cruzado, independiente del motor."""
    F = np.fft.rfft(A, axis=1)
    c = []
    for k in range(1, A.shape[0]):
        num = np.abs(np.mean(F[0] * np.conj(F[k])))
        den = np.sqrt(np.mean(np.abs(F[0]) ** 2) * np.mean(np.abs(F[k]) ** 2))
        c.append(num / (den + 1e-12))
    return float(np.mean(c))


def oracle_uni(X, surr):
    """Oráculo del nulo UNIVARIADO (ν): preserva periodograma por canal + distribución de
    amplitudes. Devuelve (corr_periodograma, |amp ordenada diff|máx)."""
    pr = np.abs(np.fft.rfft(X, axis=1)) ** 2
    ps = np.abs(np.fft.rfft(surr, axis=1)) ** 2
    corr = float(np.mean([np.corrcoef(pr[c], ps[c])[0, 1] for c in range(X.shape[0])]))
    amp = float(np.max(np.abs(np.sort(X, axis=1) - np.sort(surr, axis=1))))
    return corr, amp


def oracle_multi(X, surr):
    """Oráculo del nulo MULTIVARIADO (r,ξ,τ_m): preserva periodograma por canal + espectro cruzado
    (coherencia). Devuelve (corr_periodograma, |Δcoherencia cruzada|)."""
    pr = np.abs(np.fft.rfft(X, axis=1)) ** 2
    ps = np.abs(np.fft.rfft(surr, axis=1)) ** 2
    corr = float(np.mean([np.corrcoef(pr[c], ps[c])[0, 1] for c in range(X.shape[0])]))
    dcoh = float(abs(_cross_coherence(X) - _cross_coherence(surr)))
    return corr, dcoh


# ---------------- trabajo por serie ----------------

def process_series(task):
    family, rep, n_surr, T, n_windows, window_len = task
    seed = G.series_seed(G.PREREGISTERED_BASE_SEED, family, rep)
    X = G.SIGNAL_FUNCS[family](T, seed)
    base_rng = np.random.default_rng(seed ^ 0x9E3779B9)

    real = measure_all(X, n_windows, window_len)

    # surrogates: MULTIVARIADO para las métricas cruzadas (r, ξ, τ_m); UNIVARIADO para ν (intra-canal)
    surr_multi = G.make_surrogates(X, n_surr, "multi", np.random.default_rng(base_rng.integers(0, 2**63 - 1)))
    surr_uni = G.make_surrogates(X, n_surr, "uni", np.random.default_rng(base_rng.integers(0, 2**63 - 1)))

    # oráculo sobre 1 surrogate de cada tipo (representativo; barato)
    corr_m, dcoh_m = oracle_multi(X, surr_multi[0])
    corr_u, amp_u = oracle_uni(X, surr_uni[0])

    # métricas CRUZADAS contra el nulo multivariado
    r_surr = np.array([stat_r(s) for s in surr_multi])
    xi_surr = np.array([stat_xi(s) for s in surr_multi])
    tau_surr = np.array([stat_tau(s, n_windows, window_len) for s in surr_multi])
    # métrica INTRA-canal contra el nulo univariado
    nu_surr = np.array([stat_nu(s) for s in surr_uni])

    def two_sided_p(real_val, surr_vals):
        # p bilateral por rango: 2*min(frac>=, frac<=), corregido +1 (Davison-Hinkley)
        m = surr_vals.size
        ge = (np.sum(surr_vals >= real_val) + 1) / (m + 1)
        le = (np.sum(surr_vals <= real_val) + 1) / (m + 1)
        return float(min(1.0, 2.0 * min(ge, le)))

    p = {"r": two_sided_p(real["r"], r_surr),
         "xi": two_sided_p(real["xi"], xi_surr),
         "nu": two_sided_p(real["nu"], nu_surr),
         "tau": two_sided_p(real["tau"], tau_surr)}

    return dict(family=family, rep=rep, is_null=(family in G.FPR_FAMILIES),
                real=real, p=p,
                surr_mean={"r": float(r_surr.mean()), "xi": float(xi_surr.mean()),
                           "nu": float(nu_surr.mean()), "tau": float(tau_surr.mean())},
                oracle={"corr_multi": corr_m, "dcoh_multi": dcoh_m,
                        "corr_uni": corr_u, "amp_uni": amp_u})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    tier = G.tier_from_args(args)
    design = G.build_design(tier=tier)
    n_surr = design["n_surr"]; T = design["T"]
    n_windows = design["n_windows"]; window_len = design["window_len"]

    run_dir = new_run_dir("J-SURROGATE")
    json.dump(design, open(run_dir / "design.json", "w"), indent=2)

    tasks = []
    for fam in G.FPR_FAMILIES:
        for rep in range(design["n_null_per_family"]):
            tasks.append((fam, rep, n_surr, T, n_windows, window_len))
    for fam in G.POWER_FAMILIES:
        for rep in range(design["n_struct_per_family"]):
            tasks.append((fam, rep, n_surr, T, n_windows, window_len))

    total = len(tasks)
    print(f"[J-SURROGATE] tier={tier} · {total} series · {n_surr} surrogates/serie · jobs={args.jobs}")
    t0 = time.time()
    results = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        for i, res in enumerate(ex.map(process_series, tasks), 1):
            results.append(res)
            if i % max(1, total // 20) == 0:
                el = int(time.time() - t0)
                eta = int(el / i * (total - i))
                print(f"  {i}/{total}  ({el}s, ETA ~{eta}s)")

    json.dump(results, open(run_dir / "raw" / "series_results.json", "w"), default=float)
    print(f"[J-SURROGATE] listo en {int(time.time()-t0)}s -> {run_dir}")
    print(f"[J-SURROGATE] ahora corre:  python3 analyze.py")


if __name__ == "__main__":
    main()
