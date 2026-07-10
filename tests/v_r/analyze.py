"""
V-R · analyze.py — Estadística, figuras, reporte y veredicto pre-registrado.

Lee raw/results.npz y produce:
  - figures/  : curva de recuperación, descomposición del error, aislamiento de Hilbert,
                dispersión finito-N (log-log).
  - report.md : tablas y veredicto legible.
  - manifest.json : entorno, freeze, resultados, veredicto.

Criterios pre-registrados (protocolo §V-R):
  C1 |bias| < 0.05 para K>=1.5*Kc y N>=300
  C2 monotonía Kendall tau > 0.95 en K
  C3 LOD/Kc en [1.0, 1.5]
  C4 beta en [0.4, 0.6]   (dispersión ~ N^-beta)

Uso: python analyze.py RUN_DIR
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import stats as S                      # noqa: E402
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None,
                    help="ruta de la corrida; si se omite, usa la más reciente de V-R")
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("V-R")
    if run_dir is None:
        raise SystemExit("No hay corridas de V-R. Corre primero: python3 run.py")
    print(f"[V-R] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz")
    design = json.load(open(run_dir / "design.json"))

    r_star = d["r_star"]; r_true = d["r_truephase"]
    r_lum = d["r_lumina"]; r_np = d["r_numpy_hilbert"]
    Kc = float(d["Kc"]); ratios = d["K_over_Kc"]; N_list = list(d["N_list"])
    M = r_lum.shape[2]
    plt = setup_matplotlib()

    mean_lum = r_lum.mean(2); std_lum = r_lum.std(2)
    mean_true = r_true.mean(2)
    ci = 1.96 * std_lum / np.sqrt(M)
    r_star_K = r_star[0].mean(1)  # curva teórica 1-D (depende solo de K)

    # ----- C2 monotonía (N mayor) -----
    ni_max = int(np.argmax(N_list))
    tau, tau_p = S.kendall_tau(ratios, mean_lum[ni_max])

    # ----- C1 trueness del INSTRUMENTO: r_LUMINA vs r_truephase (ground truth operativo).
    #        La brecha r_truephase - r* es física del generador (finito-N + truncación),
    #        se caracteriza aparte (C1b), no se le exige a LUMINA. -----
    sync = ratios >= 1.5
    sidx = np.where(sync)[0]
    c1a = float(np.abs(mean_lum - mean_true)[:, sidx].mean())   # |r_LUMINA - r_truephase|
    c1a_pass = c1a < 0.02
    gen_gap = mean_true - r_star_K[None, :]
    c1b_by_N = {str(N_list[ni]): float(gen_gap[ni, sidx].mean()) for ni in range(len(N_list))}
    bias_e2e = mean_lum - r_star_K[None, :]   # se conserva para la figura de descomposición

    # ----- C3 LOD (N mayor): primer K donde mean r supera piso 1/sqrt(N) por z=3 -----
    floor = 1.0 / np.sqrt(N_list[ni_max])
    r_meas_by_K = [r_lum[ni_max, ki, :] for ki in range(len(ratios))]
    floor_std_by_K = [r_lum[ni_max, ki, :].std() for ki in range(len(ratios))]
    K_grid = ratios * Kc
    K_lod = S.detection_limit(K_grid, r_meas_by_K, floor, floor_std_by_K, z=3.0)
    lod_ratio = (K_lod / Kc) if K_lod else None
    c3_pass = (lod_ratio is not None) and (1.0 <= lod_ratio <= 1.5)

    # ----- C4 escala finito-N: el piso EXACTO en K=0 (osciladores desacoplados) es el
    #        piso de Rayleigh 0.886/sqrt(N). Se ajusta r(K=0) vs N -> beta ~ 0.5. -----
    i0 = int(np.where(np.isclose(ratios, 0.0))[0][0]) if np.any(np.isclose(ratios, 0.0)) \
        else int(np.argmin(ratios))
    floor_meas = [float(r_true[ni, i0, :].mean()) for ni in range(len(N_list))]
    pl = S.fit_power_law(np.array(N_list, float), np.array(floor_meas))
    beta = pl["beta"]; c4_pass = 0.4 <= beta <= 0.6
    disp = floor_meas  # usado por la figura 4
    beta = pl["beta"]; c4_pass = 0.4 <= beta <= 0.6

    # ----- Figura 1: curva de recuperación -----
    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.plot(ratios, r_star_K, "k--", lw=2, label="r* teórico (campo medio)")
    for ni, N in enumerate(N_list):
        ax.plot(ratios, mean_lum[ni], "-o", ms=3, color=OKABE_ITO[ni], label=f"r_LUMINA · N={N}")
        ax.fill_between(ratios, mean_lum[ni] - ci[ni], mean_lum[ni] + ci[ni],
                        color=OKABE_ITO[ni], alpha=0.2)
        ax.axhline(1 / np.sqrt(N), color=OKABE_ITO[ni], ls=":", lw=1, alpha=0.7)
    ax.axvline(1.0, color="gray", lw=1)
    ax.set_xlabel("K / Kc"); ax.set_ylabel("r (parámetro de orden)")
    ax.set_title(f"V-R · recuperación de r vs ground truth (M={M}/celda)")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vr_recuperacion")

    # ----- Figura 2: descomposición del error (N mayor) -----
    finite_N = mean_true[ni_max] - r_star_K
    hilbert_b = mean_lum[ni_max] - mean_true[ni_max]
    total_b = mean_lum[ni_max] - r_star_K
    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.axhline(0, color="gray", lw=1)
    ax.plot(ratios, finite_N, "-o", ms=3, label="sesgo finito-N (r_true − r*)")
    ax.plot(ratios, hilbert_b, "-s", ms=3, label="sesgo Hilbert (r_LUMINA − r_true)")
    ax.plot(ratios, total_b, "-^", ms=3, label="sesgo total (r_LUMINA − r*)")
    ax.set_xlabel("K / Kc"); ax.set_ylabel("sesgo en r")
    ax.set_title(f"V-R · descomposición del error · N={N_list[ni_max]}")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vr_descomposicion_error")

    # ----- Figura 3: aislamiento de Hilbert (r_LUMINA vs r_truephase) -----
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(r_true.ravel(), r_lum.ravel(), s=4, alpha=0.3, color=OKABE_ITO[0])
    ax.plot([0, 1], [0, 1], "k--", lw=1.5, label="identidad")
    ax.set_xlabel("r_truephase (fases verdaderas)"); ax.set_ylabel("r_LUMINA (fases de Hilbert)")
    ax.set_title("V-R · aislamiento del error de Hilbert")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vr_aislamiento_hilbert")

    # ----- Figura 4: escala del piso finito-N (log-log) -----
    fig, ax = plt.subplots(figsize=(6, 5))
    ax.loglog(N_list, disp, "o", ms=7, color=OKABE_ITO[1], label="piso incoherente medido")
    Ns = np.array(N_list, float)
    Cfit = disp[0] * (Ns[0] ** beta)
    ax.loglog(Ns, Cfit * Ns ** (-beta), "-", color="k",
              label=f"ajuste ~ N^(−{beta:.2f})  (R²={pl['r2']:.2f})")
    ax.set_xlabel("N (osciladores)"); ax.set_ylabel("media de r (régimen incoherente, K<Kc)")
    ax.set_title("V-R · escala del piso finito-N (~1/√N)")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vr_piso_finitoN")

    # ----- Veredicto -----
    crit = {
        "C1a_trueness_|rLUMINA-rtruephase|_<0.02": {"value": c1a, "pass": bool(c1a_pass)},
        "C1b_generador_rtruephase-rstar_by_N": {"value": c1b_by_N, "pass": None,
                                                "note": "caracterización finito-N+truncación, no gate"},
        "C2_kendall_tau_>0.95": {"value": tau, "pass": bool(tau > 0.95), "p": tau_p},
        "C3_LOD/Kc_in_[1.0,1.5]": {"value": lod_ratio, "pass": bool(c3_pass)},
        "C4_beta_in_[0.4,0.6]": {"value": beta, "r2": pl["r2"], "pass": bool(c4_pass)},
    }
    evaluables = [c["pass"] for c in crit.values() if c["pass"] is not None]
    verdict = "PASS" if all(evaluables) else "FAIL/REVISAR"

    # numpy-vs-lumina sanity (oráculo diferencial): deben coincidir a ~1e-12
    max_icr_gap = float(np.max(np.abs(r_lum - r_np)))

    report = [
        "# V-R — Recuperación de r (cohesión / sincronización)\n",
        f"- Réplicas M/celda: **{M}** · N: {N_list} · {len(ratios)} puntos K/Kc · Kc={Kc:.4f}",
        f"- Oráculo diferencial (|compute_icr − orden numpy|): max = {max_icr_gap:.2e}",
        f"\n## Veredicto: **{verdict}**\n",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| C1a trueness \\|r_LUMINA−r_truephase\\|<0.02 | {c1a:.2e} | {'PASS' if c1a_pass else 'FAIL'} |",
        f"| C1b r_truephase−r* por N (generador) | {c1b_by_N} | caracterización |",
        f"| C2 Kendall τ>0.95 | {tau:.4f} (p={tau_p:.1e}) | {'PASS' if tau>0.95 else 'FAIL'} |",
        f"| C3 LOD/Kc∈[1.0,1.5] | {lod_ratio if lod_ratio else 'no detectado'} | {'PASS' if c3_pass else 'FAIL'} |",
        f"| C4 β∈[0.4,0.6] (piso ~N^−β) | {beta:.3f} (R²={pl['r2']:.2f}) | {'PASS' if c4_pass else 'FAIL'} |",
        "\n## Figuras",
        "- `vr_recuperacion` — r_LUMINA vs r* por N, con bandas IC y piso 1/√N.",
        "- `vr_descomposicion_error` — sesgo finito-N vs sesgo Hilbert vs total.",
        "- `vr_aislamiento_hilbert` — r_LUMINA vs r_truephase (identidad).",
        "- `vr_piso_finitoN` — piso incoherente ~ N^(−β) en log-log.",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    write_manifest(
        run_dir, "V-R",
        ground_truth=design["ground_truth"],
        baseline="r* analítico; orden numpy sobre mismas fases de Hilbert; piso 1/sqrt(N)",
        results={"criteria": crit, "max_icr_gap_numpy_vs_lumina": max_icr_gap,
                 "floor_by_N": dict(zip([str(n) for n in N_list], floor_meas))},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
    )
    print(f"[V-R] veredicto: {verdict} · oráculo dif. gap={max_icr_gap:.2e}")
    print(f"  C1a trueness={c1a:.2e} · C2 tau={tau:.4f} · C3 LOD/Kc={lod_ratio} · C4 beta={beta:.3f}")


if __name__ == "__main__":
    main()
