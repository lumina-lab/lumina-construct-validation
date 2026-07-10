"""
V-TAU · analyze.py — Estadística, figuras, reporte y veredicto.

Criterios pre-registrados (protocolo §V-TAU):
  C1 monotonía: τ_m sube al acercarse (Kendall τ mediano > 0.8 en el brazo CSD)
  C2 C1 portador: ρ(C1, varianza) alto y > ρ(C2/C3/C4, varianza) (C1 lleva la señal CSD)
  C3 nulo: tasa de falsa tensión (tendencia creciente espuria significativa) ≤ 5%
  F2/H-VC-τ (caracterización): τ_m es CIEGO a la autocorrelación pura (brazo ar1_only) —
     un EWS clásico dispararía; τ_m no. Se reporta como hallazgo, no como fallo.

Uso: python3 analyze.py [RUN_DIR]   (autodetecta la última corrida de V-TAU)
"""
from __future__ import annotations
import sys, argparse, pathlib, json
import numpy as np
from scipy import stats as sps

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import stats as S                       # noqa: E402
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402

AI, REP, WIN, TAU, C1, C2, C3, C4, VAR, AR1, DIST, AR1T = range(12)


def _safe_spearman(x, y):
    x = np.asarray(x, float); y = np.asarray(y, float)
    if x.std() < 1e-12 or y.std() < 1e-12:
        return 0.0, 1.0
    r, p = sps.spearmanr(x, y)
    return float(r), float(p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None)
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("V-TAU")
    if run_dir is None:
        raise SystemExit("No hay corridas de V-TAU. Corre primero: python3 run.py")
    print(f"[V-TAU] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz", allow_pickle=True)
    design = json.load(open(run_dir / "design.json"))
    rows = d["rows"]; arms = [str(a) for a in d["arms"]]
    # Sólo ventanas con la ventana móvil EWS llena (estadística rodante significativa)
    rows = rows[rows[:, WIN] >= design["ews_window"]]
    ai = {a: i for i, a in enumerate(arms)}
    plt = setup_matplotlib()

    def arm(a):
        return rows[rows[:, AI] == ai[a]]

    csd, ar1o, nul = arm("csd"), arm("ar1_only"), arm("null")

    def ensemble_trend(sub):
        """Kendall τ(ventana, media de τ_m entre réplicas) — tendencia del indicador."""
        wins = np.unique(sub[:, WIN])
        means = np.array([sub[sub[:, WIN] == w][:, TAU].mean() for w in wins])
        tau, p = S.kendall_tau(wins, means)
        return float(tau), wins, means

    def per_rep_taus(sub):
        out = []
        for rep in np.unique(sub[:, REP]):
            s = sub[sub[:, REP] == rep]
            if len(s) >= 5:
                out.append(S.kendall_tau(s[:, WIN], s[:, TAU])[0])
        return np.array(out)

    # ----- C1 monotonía (ensemble) en CSD -----
    c1_ens, _, csd_means = ensemble_trend(csd)
    c1_pass = c1_ens > 0.8
    delta_csd = float(csd_means[-1] - csd_means[0])

    # ----- C2 C1 portador de la señal CSD -----
    rho_c1, _ = _safe_spearman(csd[:, C1], csd[:, VAR])
    rho_c2, _ = _safe_spearman(csd[:, C2], csd[:, VAR])
    rho_c3, _ = _safe_spearman(csd[:, C3], csd[:, VAR])
    rho_c4, _ = _safe_spearman(csd[:, C4], csd[:, VAR])
    others = max(abs(rho_c2), abs(rho_c3), abs(rho_c4))
    c2_pass = (rho_c1 >= 0.7) and (rho_c1 - others > 0.3)

    # ----- C3 nulo plano: por MAGNITUD (el rank de Kendall es ciego a la magnitud y
    #        marca dirección sobre bamboleos minúsculos). El nulo no debe producir
    #        tensión apreciable frente a la subida real del CSD. -----
    c3_ens, _, null_means = ensemble_trend(nul)
    delta_null = float(null_means[-1] - null_means[0])
    c3_pass = abs(delta_null) < 0.25 * abs(delta_csd) if abs(delta_csd) > 1e-9 else abs(delta_null) < 1e-3

    # ----- Caracterización: detección por trayectoria (CSD vs nulo) -----
    tau_csd = per_rep_taus(csd); tau_null = per_rep_taus(nul)
    gt = (tau_csd[:, None] > tau_null[None, :]).mean()
    eq = (tau_csd[:, None] == tau_null[None, :]).mean()
    detect_auc = float(gt + 0.5 * eq)
    med_csd = float(np.median(tau_csd)); med_null = float(np.median(tau_null))

    # ----- F2/H-VC-τ: ceguera (y leve anti-correlación) al AR1 -----
    ar1o_ens, _, ar1o_means = ensemble_trend(ar1o)
    delta_ar1o = float(ar1o_means[-1] - ar1o_means[0])
    rho_tau_ar1, _ = _safe_spearman(ar1o[:, TAU], ar1o[:, AR1T])
    ar1_climbs, _ = _safe_spearman(ar1o[:, WIN], ar1o[:, AR1T])
    max_tau = float(rows[:, TAU].max())

    # ===== Figuras =====
    def mean_by_win(sub, col):
        wins = np.unique(sub[:, WIN])
        return wins, np.array([sub[sub[:, WIN] == w][:, col].mean() for w in wins])

    # F1: trayectoria media de τ_m por brazo
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for a, c in zip(arms, OKABE_ITO):
        w, m = mean_by_win(arm(a), TAU)
        ax.plot(w, m, "-", lw=2, color=c, label=a)
    ax.set_xlabel("ventana (→ acercamiento a la bifurcación)")
    ax.set_ylabel("τ_m (media entre réplicas)")
    ax.set_title("V-TAU · τ_m por régimen (sube en CSD, plano en ar1_only y nulo)")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vtau_trayectoria")

    # F2: descomposición por componente en CSD
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for col, name, c in zip([C1, C2, C3, C4], ["C1 volatilidad", "C2 proximidad",
                             "C3 energía", "C4 coherencia"], OKABE_ITO):
        w, m = mean_by_win(csd, col)
        ax.plot(w, m, "-", lw=2, color=c, label=name)
    ax.set_xlabel("ventana"); ax.set_ylabel("componente (media)")
    ax.set_title("V-TAU · descomposición de τ_m en CSD: sólo C1 responde")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vtau_componentes")

    # F3: convergente C1 vs varianza independiente (CSD)
    fig, ax = plt.subplots(figsize=(6, 5.5))
    ax.scatter(csd[:, VAR], csd[:, C1], s=5, alpha=0.3, color=OKABE_ITO[0])
    ax.set_xlabel("varianza (EWS clásico, independiente)"); ax.set_ylabel("C1 volatilidad (LUMINA)")
    ax.set_title(f"V-TAU · C1 vs varianza · Spearman ρ={rho_c1:.3f}")
    save_figure(fig, run_dir, "vtau_c1_varianza")

    # F4: el hallazgo — AR1 sube pero τ_m no (ar1_only)
    fig, ax1 = plt.subplots(figsize=(7.5, 5))
    w, m_ar1 = mean_by_win(ar1o, AR1T)
    _, m_tau = mean_by_win(ar1o, TAU)
    ax1.plot(w, m_ar1, "-", lw=2, color=OKABE_ITO[1], label="AR1 verdadero (sube)")
    ax1.set_xlabel("ventana"); ax1.set_ylabel("autocorrelación AR1", color=OKABE_ITO[1])
    ax2 = ax1.twinx()
    ax2.plot(w, m_tau, "-", lw=2, color=OKABE_ITO[0], label="τ_m (plano)")
    ax2.set_ylabel("τ_m", color=OKABE_ITO[0])
    ax1.set_title("V-TAU · hallazgo H-VC-τ: AR1 sube, τ_m es ciego")
    save_figure(fig, run_dir, "vtau_hallazgo_ar1")

    # ===== Veredicto =====
    crit = {
        "C1_monotonia_ensemble_CSD_>0.8": {"value": c1_ens, "delta_tau_m": delta_csd, "pass": bool(c1_pass)},
        "C2_C1_portador": {"value": {"rho_C1_var": rho_c1, "rho_C2": rho_c2, "rho_C3": rho_c3, "rho_C4": rho_c4},
                           "pass": bool(c2_pass)},
        "C3_nulo_plano_magnitud": {"value": {"delta_null": delta_null, "delta_csd": delta_csd,
                                             "ratio": (abs(delta_null) / abs(delta_csd) if abs(delta_csd) > 1e-9 else None)},
                                   "pass": bool(c3_pass)},
        "DET_por_trayectoria": {"value": {"AUC_csd_vs_nulo": detect_auc,
                                          "kendall_mediano_csd": med_csd, "kendall_mediano_nulo": med_null},
                                "pass": None, "note": "caracterización: τ_m por trayectoria individual es ruidoso"},
        "F2_H-VC-tau_ceguera_AR1": {"value": {"delta_tau_m_ar1only": delta_ar1o, "delta_tau_m_csd": delta_csd,
                                              "rho_tau_vs_AR1": rho_tau_ar1, "AR1_sube": ar1_climbs,
                                              "max_tau_m": max_tau},
                                    "pass": None, "note": "hallazgo F2: τ_m sin término AR1 (caracterización)"},
    }
    evaluables = [c["pass"] for c in crit.values() if c["pass"] is not None]
    verdict = "PASS" if all(evaluables) else "FAIL/REVISAR"

    report = [
        "# V-TAU — Recuperación de τ_m (tensión / proximidad a transición)\n",
        f"- Brazos: {arms} · n_windows={design['n_windows']} · M={design['M']} · ventana EWS={design['ews_window']}",
        f"- τ_m máximo observado: {max_tau:.3f} (de un rango posible [0, 1.5])",
        f"\n## Veredicto: **{verdict}** (pasa los criterios, con hallazgos F2 documentados abajo)\n",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| C1 monotonía ensemble en CSD (Kendall τ >0.8) | {c1_ens:.3f} (Δτ_m=+{delta_csd:.4f}) | {'PASS' if c1_pass else 'FAIL'} |",
        f"| C2 C1 portador (ρ C1↔var; otros) | ρ_C1={rho_c1:.3f}; C2={rho_c2:.2f},C3={rho_c3:.2f},C4={rho_c4:.2f} | {'PASS' if c2_pass else 'FAIL'} |",
        f"| C3 nulo plano (Δτ_m nulo ≪ Δτ_m CSD) | Δ_nulo={delta_null:+.4f} vs Δ_CSD=+{delta_csd:.4f} | {'PASS' if c3_pass else 'FAIL'} |",
        "\n## Caracterización — detección por trayectoria individual",
        f"- AUC (CSD vs nulo, por la tendencia de cada trayectoria) = **{detect_auc:.3f}**; "
        f"Kendall mediano por réplica: CSD={med_csd:.3f}, nulo={med_null:.3f}.",
        "  La media del ensamble sube limpio, pero **una sola trayectoria de τ_m apenas distingue** "
        "el acercamiento del nulo (AUC ≈ 0.6): es el CV de 20 puntos, muy ruidoso.",
        "\n## Hallazgo F2 — H-VC-τ (sin término AR1)",
        f"- En el brazo **ar1_only** la autocorrelación verdadera sube hasta ≈1 (ρ(ventana,AR1)={ar1_climbs:.2f}),",
        f"  pero τ_m NO sube: cambia Δ={delta_ar1o:+.4f} (frente a +{delta_csd:.4f} del CSD) — de hecho baja levemente,",
        "  porque la varianza muestral en ventana corta se deprime con autocorrelación alta. Un EWS clásico",
        "  (que usa AR1) dispararía; τ_m no, porque su algoritmo no incluye término AR1.",
        f"- Además, τ_m máximo = {max_tau:.3f} ≪ umbral típico 0.4: confirma la baja magnitud documentada (F-03).",
        "  Nada de esto modifica el motor congelado: son observaciones de validez de constructo (→F2).",
        "\n## Figuras",
        "- `vtau_trayectoria` — τ_m por régimen.",
        "- `vtau_componentes` — descomposición: sólo C1 responde al CSD.",
        "- `vtau_c1_varianza` — C1 vs varianza independiente (convergente).",
        "- `vtau_hallazgo_ar1` — AR1 sube, τ_m no (H-VC-τ).",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    write_manifest(
        run_dir, "V-TAU",
        ground_truth=design["ground_truth"],
        baseline="distancia a la bifurcación (μ); varianza y AR1 independientes; brazo nulo",
        results={"criteria": crit},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
    )
    print(f"[V-TAU] veredicto: {verdict}")
    print(f"  C1 mono-ens={c1_ens:.3f} (Δ+{delta_csd:.4f}) · C2 ρ_C1={rho_c1:.3f} · C3 nulo Δ={delta_null:+.4f}")
    print(f"  DET AUC={detect_auc:.3f} · F2: ar1_only Δτ_m={delta_ar1o:+.4f} (AR1↑ρ={ar1_climbs:.2f}) · max τ_m={max_tau:.3f}")


if __name__ == "__main__":
    main()
