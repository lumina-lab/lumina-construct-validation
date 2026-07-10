"""
C-PHI-STAB · analyze.py — Estadística, figuras, reporte y veredicto pre-registrado.

Criterios pre-registrados (protocolo v0.2 §C-PHI-STAB):
  C1  Φ-stability >= 0.95 en el brazo estable a SNR alto.
  C2  decrece monótona con θ (Kendall τ(θ, Φ-stability) <= -0.9) a SNR alto.
  C3  estable vs switch(90°): distribuciones disjuntas (P5 estable > P95 switch) a SNR alto.
  C4  oráculo diferencial: max |Φ-stability_LUMINA - Φ-stability_numpy| < 1e-6.
  C5  (caracterización, sin compuerta) Φ-stability(θ) vs predicción sin ruido; θ donde el
      aporte de 30 pts arrastraría el SCT bajo 40.

Uso: python3 analyze.py [RUN_DIR]   (autodetecta la última corrida de C-PHI-STAB)
"""
from __future__ import annotations
import sys, argparse, pathlib, json
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import stats as S                       # noqa: E402
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402

CI, ARM, THETA, NI, REP, PHI_L, PHI_O, PHI_C = range(8)
STABLE, DRIFT, SWITCH = 0, 1, 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None,
                    help="ruta de la corrida; si se omite, usa la más reciente de C-PHI-STAB")
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("C-PHI-STAB")
    if run_dir is None:
        raise SystemExit("No hay corridas de C-PHI-STAB. Corre primero: python3 run.py")
    print(f"[C-PHI-STAB] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz")
    design = json.load(open(run_dir / "design.json"))
    rows = d["rows"]; noises = list(d["noises"])
    thetas = [float(t) for t in design["thetas_deg"]]
    plt = setup_matplotlib()
    ni_hi = 0  # SNR alto = ruido mínimo (noises[0])

    def sel(arm=None, ni=None, theta=None):
        m = np.ones(len(rows), dtype=bool)
        if arm is not None:
            m &= rows[:, ARM] == arm
        if ni is not None:
            m &= rows[:, NI] == ni
        if theta is not None:
            m &= np.isclose(rows[:, THETA], theta)
        return rows[m]

    # ----- C1: Φ-stability >= 0.95 en estable a SNR alto -----
    st = sel(arm=STABLE, ni=ni_hi)[:, PHI_L]
    c1_mean = float(np.mean(st)); c1_med = float(np.median(st)); c1_p5 = float(np.percentile(st, 5))
    c1_pass = c1_mean >= 0.95

    # ----- C2: monotonía decreciente con θ en deriva, a SNR alto -----
    drift_means = []
    for t in thetas:
        v = sel(arm=DRIFT, ni=ni_hi, theta=t)[:, PHI_L]
        drift_means.append(float(np.mean(v)) if len(v) else np.nan)
    tau_theta, _ = S.kendall_tau(thetas, drift_means)
    c2_pass = tau_theta <= -0.9

    # ----- C3: estable vs switch(90°), distribuciones disjuntas a SNR alto -----
    sw = sel(arm=SWITCH, ni=ni_hi)[:, PHI_L]
    p5_stable = float(np.percentile(st, 5))
    p95_switch = float(np.percentile(sw, 95))
    c3_margin = p5_stable - p95_switch
    c3_pass = c3_margin > 0.0

    # ----- C4: oráculo diferencial (todas las condiciones y ruidos) -----
    max_oracle_gap = float(np.max(np.abs(rows[:, PHI_L] - rows[:, PHI_O])))
    c4_pass = max_oracle_gap < 1e-6

    # ----- C5: caracterización — predicción sin ruido y breakeven del SCT -----
    clean_means = []
    for t in thetas:
        v = sel(arm=DRIFT, ni=ni_hi, theta=t)[:, PHI_C]
        clean_means.append(float(np.mean(v)) if len(v) else np.nan)
    # Aporte de 30 pts y breakeven del SCT: 30·Φ-stab; aborta si SCT<40.
    # Con las otras 3 componentes aportando R pts, el breakeven es Φ* = (40-R)/30.
    # Solo tiene solución en [0,1] si R∈(10,40); con dominio limpio (R alto) Φ-stab NO puede
    # por sí sola abortar la calibración.
    breakeven = {}
    for R in (10, 15, 20, 25):
        phi_star = (40.0 - R) / 30.0
        if 0.0 < phi_star <= 1.0:
            theta_cross = next((t for t, m in zip(thetas, drift_means) if m < phi_star), None)
        else:
            theta_cross = None
        breakeven[f"R={R}"] = {"phi_star": phi_star,
                               "theta_cross_deg": (None if theta_cross is None else float(theta_cross))}

    # ===== Figuras =====
    # F1: Φ-stability vs θ por ruido (deriva) + predicción sin ruido
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for ni, noise in enumerate(noises):
        means = [float(np.mean(sel(arm=DRIFT, ni=ni, theta=t)[:, PHI_L])) for t in thetas]
        ax.plot(thetas, means, "-o", ms=4, color=OKABE_ITO[ni % 8], label=f"ruido={float(noise):.2f}")
    ax.plot(thetas, clean_means, "--", lw=2, color="k", label="predicción sin ruido")
    ax.axhline(0.95, color=OKABE_ITO[1], ls=":", lw=1.2, label="criterio C1 = 0.95")
    ax.set_xlabel("ángulo de deriva θ [°]"); ax.set_ylabel("Φ-stability (media)")
    ax.set_title("C-PHI-STAB · Φ-stability decrece con la deriva θ")
    ax.legend(fontsize=8); ax.set_ylim(0, 1.02)
    save_figure(fig, run_dir, "cphistab_vs_theta")

    # F2: distribuciones estable vs switch (a SNR alto)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.hist(st, bins=30, alpha=0.6, color=OKABE_ITO[2], label="estable", density=True)
    ax.hist(sw, bins=30, alpha=0.6, color=OKABE_ITO[1], label="switch(90°)", density=True)
    ax.axvline(p5_stable, color=OKABE_ITO[2], ls="--", lw=1.5, label=f"P5 estable={p5_stable:.3f}")
    ax.axvline(p95_switch, color=OKABE_ITO[1], ls="--", lw=1.5, label=f"P95 switch={p95_switch:.3f}")
    ax.set_xlabel("Φ-stability"); ax.set_ylabel("densidad")
    ax.set_title(f"C-PHI-STAB · estable vs switch (margen P5−P95 = {c3_margin:+.3f})")
    ax.legend(fontsize=8)
    save_figure(fig, run_dir, "cphistab_estable_vs_switch")

    # F3: oráculo diferencial
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(rows[:, PHI_O], rows[:, PHI_L], s=5, alpha=0.3, color=OKABE_ITO[0])
    ax.plot([0, 1], [0, 1], "k--", lw=1.5, label="identidad")
    ax.set_xlabel("Φ-stability PCA numpy (oráculo)"); ax.set_ylabel("Φ-stability LUMINA")
    ax.set_title(f"C-PHI-STAB · oráculo diferencial (gap máx = {max_oracle_gap:.1e})")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "cphistab_oraculo")

    # F4: aporte al SCT (30·Φ-stab) vs θ, con breakeven del umbral 40
    fig, ax = plt.subplots(figsize=(7.5, 5))
    contrib = [30.0 * m for m in drift_means]
    ax.plot(thetas, contrib, "-o", ms=5, color=OKABE_ITO[0], label="aporte Φ-stab = 30·Φ (a SNR alto)")
    for R, c in zip((10, 15, 20), (OKABE_ITO[1], OKABE_ITO[3], OKABE_ITO[4])):
        ax.axhline(40 - R, ls=":", lw=1.2, color=c, label=f"breakeven SCT=40 si otras comp.={R} pts")
    ax.set_xlabel("ángulo de deriva θ [°]"); ax.set_ylabel("aporte de Φ-stability al SCT [pts de 30]")
    ax.set_title("C-PHI-STAB · aporte al SCT y breakeven del umbral 40")
    ax.legend(fontsize=8); ax.set_ylim(0, 31)
    save_figure(fig, run_dir, "cphistab_aporte_sct")

    # ===== Veredicto =====
    crit = {
        "C1_estable_>=0.95_SNRalto": {"value": {"mean": c1_mean, "median": c1_med, "p5": c1_p5},
                                      "pass": bool(c1_pass)},
        "C2_monotonia_theta_kendall<=-0.9": {"value": {"kendall_tau": tau_theta,
                                                        "phi_por_theta": dict(zip([f"{t:.0f}" for t in thetas], drift_means))},
                                             "pass": bool(c2_pass)},
        "C3_estable_vs_switch_disjuntas": {"value": {"p5_stable": p5_stable, "p95_switch": p95_switch,
                                                     "margin": c3_margin}, "pass": bool(c3_pass)},
        "C4_oraculo_diferencial_<1e-6": {"value": max_oracle_gap, "pass": bool(c4_pass)},
        "C5_caracterizacion": {"value": {"phi_clean_por_theta": dict(zip([f"{t:.0f}" for t in thetas], clean_means)),
                                         "sct_breakeven": breakeven},
                               "pass": None, "note": "caracterización (sin compuerta)"},
    }
    evaluables = [c["pass"] for c in crit.values() if c["pass"] is not None]
    verdict = "PASS" if all(evaluables) else "FAIL/REVISAR"

    report = [
        "# C-PHI-STAB — Estabilidad de identidad (Φ-stability · capa de calibración)\n",
        f"- Score bajo prueba: `_compute_phi_stability` (aporta 30 pts al SCT).",
        f"- n_canales={design['n_channels']} · T={design['T']} · n_segments={design['n_segments']} · "
        f"θ={[int(t) for t in thetas]} · ruidos={[float(n) for n in noises]} · M={design['M']} · tier={design.get('tier','?')}",
        f"- SNR alto = ruido mínimo = {float(noises[ni_hi]):.2f}.",
        f"\n## Veredicto: **{verdict}**\n",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| C1 estable ≥0.95 (SNR alto) | media={c1_mean:.4f} (mediana={c1_med:.4f}, P5={c1_p5:.4f}) | {'PASS' if c1_pass else 'FAIL'} |",
        f"| C2 monotonía θ (Kendall τ ≤ −0.9) | τ={tau_theta:.3f} | {'PASS' if c2_pass else 'FAIL'} |",
        f"| C3 estable vs switch disjuntas | P5_est={p5_stable:.3f} > P95_sw={p95_switch:.3f} (margen {c3_margin:+.3f}) | {'PASS' if c3_pass else 'FAIL'} |",
        f"| C4 oráculo diferencial ≈0 | max gap = {max_oracle_gap:.1e} | {'PASS' if c4_pass else 'FAIL'} |",
        f"| C5 caracterización | predicción sin ruido + breakeven SCT | (sin compuerta) |",
        "\n## C5 — Caracterización",
        f"- Φ-stability(θ) medido vs predicción sin ruido (deriva, SNR alto): "
        + ", ".join(f"θ={int(t)}°: {m:.3f} (sin ruido {c:.3f})" for t, m, c in zip(thetas, drift_means, clean_means)) + ".",
        "- Breakeven del SCT (aborta si SCT<40): con las otras 3 componentes aportando R pts, "
        "el umbral de Φ-stability es Φ*=(40−R)/30. "
        + "; ".join(f"R={k.split('=')[1]} → Φ*={v['phi_star']:.3f}"
                    + ("" if v["theta_cross_deg"] is None else f" (cruza en θ≈{int(v['theta_cross_deg'])}°)")
                    for k, v in breakeven.items()) + ".",
        "  Nota: con un dominio limpio (otras componentes altas, R≥40) Φ-stability por sí sola NO "
        "puede arrastrar el SCT bajo 40; la compuerta solo muerde si el dominio ya es débil en otros ejes.",
        "\n## Figuras",
        "- `cphistab_vs_theta` — Φ-stability vs θ por ruido + predicción sin ruido.",
        "- `cphistab_estable_vs_switch` — distribuciones estable vs switch (P5/P95).",
        "- `cphistab_oraculo` — Φ-stability LUMINA vs PCA numpy (identidad).",
        "- `cphistab_aporte_sct` — aporte de 30 pts al SCT y breakeven del umbral 40.",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    write_manifest(
        run_dir, "C-PHI-STAB",
        ground_truth=design["ground_truth"],
        baseline="ángulo θ impuesto; predicción sin ruido de Φ-stability(θ); PCA numpy por segmento (oráculo)",
        results={"criteria": crit},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
        extra={"preregistered_criteria": design.get("preregistered_criteria")},
    )
    print(f"[C-PHI-STAB] veredicto: {verdict}")
    print(f"  C1 estable media={c1_mean:.4f} · C2 Kendall τ={tau_theta:.3f} · "
          f"C3 margen={c3_margin:+.3f} · C4 oráculo={max_oracle_gap:.1e}")


if __name__ == "__main__":
    main()
