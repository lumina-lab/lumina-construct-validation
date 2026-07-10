"""
C-SCT · analyze.py — Estadística, figuras, reporte y veredicto pre-registrado.

Criterios pre-registrados (protocolo v0.2 §C-SCT, concretados en este pre-registro):
  S1  compatible pasa: SCT(compatible) >= 40 con margen (≈Excelente >=80) y P5(SCT) >= 40 (no aborta).
  S2  especificidad (mini-MTMM): en cada brazo, la caída de su componente objetivo > caída de cada no-objetivo.
  S3  compuerta discrimina: P95(SCT severo) < 40 <= P5(SCT compatible) (disjuntos; aborta severo, no compatible).
  S4  oráculo: invariante de suma exacto (<1e-3) y Φ/SNR/estac. independientes coinciden (<1e-6,
      la de estac. si statsmodels ausente). Caracterización: desborde SNR→r.

Uso: python3 analyze.py [RUN_DIR]   (autodetecta la última corrida de C-SCT)
"""
from __future__ import annotations
import sys, argparse, pathlib, json
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import stats as S                       # noqa: E402
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402

DI, REP, SCT, PHI, R, SNR, STAT, OPHI, OSNR, OSTAT, SUMGAP = range(11)
COMP_COL = {"phi": PHI, "r": R, "snr": SNR, "stat": STAT}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None)
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("C-SCT")
    if run_dir is None:
        raise SystemExit("No hay corridas de C-SCT. Corre primero: python3 run.py")
    print(f"[C-SCT] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz", allow_pickle=True)
    design = json.load(open(run_dir / "design.json"))
    rows = d["rows"]; domains = [str(x) for x in d["domains"]]
    statsmodels = bool(d["statsmodels"][0])
    target = design["target"]; thr = design["abort_threshold"]; ceil = design["component_ceiling"]
    di = {dom: i for i, dom in enumerate(domains)}
    plt = setup_matplotlib()

    def dom(name):
        return rows[rows[:, DI] == di[name]]

    def mean_comp(name):
        m = dom(name)
        return {"sct": float(np.mean(m[:, SCT])), "phi": float(np.mean(m[:, PHI])),
                "r": float(np.mean(m[:, R])), "snr": float(np.mean(m[:, SNR])),
                "stat": float(np.mean(m[:, STAT]))}

    means = {nm: mean_comp(nm) for nm in domains}

    # ----- S1: compatible pasa con margen, no aborta -----
    cmp_sct = dom("compatible")[:, SCT]
    s1_mean = float(np.mean(cmp_sct)); s1_p5 = float(np.percentile(cmp_sct, 5))
    s1_abort = float(np.mean(cmp_sct < thr))
    s1_pass = (s1_mean >= 80.0) and (s1_p5 >= thr) and (s1_abort == 0.0)

    # ----- S2: especificidad (caída del objetivo > caída de cada no-objetivo) -----
    base = means["compatible"]
    spec = {}
    s2_pass = True
    for arm, tgt in target.items():
        drops = {c: base[c] - means[arm][c] for c in ("phi", "r", "snr", "stat")}
        drop_tgt = drops[tgt]
        drop_others = {c: v for c, v in drops.items() if c != tgt}
        max_other = max(drop_others.values())
        ok = drop_tgt > max_other
        spec[arm] = {"target": tgt, "drop_target": drop_tgt, "drops": drops,
                     "max_other": max_other, "specific": ok}
        s2_pass = s2_pass and ok

    # ----- S3: compuerta discrimina (severo aborta, compatible no; disjuntos) -----
    sev_sct = dom("severe")[:, SCT]
    p95_sev = float(np.percentile(sev_sct, 95)); p5_cmp = float(np.percentile(cmp_sct, 5))
    sev_abort = float(np.mean(sev_sct < thr))
    s3_pass = (p95_sev < thr) and (p5_cmp >= thr)

    # ----- S4: oráculo (invariante + componentes independientes) -----
    max_sum_gap = float(np.max(rows[:, SUMGAP]))
    gap_phi = float(np.max(np.abs(rows[:, PHI] - rows[:, OPHI])))
    gap_snr = float(np.max(np.abs(rows[:, SNR] - rows[:, OSNR])))
    gap_stat = float(np.max(np.abs(rows[:, STAT] - rows[:, OSTAT])))
    s4_invariant = max_sum_gap < 1e-3
    s4_phi = gap_phi < 1e-6
    s4_snr = gap_snr < 1e-6
    s4_stat = (gap_stat < 1e-6) if not statsmodels else None  # si ADF activo, caracterización
    s4_checks = [s4_invariant, s4_phi, s4_snr] + ([s4_stat] if s4_stat is not None else [])
    s4_pass = all(s4_checks)

    # Caracterización del desborde SNR→r
    bleed_r = base["r"] - means["deg_snr"]["r"]
    bleed_snr = base["snr"] - means["deg_snr"]["snr"]

    # ===== Figuras =====
    comp_names = ["phi", "r", "snr", "stat"]
    comp_labels = ["Φ (30)", "r (25)", "SNR (25)", "estac. (20)"]

    # F1: componentes por dominio (barras agrupadas)
    fig, ax = plt.subplots(figsize=(9, 5))
    x = np.arange(len(domains)); w = 0.2
    for j, (c, lab) in enumerate(zip(comp_names, comp_labels)):
        ax.bar(x + (j - 1.5) * w, [means[nm][c] for nm in domains], w, color=OKABE_ITO[j], label=lab)
    ax.set_xticks(x); ax.set_xticklabels(domains, rotation=20, ha="right")
    ax.set_ylabel("puntos del componente"); ax.set_title("C-SCT · componentes del SCT por dominio")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "csct_componentes")

    # F2: SCT por dominio (distribución) + umbral 40
    fig, ax = plt.subplots(figsize=(9, 5))
    data = [dom(nm)[:, SCT] for nm in domains]
    bp = ax.boxplot(data, labels=domains, showfliers=False, patch_artist=True)
    for patch, nm in zip(bp["boxes"], domains):
        patch.set_facecolor(OKABE_ITO[2] if means[nm]["sct"] >= thr else OKABE_ITO[1]); patch.set_alpha(0.6)
    ax.axhline(thr, color="k", ls="--", lw=1.5, label=f"umbral de aborto = {thr:.0f}")
    ax.set_ylabel("SCT (0–100)"); ax.set_title("C-SCT · SCT por dominio (verde pasa · naranja aborta)")
    ax.set_xticklabels(domains, rotation=20, ha="right"); ax.legend(fontsize=9)
    save_figure(fig, run_dir, "csct_sct_por_dominio")

    # F3: matriz de especificidad (caídas vs compatible)
    fig, ax = plt.subplots(figsize=(7, 5))
    arms = list(target.keys())
    Mx = np.array([[means["compatible"][c] - means[a][c] for c in comp_names] for a in arms])
    im = ax.imshow(Mx, cmap="magma", aspect="auto")
    ax.set_xticks(range(len(comp_names))); ax.set_xticklabels(comp_labels)
    ax.set_yticks(range(len(arms))); ax.set_yticklabels(arms)
    for ii in range(len(arms)):
        for jj in range(len(comp_names)):
            tgt = (comp_names[jj] == target[arms[ii]])
            ax.text(jj, ii, f"{Mx[ii,jj]:.1f}", ha="center", va="center",
                    color=("lime" if tgt else "white"), fontweight=("bold" if tgt else "normal"))
    ax.set_title("C-SCT · matriz de especificidad (caída de cada componente; verde = objetivo)")
    fig.colorbar(im, ax=ax, label="caída de puntos vs compatible")
    save_figure(fig, run_dir, "csct_especificidad")

    # F4: oráculo diferencial (componentes motor vs numpy)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(rows[:, OPHI], rows[:, PHI], s=6, alpha=0.4, color=OKABE_ITO[0], label="Φ")
    ax.scatter(rows[:, OSNR], rows[:, SNR], s=6, alpha=0.4, color=OKABE_ITO[2], label="SNR")
    ax.scatter(rows[:, OSTAT], rows[:, STAT], s=6, alpha=0.4, color=OKABE_ITO[3], label="estac.")
    mx = 31; ax.plot([0, mx], [0, mx], "k--", lw=1.2, label="identidad")
    ax.set_xlabel("componente numpy (oráculo)"); ax.set_ylabel("componente LUMINA")
    ax.set_title(f"C-SCT · oráculo (gap máx: Φ={gap_phi:.0e}, SNR={gap_snr:.0e}, estac={gap_stat:.0e})")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "csct_oraculo")

    # ===== Veredicto =====
    crit = {
        "S1_compatible_pasa": {"value": {"mean_sct": s1_mean, "p5": s1_p5, "abort_rate": s1_abort},
                               "pass": bool(s1_pass)},
        "S2_especificidad": {"value": spec, "pass": bool(s2_pass)},
        "S3_compuerta_discrimina": {"value": {"p95_severo": p95_sev, "p5_compatible": p5_cmp,
                                              "sev_abort_rate": sev_abort, "umbral": thr},
                                    "pass": bool(s3_pass)},
        "S4_oraculo": {"value": {"max_sum_gap": max_sum_gap, "gap_phi": gap_phi, "gap_snr": gap_snr,
                                 "gap_stat": gap_stat, "statsmodels_presente": statsmodels},
                       "pass": bool(s4_pass)},
        "S4_caracterizacion_desborde": {"value": {"deg_snr_caida_snr": bleed_snr, "deg_snr_caida_r": bleed_r},
                                        "pass": None, "note": "desborde inherente SNR→r (caracterización)"},
    }
    evaluables = [c["pass"] for c in crit.values() if c["pass"] is not None]
    verdict = "PASS" if all(evaluables) else "FAIL/REVISAR"

    def fmt(nm):
        m = means[nm]
        return f"| {nm} | {m['sct']:.1f} | {m['phi']:.1f} | {m['r']:.1f} | {m['snr']:.1f} | {m['stat']:.1f} | {'ABORTA' if m['sct']<thr else 'pasa'} |"

    report = [
        "# C-SCT — Score de Compatibilidad Técnica (SCT · capa de calibración)\n",
        f"- Score bajo prueba: `compute_sct` (SCT∈[0,100], aborta si <{thr:.0f}).",
        f"- n_canales={design['n_channels']} · T={design['T']} · f0={design['f0']} · M={design['M']} · "
        f"tier={design.get('tier','?')} · statsmodels={'sí' if statsmodels else 'no'}.",
        f"\n## Veredicto: **{verdict}**\n",
        "### Matriz de dominios (medias)",
        "| Dominio | SCT | Φ/30 | r/25 | SNR/25 | estac./20 | compuerta |",
        "|---|---|---|---|---|---|---|",
    ] + [fmt(nm) for nm in domains] + [
        "\n### Criterios",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| S1 compatible pasa (media≥80, P5≥{thr:.0f}, no aborta) | media={s1_mean:.1f}, P5={s1_p5:.1f}, aborta={s1_abort*100:.0f}% | {'PASS' if s1_pass else 'FAIL'} |",
        f"| S2 especificidad (caída objetivo > no-objetivo) | "
        + ", ".join(f"{a}:{'sí' if spec[a]['specific'] else 'NO'}" for a in arms) + f" | {'PASS' if s2_pass else 'FAIL'} |",
        f"| S3 compuerta discrimina (P95 severo < {thr:.0f} ≤ P5 compatible) | P95_sev={p95_sev:.1f}, P5_cmp={p5_cmp:.1f}, severo aborta={sev_abort*100:.0f}% | {'PASS' if s3_pass else 'FAIL'} |",
        f"| S4 oráculo (invariante + Φ/SNR/estac.) | sum_gap={max_sum_gap:.1e}, Φ={gap_phi:.0e}, SNR={gap_snr:.0e}, estac={gap_stat:.0e} | {'PASS' if s4_pass else 'FAIL'} |",
        "\n### S2 — Matriz de especificidad (caída de puntos vs compatible; **objetivo** en negrita)",
        "| Brazo (objetivo) | ΔΦ | Δr | ΔSNR | Δestac. | específico |",
        "|---|---|---|---|---|---|",
    ] + [
        f"| {a} (**{target[a]}**) | {spec[a]['drops']['phi']:.1f} | {spec[a]['drops']['r']:.1f} | "
        f"{spec[a]['drops']['snr']:.1f} | {spec[a]['drops']['stat']:.1f} | {'sí' if spec[a]['specific'] else 'NO'} |"
        for a in arms
    ] + [
        "\n### S4 — Caracterización: desborde SNR→r",
        f"- El brazo `deg_snr` baja SNR en {bleed_snr:.1f} pts (su objetivo) y arrastra r en {bleed_r:.1f} pts: "
        "es un acoplamiento físico (un SNR muy bajo ensucia la estimación de r), no un fallo. La especificidad "
        "se mantiene porque la caída de SNR sigue siendo la mayor.",
        "\n## Figuras",
        "- `csct_componentes` — los 4 componentes por dominio.",
        "- `csct_sct_por_dominio` — distribución del SCT por dominio y umbral de aborto.",
        "- `csct_especificidad` — matriz de caídas (diagonal = componente objetivo).",
        "- `csct_oraculo` — componentes LUMINA vs numpy independiente.",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    write_manifest(
        run_dir, "C-SCT",
        ground_truth=design["ground_truth"],
        baseline="dominio compatible + 4 componentes por separado; oráculos numpy (Φ/SNR/estac.); invariante de suma",
        results={"criteria": crit, "domain_means": means},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
        extra={"preregistered_criteria": design.get("preregistered_criteria"),
               "statsmodels_present": statsmodels},
    )
    print(f"[C-SCT] veredicto: {verdict}")
    print(f"  S1 compat media={s1_mean:.1f} (P5={s1_p5:.1f}) · S2 especificidad={'OK' if s2_pass else 'NO'} · "
          f"S3 severo P95={p95_sev:.1f}<{thr:.0f}≤P5cmp={p5_cmp:.1f} · S4 sum_gap={max_sum_gap:.1e} Φ={gap_phi:.0e}")


if __name__ == "__main__":
    main()
