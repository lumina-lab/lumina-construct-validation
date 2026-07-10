"""
J-MTMM · analyze.py — Matriz 4×4 de especificidad, IC bootstrap, veredicto pre-registrado.

Efecto S_ij = |ρ de Spearman| entre el nivel de la manipulación i y la métrica j (∈[0,1],
comparable entre métricas de rangos distintos). IC bootstrap sobre réplicas para el ρ con signo.

Criterios (protocolo v0.2 §J-MTMM):
  - Diagonal |ρ| > 0.5 (cada métrica responde a su constructo).
  - Off-diagonal discriminante |ρ| < 0.2 con IC que incluye 0 (excluye celdas estructurales).
  - Estructurales τ_m←r, τ_m←ξ: se reportan aparte.
  - H-MTMM-1 (ν⊥r): r↔complejidad ≈ 0.
  Cualquier off-diagonal discriminante con |ρ|≥0.2 e IC que excluye 0 → hallazgo F2 (no se fuerza).

Uso: python3 analyze.py [RUN_DIR]
"""
from __future__ import annotations
import sys, argparse, pathlib, json
import numpy as np
from scipy.stats import spearmanr

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402

MI, REP, LI, R, XI, CX, TAU = range(7)
METRIC_COL = {"r": R, "xi": XI, "cx": CX, "tau": TAU}
DIAG_THRESH, OFF_THRESH = 0.5, 0.2


def _rho(level_idx, vals):
    if np.std(vals) < 1e-12:
        return 0.0
    rho, _ = spearmanr(level_idx, vals)
    return float(rho) if np.isfinite(rho) else 0.0


def _delta_abs(level_idx, vals):
    """Magnitud del efecto: |media(nivel alto) - media(nivel bajo)| en las unidades de la métrica."""
    lv = np.unique(level_idx)
    top = float(np.mean(vals[level_idx == lv[-1]])); bot = float(np.mean(vals[level_idx == lv[0]]))
    return abs(top - bot)


# Umbral absoluto de movimiento útil por métrica (cambio menor = "no se mueve", efecto 0).
# Escalas: r,ξ∈[0,1]; complejidad (SampEn) ~[0,2]; τ_m∈[0,1.5].
EPS = {"r": 0.03, "xi": 0.03, "cx": 0.05, "tau": 0.03}


def _boot_ci(reps, level_idx, vals, n_boot=2000, seed=0):
    """IC 95% del ρ de Spearman por bootstrap sobre réplicas."""
    rng = np.random.default_rng(seed)
    uniq = np.unique(reps); boots = []
    by_rep = {u: (level_idx[reps == u], vals[reps == u]) for u in uniq}
    for _ in range(n_boot):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        li = np.concatenate([by_rep[u][0] for u in pick])
        vv = np.concatenate([by_rep[u][1] for u in pick])
        boots.append(_rho(li, vv))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return float(lo), float(hi)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None)
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("J-MTMM")
    if run_dir is None:
        raise SystemExit("No hay corridas de J-MTMM. Corre primero: python3 run.py")
    print(f"[J-MTMM] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz", allow_pickle=True)
    design = json.load(open(run_dir / "design.json"))
    rows = d["rows"]
    manips = design["manips"]; metrics = design["metrics"]; target = design["target"]
    structural = [tuple(x) for x in design["structural_cells"]]
    plt = setup_matplotlib()

    # Matriz de efectos |ρ| (con gate de magnitud) y CIs
    Eff = np.zeros((len(manips), len(metrics)))
    Dmag = np.zeros((len(manips), len(metrics)))
    CIs = {}
    for mi, manip in enumerate(manips):
        sub = rows[rows[:, MI] == mi]
        for j, met in enumerate(metrics):
            li = sub[:, LI]; vals = sub[:, METRIC_COL[met]]; reps = sub[:, REP]
            rho = _rho(li, vals); d = _delta_abs(li, vals)
            Dmag[mi, j] = d
            Eff[mi, j] = abs(rho) if d >= EPS[met] else 0.0   # gate: sin movimiento útil -> efecto 0
            lo, hi = _boot_ci(reps, li, vals, seed=mi * 10 + j)
            CIs[(manip, met)] = (rho, lo, hi)

    def is_diag(mi, j): return metrics[j] == target[manips[mi]]
    def is_struct(mi, j): return (manips[mi], metrics[j]) in structural

    # Diagonal
    diag = [Eff[mi, j] for mi in range(len(manips)) for j in range(len(metrics)) if is_diag(mi, j)]
    diag_min = float(min(diag)); diag_mean = float(np.mean(diag))
    diag_pass = diag_min > DIAG_THRESH

    # Off-diagonal discriminante (excluye diagonal y estructurales)
    disc_cells = [(mi, j) for mi in range(len(manips)) for j in range(len(metrics))
                  if not is_diag(mi, j) and not is_struct(mi, j)]
    disc_vals = [Eff[mi, j] for (mi, j) in disc_cells]
    disc_max = float(max(disc_vals)); disc_mean = float(np.mean(disc_vals))
    flagged = []
    for (mi, j) in disc_cells:
        rho, lo, hi = CIs[(manips[mi], metrics[j])]
        if Eff[mi, j] >= OFF_THRESH and not (lo <= 0 <= hi):
            flagged.append({"manip": manips[mi], "metric": metrics[j],
                            "rho": rho, "abs_rho": Eff[mi, j], "ci": [lo, hi]})
    offdiag_pass = len(flagged) == 0

    # Estructurales (reportar)
    struct_report = {f"{m}->{me}": {"abs_rho": float(Eff[manips.index(m), metrics.index(me)]),
                                    "ci": CIs[(m, me)][1:]} for (m, me) in structural}

    # H-MTMM-1 (ν⊥r): perturb_r->cx y perturb_cx->r
    h_rcx = Eff[manips.index("perturb_r"), metrics.index("cx")]
    h_cxr = Eff[manips.index("perturb_cx"), metrics.index("r")]
    hmtmm_pass = (h_rcx < OFF_THRESH) and (h_cxr < OFF_THRESH)

    spec_index = diag_mean / max(disc_mean, 1e-6)

    # Veredicto
    if diag_pass and offdiag_pass and hmtmm_pass:
        verdict = "PASS"
    elif diag_pass and hmtmm_pass and flagged:
        verdict = "PASS con hallazgos F2"
    else:
        verdict = "FAIL/REVISAR"

    # ===== Figuras =====
    # F1: heatmap 4×4
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    im = ax.imshow(Eff, cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(len(metrics))); ax.set_xticklabels([f"medir {m}" for m in metrics])
    ax.set_yticks(range(len(manips))); ax.set_yticklabels(manips)
    for mi in range(len(manips)):
        for j in range(len(metrics)):
            if is_diag(mi, j): color, mark = "lime", "◆"
            elif is_struct(mi, j): color, mark = "cyan", "▲"
            else: color, mark = "white", ""
            ax.text(j, mi, f"{Eff[mi,j]:.2f}{mark}", ha="center", va="center", color=color,
                    fontweight="bold" if is_diag(mi, j) else "normal", fontsize=10)
    ax.set_title("J-MTMM · |ρ| (◆ diagonal=objetivo · ▲ estructural τ_m←r,ξ)")
    fig.colorbar(im, ax=ax, label="|ρ de Spearman|")
    save_figure(fig, run_dir, "jmtmm_matriz")

    # F2: curvas de respuesta de la diagonal
    fig, ax = plt.subplots(figsize=(8, 5))
    for mi, manip in enumerate(manips):
        met = target[manip]; sub = rows[rows[:, MI] == mi]
        levels = design["levels"][manip]
        means = [float(np.mean(sub[sub[:, LI] == li][:, METRIC_COL[met]])) for li in range(len(levels))]
        # normaliza a [0,1] por métrica para superponer
        mn, mx = min(means), max(means); norm = [(v - mn) / (mx - mn + 1e-9) for v in means]
        ax.plot(range(len(levels)), norm, "-o", color=OKABE_ITO[mi], label=f"{manip}→{met} (|ρ|={Eff[mi,mi]:.2f})")
    ax.set_xlabel("índice de nivel de la manipulación"); ax.set_ylabel("métrica objetivo (normalizada)")
    ax.set_title("J-MTMM · respuesta de cada métrica a su propia manipulación (diagonal)")
    ax.legend(fontsize=8)
    save_figure(fig, run_dir, "jmtmm_diagonal")

    # ===== Reporte =====
    hdr = "| manip \\ métrica | " + " | ".join(metrics) + " |"
    sep = "|---" * (len(metrics) + 1) + "|"
    matrix_rows = []
    for mi, manip in enumerate(manips):
        cells = []
        for j in range(len(metrics)):
            tag = "◆" if is_diag(mi, j) else ("▲" if is_struct(mi, j) else "")
            cells.append(f"{Eff[mi,j]:.2f}{tag}")
        matrix_rows.append(f"| {manip} | " + " | ".join(cells) + " |")

    report = [
        "# J-MTMM — Matriz de especificidad multitrasgo-multimétodo\n",
        f"- Manipula un constructo a la vez; mide las 4 métricas. Efecto = |ρ de Spearman| (nivel↔métrica).",
        f"- n_canales={design['n_channels']} · T={design['T']} · M={design['M']} · tier={design.get('tier','?')}.",
        f"\n## Veredicto: **{verdict}**\n",
        "### Matriz 4×4 de |ρ|  (◆ diagonal/objetivo · ▲ estructural τ_m←r,ξ)",
        hdr, sep, *matrix_rows,
        "\n### Criterios",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| Diagonal > {DIAG_THRESH} | min={diag_min:.2f}, media={diag_mean:.2f} | {'PASS' if diag_pass else 'FAIL'} |",
        f"| Off-diagonal discrim. < {OFF_THRESH} (IC∋0) | max={disc_max:.2f}, flagged={len(flagged)} | {'PASS' if offdiag_pass else 'HALLAZGO'} |",
        f"| H-MTMM-1 (ν⊥r) | r→cx={h_rcx:.2f}, cx→r={h_cxr:.2f} | {'PASS' if hmtmm_pass else 'FAIL'} |",
        f"| Índice de especificidad | diag/off = {spec_index:.1f} | — |",
        "\n### Acoplamientos estructurales (reportados, no evaluados)",
    ] + [f"- {k}: |ρ|={v['abs_rho']:.2f} (IC [{v['ci'][0]:.2f}, {v['ci'][1]:.2f}])" for k, v in struct_report.items()]

    if flagged:
        report += ["\n### Hallazgos F2 (off-diagonal discriminante con acoplamiento real)"]
        for f in flagged:
            report.append(f"- **{f['manip']}→{f['metric']}**: |ρ|={f['abs_rho']:.2f}, "
                          f"IC [{f['ci'][0]:.2f}, {f['ci'][1]:.2f}] (excluye 0). "
                          "Acoplamiento genuino entre métricas; se documenta, no se fuerza a cero.")
    report += [
        "\n## Figuras",
        "- `jmtmm_matriz` — matriz 4×4 de |ρ| (diagonal, estructural, discriminante).",
        "- `jmtmm_diagonal` — respuesta de cada métrica a su propia manipulación.",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    crit = {
        "diagonal": {"value": {"min": diag_min, "mean": diag_mean}, "pass": bool(diag_pass)},
        "off_diagonal_discriminante": {"value": {"max": disc_max, "flagged": flagged}, "pass": bool(offdiag_pass)},
        "H_MTMM_1": {"value": {"r_to_cx": float(h_rcx), "cx_to_r": float(h_cxr)}, "pass": bool(hmtmm_pass)},
        "structural": {"value": struct_report, "pass": None},
        "specificity_index": {"value": spec_index, "pass": None},
    }
    write_manifest(
        run_dir, "J-MTMM", ground_truth=design["ground_truth"],
        baseline="matriz 4×4 booleana debe/no-debe-moverse (identidad en la diagonal)",
        results={"effect_matrix": Eff.tolist(), "criteria": crit},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
        extra={"preregistered_criteria": design.get("preregistered_criteria")},
    )
    print(f"[J-MTMM] veredicto: {verdict}")
    print(f"  diagonal min={diag_min:.2f} · off-disc max={disc_max:.2f} (flagged={len(flagged)}) · "
          f"H-MTMM-1 r↔cx=({h_rcx:.2f},{h_cxr:.2f}) · spec={spec_index:.1f}")


def MANIP_I(manips, m): return manips.index(m)
def METRIC_COL_IDX(metrics, me): return {"r": R, "xi": XI, "cx": CX, "tau": TAU}[me]


if __name__ == "__main__":
    main()
