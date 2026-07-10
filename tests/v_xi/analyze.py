"""
V-XI · analyze.py — Estadística, figuras, reporte y veredicto pre-registrado.

Criterios pre-registrados (protocolo §V-XI):
  C1 ángulo mediano < 10° a SNR alto y gap amplio (recuperación de eje fiel)
  C2 >90% de réplicas bajo la cota de Wedin (donde la cota es informativa)
  C3 oráculo diferencial: compute_phi ≡ PCA numpy (ángulo idéntico)   [rigor añadido]
  C4 régimen multi-rango (gap→0): caracterización del límite (sin compuerta)

Uso: python3 analyze.py [RUN_DIR]   (autodetecta la última corrida de V-XI)
"""
from __future__ import annotations
import sys, argparse, pathlib, json
import numpy as np

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import stats as S                       # noqa: E402
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None,
                    help="ruta de la corrida; si se omite, usa la más reciente de V-XI")
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("V-XI")
    if run_dir is None:
        raise SystemExit("No hay corridas de V-XI. Corre primero: python3 run.py")
    print(f"[V-XI] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz")
    design = json.load(open(run_dir / "design.json"))
    rows = d["rows"]; ratios = list(d["ratios"]); noises = list(d["noises"])
    plt = setup_matplotlib()
    RI, NI, REP, ANG_L, ANG_R, XI, SIN, WED, GAP = range(9)

    def cell(ri, ni):
        m = (rows[:, RI] == ri) & (rows[:, NI] == ni)
        return rows[m]

    # ----- C1 recuperación: ángulo mediano en (gap amplio = ratio menor, SNR alto = ruido menor) -----
    c1 = cell(0, 0)
    median_angle = float(np.median(c1[:, ANG_L]))
    c1_pass = median_angle < 10.0

    # ----- C2 Wedin: fracción bajo cota, donde la cota es informativa (wedin < 1) -----
    informative = rows[(rows[:, WED] < 1.0) & np.isfinite(rows[:, WED])]
    if len(informative):
        under = int(np.sum(informative[:, SIN] <= informative[:, WED]))
        frac = under / len(informative)
        lo, hi = S.wilson_ci(under, len(informative))
        c2_pass = frac >= 0.90
    else:
        frac, lo, hi, c2_pass = float("nan"), float("nan"), float("nan"), None

    # ----- C3 oráculo diferencial: compute_phi vs PCA numpy -----
    max_oracle_gap = float(np.max(np.abs(rows[:, ANG_L] - rows[:, ANG_R])))
    c3_pass = max_oracle_gap < 1e-6

    # ----- C4 degradación con el gap, AL SNR MÁS BAJO (donde el régimen degenerado aflora):
    #        ángulo mediano vs gap; frontera = primer gap con mediana >= 10°. -----
    ni_hi = len(noises) - 1
    deg = [float(np.median(cell(ri, ni_hi)[:, ANG_L])) for ri in range(len(ratios))]
    breakdown = next(((1 - ratios[ri]) for ri in range(len(ratios)) if deg[ri] >= 10.0), None)

    # ===== Figuras =====
    # F1: ángulo mediano vs ruido, por gap
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for ri, ratio in enumerate(ratios):
        med = [np.median(cell(ri, ni)[:, ANG_L]) for ni in range(len(noises))]
        ax.plot(noises, med, "-o", ms=4, color=OKABE_ITO[ri % 8],
                label=f"gap={1-ratio:.2f}")
    ax.axhline(10, color="k", ls="--", lw=1, label="criterio 10°")
    ax.set_xlabel("ruido (proxy inverso de SNR)"); ax.set_ylabel("ángulo mediano ∠(φ, w) [°]")
    ax.set_title("V-XI · recuperación del eje vs SNR y gap")
    ax.legend(fontsize=8)
    save_figure(fig, run_dir, "vxi_recuperacion")

    # F2: cota de Wedin (sin∠ vs ||E||/gap)
    fig, ax = plt.subplots(figsize=(6, 5.5))
    info = rows[np.isfinite(rows[:, WED])]
    ax.scatter(info[:, WED], info[:, SIN], s=5, alpha=0.3, color=OKABE_ITO[0])
    lim = np.nanpercentile(info[:, WED], 98)
    xx = np.linspace(0, max(lim, 1), 50)
    ax.plot(xx, xx, "k--", lw=1.5, label="cota de Wedin (sin∠ = ||E||/gap)")
    ax.set_xlim(0, lim); ax.set_ylim(0, 1.05)
    ax.set_xlabel("||E|| / gap"); ax.set_ylabel("sin ∠(φ, w)")
    ax.set_title("V-XI · cota de Davis–Kahan/Wedin (puntos bajo la línea = la respetan)")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vxi_wedin")

    # F3: oráculo diferencial
    fig, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(rows[:, ANG_R], rows[:, ANG_L], s=5, alpha=0.3, color=OKABE_ITO[2])
    mx = float(np.max(rows[:, ANG_R])) if len(rows) else 1.0
    ax.plot([0, mx], [0, mx], "k--", lw=1.5, label="identidad")
    ax.set_xlabel("ángulo PCA numpy [°]"); ax.set_ylabel("ángulo LUMINA (compute_phi) [°]")
    ax.set_title(f"V-XI · oráculo diferencial (gap máx = {max_oracle_gap:.1e}°)")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vxi_oraculo")

    # F4: degradación con el gap (al SNR más bajo)
    fig, ax = plt.subplots(figsize=(7, 5))
    gaps = [1 - r for r in ratios]
    ax.plot(gaps, deg, "-o", ms=6, color=OKABE_ITO[1])
    ax.axhline(10, color="k", ls="--", lw=1, label="criterio 10°")
    ax.invert_xaxis()
    ax.set_xlabel("gap = σ₁ − σ₂  (→ 0 = modos degenerados)")
    ax.set_ylabel("ángulo mediano ∠(φ, w) [°]")
    ax.set_title(f"V-XI · degradación de la identidad al cerrarse el gap (ruido={float(noises[ni_hi]):.2f})")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vxi_degradacion")

    # ===== Veredicto =====
    crit = {
        "C1_angulo_mediano_<10deg_gap_amplio_SNR_alto": {"value": median_angle, "pass": bool(c1_pass)},
        "C2_fraccion_bajo_Wedin_>=0.90": {"value": frac, "ci": [lo, hi],
                                          "n_informativas": int(len(informative)),
                                          "pass": (None if c2_pass is None else bool(c2_pass))},
        "C3_oraculo_diferencial_~0": {"value": max_oracle_gap, "pass": bool(c3_pass)},
        "C4_breakdown_gap": {"value": breakdown, "deg_por_gap": dict(zip([f"{g:.2f}" for g in gaps], deg)),
                             "pass": None, "note": "régimen donde ξ deja de ser válido (caracterización)"},
    }
    evaluables = [c["pass"] for c in crit.values() if c["pass"] is not None]
    verdict = "PASS" if all(evaluables) else "FAIL/REVISAR"

    report = [
        "# V-XI — Recuperación de ξ/φ (identidad / modo dominante)\n",
        f"- n_canales={design['n_channels']} · T={design['T']} · gaps={[round(1-float(r),2) for r in ratios]} · ruidos={[float(n) for n in noises]} · M={design['M']}",
        f"- Oráculo diferencial (|ángulo LUMINA − ángulo PCA numpy|): max = {max_oracle_gap:.2e}°",
        f"\n## Veredicto: **{verdict}**\n",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| C1 ángulo mediano <10° (gap amplio, SNR alto) | {median_angle:.3f}° | {'PASS' if c1_pass else 'FAIL'} |",
        f"| C2 fracción bajo Wedin ≥0.90 | {frac:.3f} (n={len(informative)}) | {'PASS' if c2_pass else ('N/A' if c2_pass is None else 'FAIL')} |",
        f"| C3 oráculo diferencial ≈0 | {max_oracle_gap:.1e}° | {'PASS' if c3_pass else 'FAIL'} |",
        f"| C4 frontera del constructo (al ruido {float(noises[ni_hi]):.2f}) | gap≈{round(breakdown,2) if breakdown is not None else 'no alcanzada'} | caracterización |",
        "\n## Figuras",
        "- `vxi_recuperacion` — ángulo mediano vs SNR, por gap.",
        "- `vxi_wedin` — sin∠ vs ||E||/gap (cota de perturbación de subespacios).",
        "- `vxi_oraculo` — ángulo LUMINA vs PCA numpy (identidad).",
        "- `vxi_degradacion` — pérdida de identidad al cerrarse el gap (al SNR más bajo).",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    write_manifest(
        run_dir, "V-XI",
        ground_truth=design["ground_truth"],
        baseline="eje verdadero w1; cota de Wedin ||E||/gap; PCA numpy (oráculo diferencial)",
        results={"criteria": crit},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
    )
    print(f"[V-XI] veredicto: {verdict}")
    print(f"  C1 ángulo={median_angle:.3f}° · C2 Wedin={frac:.3f} · C3 oráculo={max_oracle_gap:.1e}° · C4 breakdown gap≈{breakdown}")


if __name__ == "__main__":
    main()
