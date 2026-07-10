"""
V-NU · analyze.py — Estadística, figuras, reporte y veredicto pre-registrado.

Criterios pre-registrados (protocolo §V-NU):
  C1 acierto de signo >= 95% en régimen monótono y SNR alto (ruido=0)
  C2 Spearman rho(ν, tendencia-MSE) >= 0.7   (validez convergente)
  C3 tasa de falsa tendencia <= 5% bajo estacionariedad
  C4 brazo no-monótono: caracterización (sin pass/fail)

Uso: python analyze.py RUN_DIR
"""
from __future__ import annotations
import sys, json, argparse, pathlib
import numpy as np
from scipy import stats as sps

CV = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(CV))
from lib import stats as S                       # noqa: E402
from lib.harness import setup_matplotlib, save_figure, write_manifest, OKABE_ITO, latest_run_dir  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run_dir", nargs="?", default=None,
                    help="ruta de la corrida; si se omite, usa la más reciente de V-NU")
    args = ap.parse_args()
    run_dir = pathlib.Path(args.run_dir) if args.run_dir else latest_run_dir("V-NU")
    if run_dir is None:
        raise SystemExit("No hay corridas de V-NU. Corre primero: python3 run.py")
    print(f"[V-NU] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz", allow_pickle=True)
    design = json.load(open(run_dir / "design.json"))
    rows = d["rows"]; arms = [str(a) for a in d["arms"]]; noises = list(d["noises"])
    plt = setup_matplotlib()

    A, NO, REP, NU, MSE, SGN, CM = range(7)
    ai = {a: i for i, a in enumerate(arms)}

    def sub(arm=None, noise_idx=None):
        m = np.ones(len(rows), bool)
        if arm is not None: m &= rows[:, A] == ai[arm]
        if noise_idx is not None: m &= rows[:, NO] == noise_idx
        return rows[m]

    # ----- C1 acierto de signo (monótono, ruido=0) -----
    sign_hit = {}
    for arm in ("up", "down"):
        for ni in range(len(noises)):
            r = sub(arm, ni); nu = r[:, NU]; ts = arm == "up"
            k = int(np.sum(nu > 0)) if ts else int(np.sum(nu < 0))
            res = S.sign_hit_rate(nu, +1 if ts else -1)
            sign_hit[(arm, ni)] = res
    c1_up = sign_hit[("up", 0)]["rate"]; c1_dn = sign_hit[("down", 0)]["rate"]
    c1 = min(c1_up, c1_dn); c1_pass = c1 >= 0.95

    # ----- C2 convergente: rho(ν, mse_trend) sobre brazos monótonos -----
    mono = rows[(rows[:, A] == ai["up"]) | (rows[:, A] == ai["down"])]
    rho, rho_p = sps.spearmanr(mono[:, NU], mono[:, MSE])
    c2_pass = rho >= 0.7

    # ----- C3 nulo: brazo flat, ruido=0 -----
    flat = sub("flat", 0); nu_flat = flat[:, NU]
    mean_null = float(nu_flat.mean()); sd_null = float(nu_flat.std())
    delta = 2 * sd_null
    false_trend = float(np.mean(np.abs(nu_flat) > delta)) if sd_null > 0 else 0.0
    c3_pass = false_trend <= 0.05
    mono0 = mono[mono[:, NO] == 0]
    separation = float(np.median(np.abs(mono0[:, NU])) / sd_null) if sd_null > 0 else float("inf")

    # ----- C4 no-monótono: fracción de signos -----
    nm = sub("nonmono"); nu_nm = nm[:, NU]
    frac_pos = float(np.mean(nu_nm > 0)); frac_neg = float(np.mean(nu_nm < 0))

    # ===== Figuras =====
    # F1: distribución de ν por brazo (ruido=0)
    fig, ax = plt.subplots(figsize=(7, 5))
    data = [sub(a, 0)[:, NU] for a in arms]
    bp = ax.boxplot(data, tick_labels=arms, showmeans=True, patch_artist=True)
    for patch, c in zip(bp["boxes"], OKABE_ITO): patch.set_facecolor(c); patch.set_alpha(0.5)
    ax.axhline(0, color="gray", lw=1)
    ax.set_ylabel("ν (pendiente de complejidad)"); ax.set_xlabel("brazo")
    ax.set_title("V-NU · distribución de ν por brazo (ruido=0)")
    save_figure(fig, run_dir, "vnu_distribucion_nu")

    # F2: convergente ν vs mse_trend
    fig, ax = plt.subplots(figsize=(6, 5.5))
    for a, c in zip(("up", "down"), OKABE_ITO):
        r = sub(a); ax.scatter(r[:, MSE], r[:, NU], s=10, alpha=0.5, color=c, label=a)
    ax.axhline(0, color="gray", lw=0.8); ax.axvline(0, color="gray", lw=0.8)
    ax.set_xlabel("tendencia de MSE (método independiente)")
    ax.set_ylabel("ν (LUMINA)")
    ax.set_title(f"V-NU · validez convergente · Spearman ρ={rho:.3f}")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vnu_convergente")

    # F3: acierto de signo vs ruido (up/down) con IC de Wilson
    fig, ax = plt.subplots(figsize=(7, 5))
    xs = np.array(noises)
    for arm, c in zip(("up", "down"), OKABE_ITO):
        rates = [sign_hit[(arm, ni)]["rate"] for ni in range(len(noises))]
        los = [sign_hit[(arm, ni)]["ci"][0] for ni in range(len(noises))]
        his = [sign_hit[(arm, ni)]["ci"][1] for ni in range(len(noises))]
        ax.errorbar(xs, rates, yerr=[np.array(rates) - los, np.array(his) - rates],
                    fmt="-o", color=c, capsize=4, label=arm)
    ax.axhline(0.95, color="k", ls="--", lw=1, label="criterio 0.95")
    ax.set_ylim(0.4, 1.02); ax.set_xlabel("ruido (proxy inverso de SNR)")
    ax.set_ylabel("acierto de signo de ν"); ax.set_title("V-NU · acierto de signo vs SNR")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vnu_acierto_signo")

    # F4: nulo (flat) con umbral y separación monótona
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.hist(nu_flat, bins=30, color=OKABE_ITO[2], alpha=0.7, label="ν nulo (flat)")
    ax.axvline(delta, color="k", ls="--", lw=1, label="±2·SD_nulo")
    ax.axvline(-delta, color="k", ls="--", lw=1)
    ax.axvline(np.median(mono0[mono0[:, A] == ai["up"]][:, NU]), color=OKABE_ITO[0], lw=2, label="mediana up")
    ax.axvline(np.median(mono0[mono0[:, A] == ai["down"]][:, NU]), color=OKABE_ITO[1], lw=2, label="mediana down")
    ax.set_xlabel("ν"); ax.set_ylabel("frecuencia")
    ax.set_title(f"V-NU · nulo y separación (sep={separation:.1f}×SD)")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "vnu_nulo")

    # ===== Veredicto =====
    crit = {
        "C1_sign_hit_>=0.95_noise0": {"value": {"up": c1_up, "down": c1_dn}, "pass": bool(c1_pass)},
        "C2_spearman_rho_>=0.7": {"value": float(rho), "p": float(rho_p), "pass": bool(c2_pass)},
        "C3_false_trend_<=0.05": {"value": false_trend, "sd_null": sd_null,
                                  "separation_x_sd": separation, "pass": bool(c3_pass)},
        "C4_nonmono_frac": {"value": {"pos": frac_pos, "neg": frac_neg}, "pass": None,
                            "note": "caracterización del límite (sin gate)"},
    }
    evaluables = [c["pass"] for c in crit.values() if c["pass"] is not None]
    verdict = "PASS" if all(evaluables) else "FAIL/REVISAR"

    report = [
        "# V-NU — Recuperación de ν (vitalidad / dirección de complejidad)\n",
        f"- Brazos: {arms} · ruidos: {noises} · M={design['M']} (nulo M={design['M_null']})",
        f"\n## Veredicto: **{verdict}**\n",
        "| Criterio | Valor | Resultado |",
        "|---|---|---|",
        f"| C1 acierto signo ≥0.95 (ruido=0) | up={c1_up:.3f}, down={c1_dn:.3f} | {'PASS' if c1_pass else 'FAIL'} |",
        f"| C2 Spearman ρ≥0.7 | {rho:.3f} (p={rho_p:.1e}) | {'PASS' if c2_pass else 'FAIL'} |",
        f"| C3 falsa tendencia ≤0.05 | {false_trend:.3f} (sep={separation:.1f}×SD) | {'PASS' if c3_pass else 'FAIL'} |",
        f"| C4 no-monótono (frac signo) | pos={frac_pos:.2f}, neg={frac_neg:.2f} | caracterización |",
        "\n## Figuras",
        "- `vnu_distribucion_nu` — ν por brazo (up>0, down<0, flat≈0).",
        "- `vnu_convergente` — ν vs tendencia-MSE (método independiente).",
        "- `vnu_acierto_signo` — acierto de signo vs ruido con IC de Wilson.",
        "- `vnu_nulo` — distribución nula y separación respecto a brazos monótonos.",
    ]
    (run_dir / "report.md").write_text("\n".join(report))

    write_manifest(
        run_dir, "V-NU",
        ground_truth=design["ground_truth"],
        baseline="pendiente impuesta (true_sign); tendencia de MSE independiente; brazo flat (nulo)",
        results={"criteria": crit},
        seeds={"base_seed": design["base_seed"], "rule": design["seed_rule"]},
        verdict=verdict,
    )
    print(f"[V-NU] veredicto: {verdict}")
    print(f"  C1 up={c1_up:.3f} down={c1_dn:.3f} · C2 rho={rho:.3f} · C3 ft={false_trend:.3f} (sep={separation:.1f}x)")


if __name__ == "__main__":
    main()
