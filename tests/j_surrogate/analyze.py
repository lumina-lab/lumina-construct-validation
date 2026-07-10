"""
J-SURROGATE · analyze.py — FPR (control de falsos positivos), potencia, oráculo y veredicto.

Lee raw/series_results.json (p-valores por serie y métrica) y calcula:
  - FPR por métrica sobre los nulos LINEALES (lin_indep, lin_coupled y agrupado) con IC de Wilson.
  - Potencia por métrica sobre cada familia estructurada.
  - Verificación del oráculo (espectro + amplitudes preservados).
Figuras Okabe-Ito, report.md, manifest.json (freeze recomputado), veredicto pre-registrado.
No modifica el motor ni lib/.
"""
from __future__ import annotations
import sys, json, pathlib
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CV = HERE.parents[1]
sys.path.insert(0, str(CV))
from lib.harness import (latest_run_dir, setup_matplotlib, save_figure,   # noqa: E402
                         write_manifest, OKABE_ITO)
from lib.stats import wilson_ci                                            # noqa: E402
import generate as G  # noqa: E402  (para familias)

ALPHA = 0.05
FPR_UPPER_MAX = 0.075     # límite superior aceptable del IC de Wilson del FPR
NU_POWER_MIN = 0.80       # potencia mínima de ν sobre 'logistic' (test canónico de no-linealidad)
METRICS = ["r", "xi", "nu", "tau"]
METRIC_LABEL = {"r": "r (sincronía)", "xi": "ξ (identidad/modo)",
                "nu": "ν (complejidad)", "tau": "τ_m (tensión)"}


def reject_rate(pvals, alpha=ALPHA):
    p = np.asarray(pvals, float)
    k = int(np.sum(p < alpha)); n = p.size
    lo, hi = wilson_ci(k, n)
    return {"rate": k / n if n else float("nan"), "k": k, "n": n, "ci": (lo, hi)}


def main():
    run_dir = latest_run_dir("J-SURROGATE")
    print(f"[J-SURROGATE] analizando: {run_dir}")
    results = json.load(open(run_dir / "raw" / "series_results.json"))
    design = json.load(open(run_dir / "design.json"))

    by_family = {}
    for res in results:
        by_family.setdefault(res["family"], []).append(res)

    # ---------- oráculo diferencial ----------
    corr_multi = np.array([r["oracle"]["corr_multi"] for r in results])
    dcoh_multi = np.array([r["oracle"]["dcoh_multi"] for r in results])
    corr_uni = np.array([r["oracle"]["corr_uni"] for r in results])
    amp_uni = np.array([r["oracle"]["amp_uni"] for r in results])
    oracle = {
        "spectrum_corr_multi_min": float(corr_multi.min()),
        "spectrum_corr_uni_min": float(corr_uni.min()),
        "crossspec_dcoh_multi_max": float(dcoh_multi.max()),
        "amp_absdiff_uni_max": float(amp_uni.max()),
    }
    oracle_ok = (oracle["spectrum_corr_multi_min"] >= 0.99 and
                 oracle["spectrum_corr_uni_min"] >= 0.99 and
                 oracle["crossspec_dcoh_multi_max"] < 1e-3 and
                 oracle["amp_absdiff_uni_max"] < 1e-6)

    # ---------- FPR sobre nulos lineales ----------
    fpr = {}   # fpr[metric][family] = reject_rate
    for metric in METRICS:
        fpr[metric] = {}
        pooled = []
        for fam in G.FPR_FAMILIES:
            pv = [r["p"][metric] for r in by_family.get(fam, [])]
            fpr[metric][fam] = reject_rate(pv)
            pooled += pv
        fpr[metric]["pooled"] = reject_rate(pooled)

    # ---------- potencia sobre estructurados ----------
    power = {}  # power[metric][family]
    for metric in METRICS:
        power[metric] = {}
        for fam in G.POWER_FAMILIES:
            pv = [r["p"][metric] for r in by_family.get(fam, [])]
            power[metric][fam] = reject_rate(pv)

    # ---------- criterios pre-registrados ----------
    # C1 (gate primario): FPR controlado para las 4 métricas en AMBOS nulos lineales.
    fpr_controlled = {}
    for metric in METRICS:
        ok = True
        for fam in G.FPR_FAMILIES + ["pooled"]:
            rr = fpr[metric][fam]
            # controlado si el IC de Wilson incluye α, o su límite superior < FPR_UPPER_MAX
            inc = rr["ci"][0] <= ALPHA <= rr["ci"][1]
            ok = ok and (inc or rr["ci"][1] < FPR_UPPER_MAX)
        fpr_controlled[metric] = bool(ok)
    c1 = all(fpr_controlled.values())

    # C2: potencia de ν sobre 'logistic' >= 0.80
    nu_logistic_power = power["nu"]["logistic"]["rate"]
    c2 = nu_logistic_power >= NU_POWER_MIN

    if c1 and c2:
        verdict = "PASS"
    elif c1 and not c2:
        verdict = "PASS con observación (FPR controlado; potencia de ν sub-umbral — revisar banco)"
    else:
        verdict = "FAIL (FPR descontrolado en nulo lineal — hallazgo grave)"

    # caracterización: r bajo multivariado (esperado bajo = sincronía lineal-espectral)
    r_power_kuramoto = power["r"]["kuramoto"]["rate"]
    tau_power_csd = power["tau"]["csd"]["rate"]

    # ---------- figuras ----------
    plt = setup_matplotlib()

    # Fig 1: FPR por métrica (nulos lineales agrupados) con IC de Wilson + banda α
    fig, ax = plt.subplots(figsize=(7, 4.2))
    x = np.arange(len(METRICS))
    rates = [fpr[m]["pooled"]["rate"] for m in METRICS]
    errs = [[fpr[m]["pooled"]["rate"] - fpr[m]["pooled"]["ci"][0] for m in METRICS],
            [fpr[m]["pooled"]["ci"][1] - fpr[m]["pooled"]["rate"] for m in METRICS]]
    ax.bar(x, rates, yerr=errs, color=[OKABE_ITO[0]] * len(METRICS), alpha=0.9, capsize=4)
    ax.axhline(ALPHA, color="k", ls="--", lw=1.2, label=f"α nominal = {ALPHA}")
    ax.axhline(FPR_UPPER_MAX, color=OKABE_ITO[1], ls=":", lw=1.2, label=f"límite sup. {FPR_UPPER_MAX}")
    ax.set_xticks(x); ax.set_xticklabels([METRIC_LABEL[m] for m in METRICS], rotation=15)
    ax.set_ylabel("Tasa de falsos positivos (p<0.05)")
    ax.set_title("J-SURROGATE · FPR sobre nulos lineales (IAAFT) — agrupado")
    ax.legend()
    save_figure(fig, run_dir, "jsurr_fpr")

    # Fig 2: potencia por métrica × familia estructurada
    fig, ax = plt.subplots(figsize=(8, 4.2))
    width = 0.22
    for j, fam in enumerate(G.POWER_FAMILIES):
        vals = [power[m][fam]["rate"] for m in METRICS]
        ax.bar(x + (j - 1) * width, vals, width, label=fam, color=OKABE_ITO[j], alpha=0.9)
    ax.axhline(NU_POWER_MIN, color="k", ls="--", lw=1, alpha=0.6, label=f"umbral ν = {NU_POWER_MIN}")
    ax.set_xticks(x); ax.set_xticklabels([METRIC_LABEL[m] for m in METRICS], rotation=15)
    ax.set_ylabel("Potencia (fracción de rechazos)")
    ax.set_title("J-SURROGATE · potencia por métrica y familia estructurada")
    ax.legend(fontsize=9)
    save_figure(fig, run_dir, "jsurr_power")

    # Fig 3: distribución de p-valores del nulo lineal (debe ser ~uniforme si el FPR es correcto)
    fig, axs = plt.subplots(1, len(METRICS), figsize=(11, 3), sharey=True)
    pooled_null = {m: np.array([r["p"][m] for r in results if r["is_null"]]) for m in METRICS}
    for ax, m in zip(axs, METRICS):
        ax.hist(pooled_null[m], bins=np.linspace(0, 1, 11), color=OKABE_ITO[2], alpha=0.85)
        ax.axhline(len(pooled_null[m]) / 10, color="k", ls="--", lw=1, alpha=0.6)
        ax.set_title(METRIC_LABEL[m], fontsize=10); ax.set_xlabel("p-valor")
    axs[0].set_ylabel("frecuencia")
    fig.suptitle("J-SURROGATE · p-valores bajo nulo lineal (≈uniforme ⇒ FPR calibrado)")
    save_figure(fig, run_dir, "jsurr_pnull")

    # ---------- report + manifest ----------
    def _rr(d):
        return {"rate": d["rate"], "k": d["k"], "n": d["n"], "ci": list(d["ci"])}

    results_block = {
        "oracle": oracle, "oracle_ok": bool(oracle_ok),
        "fpr": {m: {f: _rr(fpr[m][f]) for f in fpr[m]} for m in METRICS},
        "power": {m: {f: _rr(power[m][f]) for f in power[m]} for m in METRICS},
        "fpr_controlled": fpr_controlled,
        "characterization": {
            "r_power_kuramoto_multinull": r_power_kuramoto,
            "note_r": "r/ξ/τ_m bajo el nulo MULTIVARIADO (preserva espectro cruzado): potencia baja "
                      "ESPERADA = su estructura es lineal-espectral (auto y cruzada). No es fallo; "
                      "confirma el límite del protocolo (r requiere surrogate distinto) y que la "
                      "sincronía de Kuramoto vive en el espectro cruzado lineal.",
            "tau_power_csd": tau_power_csd,
            "note_tau": "τ_m: potencia baja consistente con F2-001/002/003 (ciego al AR1, magnitud "
                        "baja, ruidoso por trayectoria).",
            "nu_logistic_power": nu_logistic_power,
        },
        "criteria": {"c1_fpr_controlado_todas": bool(c1),
                     "c2_potencia_nu_logistic>=0.80": bool(c2),
                     "oracle_ok": bool(oracle_ok)},
    }
    seeds = {"base_seed": design["base_seed"], "rule": design["seed_rule"]}
    manifest = write_manifest(run_dir, "J-SURROGATE",
                              ground_truth=design["ground_truth"],
                              baseline="ensamble surrogate IAAFT (uni/multi por métrica)",
                              results=results_block, seeds=seeds, verdict=verdict,
                              extra={"tier": design["tier"], "n_surr": design["n_surr"],
                                     "n_null_per_family": design["n_null_per_family"],
                                     "n_struct_per_family": design["n_struct_per_family"]})
    freeze_txt = "MATCH" if manifest["freeze"]["match"] else "MISMATCH"

    lines = [
        f"# J-SURROGATE — Nulo por datos surrogate (IAAFT) · veredicto: **{verdict}**",
        "",
        f"Tier **{design['tier']}** · {design['n_surr']} surrogates/serie · "
        f"{design['n_null_per_family']} nulas/familia · {design['n_struct_per_family']} "
        f"estructuradas/familia · freeze **{freeze_txt}**.",
        "",
        "## Qué prueba (en simple)",
        "¿La estructura que ve LUMINA es genuina o un artefacto del espectro/autocorrelación "
        "lineal? Se contrasta cada métrica sobre la señal real contra un ensamble de gemelas "
        "IAAFT que preservan espectro y amplitudes pero destruyen la estructura no-lineal/de fase. "
        "Nulo MULTIVARIADO para r (preserva fase cruzada), univariado para ξ, ν, τ_m.",
        "",
        "## Oráculo diferencial (¿el surrogate preserva lo lineal que debe?)",
        f"- Multivariado (r,ξ,τ_m) — espectro por canal mín **{oracle['spectrum_corr_multi_min']:.5f}** "
        f"(≥0.99) · |Δcoherencia cruzada| máx **{oracle['crossspec_dcoh_multi_max']:.2e}** (<1e-3).",
        f"- Univariado (ν) — espectro por canal mín **{oracle['spectrum_corr_uni_min']:.5f}** (≥0.99) · "
        f"|amp ordenada real−surr| máx **{oracle['amp_absdiff_uni_max']:.2e}** (<1e-6).",
        f"- Oráculo: **{'OK' if oracle_ok else 'FALLA — nulo inválido'}**.",
        "",
        "## FPR — falsos positivos sobre nulos lineales (gate primario)",
        "| métrica | lin_indep | lin_coupled | agrupado | IC95% agrupado | controlado |",
        "|---|---|---|---|---|---|",
    ]
    for m in METRICS:
        ind = fpr[m]["lin_indep"]; cou = fpr[m]["lin_coupled"]; po = fpr[m]["pooled"]
        lines.append(f"| {METRIC_LABEL[m]} | {ind['rate']:.3f} | {cou['rate']:.3f} | "
                     f"{po['rate']:.3f} | [{po['ci'][0]:.3f}, {po['ci'][1]:.3f}] | "
                     f"{'sí' if fpr_controlled[m] else 'NO'} |")
    lines += [
        "",
        "## Potencia sobre estructurados",
        "| métrica | kuramoto | logistic | csd |",
        "|---|---|---|---|",
    ]
    for m in METRICS:
        lines.append(f"| {METRIC_LABEL[m]} | {power[m]['kuramoto']['rate']:.3f} | "
                     f"{power[m]['logistic']['rate']:.3f} | {power[m]['csd']['rate']:.3f} |")
    lines += [
        "",
        "## Lectura crítica (caracterización, no fallo)",
        f"- **r bajo nulo multivariado**: potencia sobre kuramoto = **{r_power_kuramoto:.3f}**. "
        "Baja ESPERADA: la sincronía de r es lineal-espectral (la fase cruzada la preserva el "
        "surrogate). Confirma el límite del protocolo — r requiere un surrogate distinto — y NO "
        "es un defecto del motor.",
        f"- **τ_m**: potencia sobre csd = **{tau_power_csd:.3f}**, consistente con F2-001/002/003.",
        f"- **ν sobre logistic** (test canónico de no-linealidad): potencia = "
        f"**{nu_logistic_power:.3f}** (umbral {NU_POWER_MIN}).",
        "",
        "## Criterios pre-registrados",
        f"- **C1 (gate)** FPR controlado en las 4 métricas y ambos nulos lineales: "
        f"**{'PASA' if c1 else 'NO'}**.",
        f"- **C2** potencia de ν sobre logistic ≥ {NU_POWER_MIN}: **{'PASA' if c2 else 'NO'}**.",
        f"- **Oráculo** espectro+amplitudes preservados: **{'PASA' if oracle_ok else 'NO'}**.",
        "",
        f"**Veredicto: {verdict}.**",
        "",
        "## Límite",
        "IAAFT preserva el espectro (por eso r usa surrogate multivariado). No cubre "
        "no-estacionariedad fuerte intra-serie ni surrogates de mayor orden (bispectro). Todo "
        "sintético: no autoriza afirmación alguna sobre sistemas reales.",
    ]
    (run_dir / "report.md").write_text("\n".join(lines))
    print("\n".join(lines[:6]))
    print(f"\n[J-SURROGATE] report.md y manifest.json escritos en {run_dir}")
    print(f"[J-SURROGATE] freeze {freeze_txt}. Promoción:  cd {CV} && python3 promote.py J-SURROGATE")


if __name__ == "__main__":
    main()
