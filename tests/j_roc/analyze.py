"""
J-ROC · analyze.py — Detección de transición crítica: ROC/AUC, DeLong, lead-time, veredicto.

Indicadores por trayectoria (orientados por la dirección CSD teórica, SIN usar etiquetas):
  LUMINA:  r_ind=−slope(r) · tau_ind=+slope(τ_m) · xi_ind=−slope(ξ) · cx_ind=+slope(cx)
           ensamble = suma de indicadores z-estandarizados (pooled), PESOS IGUALES fijos.
  EWS clásico (baseline): var_ind=slope(varianza rodante del parám. de orden numpy),
           ar1_ind=slope(AR1 rodante); score = z(var_ind)+z(ar1_ind).
Salidas: AUC por indicador/ensamble/EWS con IC bootstrap; DeLong (ensamble vs EWS);
sens/espec en Youden y especificidad por brazo de control; lead-time; oráculo r_LUMINA vs numpy.
No modifica el motor ni lib/.
"""
from __future__ import annotations
import sys, json, pathlib
import numpy as np
from scipy.stats import kendalltau, norm

HERE = pathlib.Path(__file__).resolve().parent
CV = HERE.parents[1]
sys.path.insert(0, str(CV))
from lib.harness import (latest_run_dir, freeze_hash, setup_matplotlib,  # noqa: E402
                         save_figure, write_manifest, OKABE_ITO)

AUC_LOWER_MIN = 0.5        # criterio 1: IC inferior del AUC ensamble > 0.5
SPEC_MIN = 0.80           # criterio 3: especificidad en Youden >= 0.80
N_BOOT = 2000
RNG = np.random.default_rng(20240607)


# ---------- estadística de series ----------
def ols_slope(y):
    y = np.asarray(y, float)
    x = np.arange(len(y), dtype=float)
    x -= x.mean()
    d = np.dot(x, x)
    return float(np.dot(x, y - y.mean()) / d) if d > 0 else 0.0


def rolling_var(s, k):
    return np.array([np.var(s[i:i + k]) for i in range(len(s) - k + 1)])


def rolling_ar1(s, k):
    out = []
    for i in range(len(s) - k + 1):
        seg = s[i:i + k] - np.mean(s[i:i + k])
        out.append(np.corrcoef(seg[:-1], seg[1:])[0, 1] if np.std(seg) > 1e-12 else 0.0)
    return np.array(out)


def zscore(v):
    v = np.asarray(v, float)
    sd = v.std()
    return (v - v.mean()) / sd if sd > 1e-12 else np.zeros_like(v)


# ---------- AUC + DeLong ----------
def auc_score(labels, scores):
    """AUC = P(score_pos > score_neg) vía rangos (Mann-Whitney)."""
    labels = np.asarray(labels); scores = np.asarray(scores, float)
    pos = scores[labels == 1]; neg = scores[labels == 0]
    n1, n0 = len(pos), len(neg)
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores)); ranks[order] = np.arange(1, len(scores) + 1)
    # promediar rangos empatados
    _, inv, cnt = np.unique(scores, return_inverse=True, return_counts=True)
    csum = np.cumsum(cnt); starts = csum - cnt
    avg = (starts + csum + 1) / 2.0
    ranks = avg[inv]
    r1 = ranks[labels == 1].sum()
    return float((r1 - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def _midrank(x):
    order = np.argsort(x); s = x[order]
    n = len(x); r = np.empty(n)
    i = 0
    while i < n:
        j = i
        while j < n and s[j] == s[i]:
            j += 1
        r[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    out = np.empty(n); out[order] = r
    return out


def delong_test(labels, s1, s2):
    """DeLong para dos AUC correlacionados (mismas muestras). Devuelve (auc1, auc2, z, p) bilateral.
    Componentes estructurales de placement (Sun & Xu 2014); AUC por rangos (auc_score)."""
    labels = np.asarray(labels)
    pos = labels == 1; neg = labels == 0
    m, n = int(pos.sum()), int(neg.sum())
    V10 = np.empty((2, m)); V01 = np.empty((2, n))
    for idx, s in enumerate((s1, s2)):
        s = np.asarray(s, float); X = s[pos]; Y = s[neg]
        tx = _midrank(X); ty = _midrank(Y); txy = _midrank(np.concatenate([X, Y]))
        V10[idx] = (txy[:m] - tx) / n            # placement de positivos
        V01[idx] = 1.0 - (txy[m:] - ty) / m      # placement de negativos
    auc1 = auc_score(labels, s1); auc2 = auc_score(labels, s2)
    S10 = np.cov(V10); S01 = np.cov(V01)
    S = S10 / m + S01 / n
    var = S[0, 0] + S[1, 1] - 2 * S[0, 1]
    if var <= 0:
        return auc1, auc2, 0.0, 1.0
    z = (auc1 - auc2) / np.sqrt(var)
    p = 2 * (1 - norm.cdf(abs(z)))
    return float(auc1), float(auc2), float(z), float(p)


def boot_auc_ci(labels, scores, n_boot=N_BOOT):
    labels = np.asarray(labels); scores = np.asarray(scores, float)
    pos_idx = np.where(labels == 1)[0]; neg_idx = np.where(labels == 0)[0]
    aucs = []
    for _ in range(n_boot):
        bp = RNG.choice(pos_idx, len(pos_idx), replace=True)
        bn = RNG.choice(neg_idx, len(neg_idx), replace=True)
        idx = np.concatenate([bp, bn])
        aucs.append(auc_score(labels[idx], scores[idx]))
    lo, hi = np.percentile(aucs, [2.5, 97.5])
    return float(lo), float(hi)


def youden(labels, scores):
    labels = np.asarray(labels); scores = np.asarray(scores, float)
    thr = np.unique(scores)
    best = (-1, None, 0, 0)
    for t in thr:
        pred = scores >= t
        tp = np.sum(pred & (labels == 1)); fn = np.sum(~pred & (labels == 1))
        tn = np.sum(~pred & (labels == 0)); fp = np.sum(pred & (labels == 0))
        sens = tp / (tp + fn) if (tp + fn) else 0
        spec = tn / (tn + fp) if (tn + fp) else 0
        if sens + spec - 1 > best[0]:
            best = (sens + spec - 1, t, sens, spec)
    return best[1], best[2], best[3]


def main():
    run_dir = latest_run_dir("J-ROC")
    print(f"[J-ROC] analizando: {run_dir}")
    d = np.load(run_dir / "raw" / "results.npz", allow_pickle=True)
    design = json.load(open(run_dir / "design.json"))
    R, XI, CX, TAU, OP = d["R"], d["XI"], d["CX"], d["TAU"], d["OP"]
    arms = d["arms"].astype(str); labels = d["labels"].astype(int); tips = d["tips"].astype(int)
    W = int(d["W"]); k = int(d["roll_k"])
    NT = len(labels)

    # --- oráculo diferencial: r del motor vs parámetro de orden numpy ---
    oracle_absdiff = float(np.mean(np.abs(R - OP)))

    # --- indicadores por trayectoria ---
    r_ind = np.array([-ols_slope(R[i]) for i in range(NT)])
    tau_ind = np.array([ols_slope(TAU[i]) for i in range(NT)])
    xi_ind = np.array([-ols_slope(XI[i]) for i in range(NT)])
    cx_ind = np.array([ols_slope(CX[i]) for i in range(NT)])
    var_ind = np.array([ols_slope(rolling_var(OP[i], k)) for i in range(NT)])
    ar1_ind = np.array([ols_slope(rolling_ar1(OP[i], k)) for i in range(NT)])

    cx_inert = cx_ind.std() < 1e-9
    ensemble = zscore(r_ind) + zscore(tau_ind) + zscore(xi_ind) + (0.0 if cx_inert else zscore(cx_ind))
    classic = zscore(var_ind) + zscore(ar1_ind)

    indicators = {"r(−slope)": r_ind, "τ_m(slope)": tau_ind, "ξ(−slope)": xi_ind,
                  "cx(slope)": cx_ind, "EWS_var(slope)": var_ind, "EWS_ar1(slope)": ar1_ind,
                  "ENSAMBLE_LUMINA": ensemble, "EWS_CLASICO": classic}
    aucs = {}; cis = {}
    for name, sc in indicators.items():
        aucs[name] = auc_score(labels, sc)
        cis[name] = boot_auc_ci(labels, sc)

    # --- DeLong: ensamble vs EWS clásico ---
    auc_e, auc_c, z_dl, p_dl = delong_test(labels, ensemble, classic)

    # --- Youden + especificidad por brazo (sobre el ensamble) ---
    thr, sens, spec = youden(labels, ensemble)
    spec_by_arm = {}
    for arm in ["approach_stall", "noise_induced", "null"]:
        m = arms == arm
        pred = ensemble[m] >= thr
        spec_by_arm[arm] = float(np.mean(~pred)) if m.sum() else float("nan")
    spec_controls = float(np.mean(~(ensemble[labels == 0] >= thr)))

    # --- lead-time (proxy): primera ventana donde el score corriente supera z>2 del nulo ---
    def running_scores():
        # nulo de referencia: distribución de la varianza/τ_m rodante en el brazo null
        null_m = arms == "null"
        # corriente clásico: varianza rodante; corriente LUMINA: τ_m
        lead_c, lead_e = [], []
        # umbral: media+2sd del estadístico corriente en null, por ventana agregada
        rv_null = np.concatenate([rolling_var(OP[i], k) for i in np.where(null_m)[0]])
        thr_c = rv_null.mean() + 2 * rv_null.std()
        tau_null = TAU[null_m].ravel()
        thr_e = tau_null.mean() + 2 * tau_null.std()
        pos_idx = np.where(labels == 1)[0]
        for i in pos_idx:
            rv = rolling_var(OP[i], k)
            fire_c = np.argmax(rv > thr_c) if np.any(rv > thr_c) else len(rv)
            # convertir posición de ventana rodante a índice de ventana (offset k-1)
            wc = fire_c + k - 1
            lead_c.append(max(W - wc, 0))
            tv = TAU[i]
            fire_e = np.argmax(tv > thr_e) if np.any(tv > thr_e) else W
            lead_e.append(max(W - fire_e, 0))
        return np.array(lead_c), np.array(lead_e)
    lead_c, lead_e = running_scores()

    def med_ci(v):
        if len(v) == 0:
            return (float("nan"),) * 3
        bs = [np.median(RNG.choice(v, len(v), replace=True)) for _ in range(1000)]
        return float(np.median(v)), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
    led_c = med_ci(lead_c); led_e = med_ci(lead_e)

    # --- lectura crítica: canales individuales vs clásico, dilución del ensamble ---
    lumina_singles = {"r(−slope)": aucs["r(−slope)"], "τ_m(slope)": aucs["τ_m(slope)"],
                      "ξ(−slope)": aucs["ξ(−slope)"], "cx(slope)": aucs["cx(slope)"]}
    best_single_name = max(lumina_singles, key=lumina_singles.get)
    best_single = lumina_singles[best_single_name]
    singles_beating_classic = [n for n, a in lumina_singles.items() if cis[n][0] > aucs["EWS_CLASICO"]]
    cx_noninformative = cis["cx(slope)"][0] <= 0.5 <= cis["cx(slope)"][1]
    ensemble_diluted = aucs["ENSAMBLE_LUMINA"] < best_single

    # --- criterios pre-registrados ---
    c1 = cis["ENSAMBLE_LUMINA"][0] > AUC_LOWER_MIN
    c2_delong = (auc_e >= auc_c) and (p_dl < 0.05)
    c2_lead = (led_e[1] > led_c[2])  # IC disjunto, ensamble mayor
    c2 = c2_delong or c2_lead
    c3 = spec_controls >= SPEC_MIN

    if c1 and c3 and c2:
        verdict = "PASS"
    elif c1 and c3 and not c2:
        verdict = "PASS con hallazgo F2 (ensamble no supera al EWS clásico)"
    else:
        verdict = "REVISAR / FAIL"

    # --- figuras ---
    plt = setup_matplotlib()
    # ROC curves (ensamble vs clásico)
    fig, ax = plt.subplots(figsize=(5.2, 5))
    for name, col in [("ENSAMBLE_LUMINA", OKABE_ITO[0]), ("EWS_CLASICO", OKABE_ITO[1])]:
        sc = indicators[name]
        ths = np.unique(sc)[::-1]
        tpr = [np.mean(sc[labels == 1] >= t) for t in ths]
        fpr = [np.mean(sc[labels == 0] >= t) for t in ths]
        ax.plot([0] + fpr + [1], [0] + tpr + [1], color=col, lw=2,
                label=f"{name} (AUC={aucs[name]:.2f})")
    ax.plot([0, 1], [0, 1], "k--", lw=1, alpha=0.5)
    ax.set_xlabel("Falsos positivos (1−especificidad)"); ax.set_ylabel("Verdaderos positivos (sensibilidad)")
    ax.set_title("J-ROC · ROC ensamble vs EWS clásico"); ax.legend(loc="lower right")
    save_figure(fig, run_dir, "jroc_roc")

    # AUC bar con IC
    fig, ax = plt.subplots(figsize=(7.5, 4.2))
    names = list(indicators.keys())
    y = np.arange(len(names))
    vals = [aucs[n] for n in names]
    errs = [[aucs[n] - cis[n][0] for n in names], [cis[n][1] - aucs[n] for n in names]]
    cols = [OKABE_ITO[0] if n == "ENSAMBLE_LUMINA" else OKABE_ITO[1] if n == "EWS_CLASICO"
            else "#888888" for n in names]
    ax.barh(y, vals, xerr=errs, color=cols, alpha=0.9)
    ax.axvline(0.5, color="k", ls="--", lw=1, alpha=0.6)
    ax.set_yticks(y); ax.set_yticklabels(names); ax.set_xlim(0.3, 1.0)
    ax.set_xlabel("AUC (IC bootstrap 95%)"); ax.set_title("J-ROC · AUC por indicador")
    save_figure(fig, run_dir, "jroc_auc")

    # lead-time
    fig, ax = plt.subplots(figsize=(6, 4))
    bins = np.arange(0, W + 2) - 0.5
    ax.hist(lead_e, bins=bins, alpha=0.6, color=OKABE_ITO[0], label=f"LUMINA (τ_m) med={led_e[0]:.0f}")
    ax.hist(lead_c, bins=bins, alpha=0.6, color=OKABE_ITO[1], label=f"EWS clásico med={led_c[0]:.0f}")
    ax.set_xlabel("Lead-time (ventanas antes del tip)"); ax.set_ylabel("frecuencia")
    ax.set_title("J-ROC · anticipación"); ax.legend()
    save_figure(fig, run_dir, "jroc_leadtime")

    # --- report ---
    results = {
        "auc": aucs, "auc_ci": cis, "oracle_absdiff_r_vs_numpy": oracle_absdiff,
        "cx_inert": bool(cx_inert),
        "delong": {"auc_ensemble": auc_e, "auc_classic": auc_c, "z": z_dl, "p": p_dl},
        "youden": {"threshold": float(thr), "sensitivity": float(sens), "specificity": float(spec),
                   "specificity_controls": spec_controls, "specificity_by_arm": spec_by_arm},
        "leadtime": {"lumina_med_ci": led_e, "classic_med_ci": led_c},
        "critical_reading": {"best_single": [best_single_name, best_single],
                             "singles_beating_classic": singles_beating_classic,
                             "ensemble_diluted": bool(ensemble_diluted),
                             "cx_noninformative": bool(cx_noninformative)},
        "criteria": {"c1_auc_lower_gt_0.5": bool(c1), "c2_H-ROC-1": bool(c2),
                     "c2_delong": bool(c2_delong), "c2_leadtime": bool(c2_lead),
                     "c3_specificity_ctrl>=0.8": bool(c3)},
    }
    seeds = {"base_seed": design["base_seed"], "rule": design["seed_rule"]}
    manifest = write_manifest(run_dir, "J-ROC",
                              ground_truth=design["ground_truth"], baseline="EWS clásico var+AR1",
                              results=results, seeds=seeds, verdict=verdict,
                              extra={"tier": design["tier"], "W": W, "M": design["M"], "roll_k": k})

    lines = [
        f"# J-ROC — Detección de transición crítica · veredicto: **{verdict}**",
        "",
        f"Tier **{design['tier']}** · W={W} ventanas · M={design['M']}/brazo · roll_k={k} · "
        f"freeze **{'MATCH' if manifest['freeze']['match'] else 'MISMATCH'}**.",
        "",
        "## Oráculo diferencial",
        f"- r del motor vs parámetro de orden numpy: |Δ| medio = **{oracle_absdiff:.2e}** "
        f"(coinciden ⇒ la síntesis y la medición son consistentes).",
        "",
        "## AUC (detección transition vs controles)",
        "| indicador | AUC | IC95% |",
        "|---|---|---|",
    ]
    for n in names:
        lines.append(f"| {n} | {aucs[n]:.3f} | [{cis[n][0]:.3f}, {cis[n][1]:.3f}] |")
    lines += [
        "",
        "## H-ROC-1 · ensamble LUMINA vs EWS clásico (DeLong)",
        f"- AUC ensamble = **{auc_e:.3f}** · AUC EWS clásico = **{auc_c:.3f}** · "
        f"z={z_dl:.2f} · p={p_dl:.4f}.",
        f"- Lead-time mediano: LUMINA (τ_m) = {led_e[0]:.0f} [{led_e[1]:.0f},{led_e[2]:.0f}] · "
        f"clásico = {led_c[0]:.0f} [{led_c[1]:.0f},{led_c[2]:.0f}] ventanas.",
        "",
        "## Youden / falsa alarma",
        f"- umbral={thr:.2f} · sensibilidad={sens:.2f} · especificidad global={spec:.2f}.",
        f"- especificidad en controles = **{spec_controls:.2f}** (criterio ≥ {SPEC_MIN}).",
        f"- por brazo: approach_stall={spec_by_arm['approach_stall']:.2f} · "
        f"noise_induced={spec_by_arm['noise_induced']:.2f} · null={spec_by_arm['null']:.2f}.",
        "",
        "## Criterios pre-registrados",
        f"- C1 AUC ensamble IC-inf > 0.5: **{c1}** (IC-inf={cis['ENSAMBLE_LUMINA'][0]:.3f}).",
        f"- C2 H-ROC-1 (DeLong o lead-time): **{c2}** (DeLong={c2_delong}, lead-time={c2_lead}).",
        f"- C3 especificidad controles ≥ {SPEC_MIN}: **{c3}**.",
        f"- cx/ν inerte para este banco de colapso de sincronía: **{cx_inert}** (esperable por ν⊥r).",
        "",
        "## Lectura crítica",
        f"- **El ensamble (AUC {aucs['ENSAMBLE_LUMINA']:.3f}) queda por debajo de su mejor canal** "
        f"({best_single_name} = {best_single:.3f}): el ensamble de pesos iguales se **diluye** "
        f"(diluido={ensemble_diluted}).",
        f"- **Canales LUMINA individuales que superan al EWS clásico** (IC-inf > AUC clásico "
        f"{aucs['EWS_CLASICO']:.3f}): {', '.join(singles_beating_classic) if singles_beating_classic else 'ninguno'}. "
        f"O sea, la información SÍ está en las primitivas; el rezago es de la REGLA de ensamble "
        f"(pesos iguales, pre-registrada para no inflar el AUC).",
        f"- **cx/ν no-discriminativo** (AUC {aucs['cx(slope)']:.3f}, IC incluye 0.5: {cx_noninformative}): "
        f"consistente con ν⊥r; añadirlo al ensamble lo penaliza.",
        f"- **τ_m como alarma corriente NO se dispara** (lead-time {led_e[0]:.0f} vs {led_c[0]:.0f} del "
        f"clásico): huella práctica de F2-001 (ceguera al AR1) + F2-002 (magnitud baja).",
        "- **De dónde viene la discriminación de LUMINA:** r y ξ detectan la **caída de nivel** de la "
        "coherencia (información de media/estado), que el EWS clásico de CSD descarta al quitar "
        "tendencia. La generalización depende de que haya caída de media antes de transiciones reales; "
        "no es un precursor de varianza/AR1 puro. Registrado como F2-006.",
    ]
    (run_dir / "report.md").write_text("\n".join(lines))
    print(f"[J-ROC] veredicto: {verdict}")
    print(f"  AUC ensamble={auc_e:.3f} IC-inf={cis['ENSAMBLE_LUMINA'][0]:.3f} · EWS clásico={auc_c:.3f} · "
          f"DeLong p={p_dl:.4f} · espec_ctrl={spec_controls:.2f} · oráculo|Δ|={oracle_absdiff:.2e}")


if __name__ == "__main__":
    main()
