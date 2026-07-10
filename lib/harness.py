"""
harness.py — Infraestructura común de las corridas de validación.

  - find_repo_root()    : localiza la raíz del repo (carpeta que contiene lumina/)
  - ensure_lumina_path(): agrega la raíz al sys.path para importar el motor congelado
  - freeze_hash()       : recomputa el agregado SHA-256 del motor (gestión de configuración)
  - new_run_dir()       : crea results/run_<timestamp>/{figures,raw}
  - write_manifest()    : escribe manifest.json (entorno, freeze, semillas, resultados)
  - setup_matplotlib()  : aplica el estándar de figuras (legibilidad del §5 del protocolo)
  - save_figure()       : guarda PDF + PNG >=200 DPI
  - OKABE_ITO           : paleta colorblind-safe
"""

from __future__ import annotations
import os, sys, json, hashlib, subprocess, datetime, platform
from pathlib import Path

FREEZE_EXPECTED = "5722c01605282ea32834bf5055aa25cb74fea29680da26b61b60e7456c10cbcf"
OKABE_ITO = ["#0072B2", "#D55E00", "#009E73", "#CC79A7",
             "#E69F00", "#56B4E9", "#F0E442", "#000000"]


def find_repo_root(start=None):
    """Sube directorios hasta encontrar uno que contenga lumina/__init__.py."""
    p = Path(start or __file__).resolve()
    for anc in [p, *p.parents]:
        if (anc / "lumina" / "__init__.py").exists():
            return anc
    raise RuntimeError("No se encontró la raíz del repo (carpeta con lumina/__init__.py).")


def ensure_lumina_path():
    root = find_repo_root()
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    return root


def freeze_hash(root=None):
    """
    Recomputa el agregado canónico:
      find ./lumina -name '*.py' -not -path '*__pycache__*' | sort | xargs sha256sum | sha256sum
    Devuelve (hash, ok, n_files). Implementado en Python puro (sin shell) para portabilidad.
    """
    root = Path(root or find_repo_root())
    files = [p for p in (root / "lumina").rglob("*.py") if "__pycache__" not in p.parts]
    # Reproduce EXACTAMENTE: find ./lumina ... | sort | xargs sha256sum | sha256sum
    # 'find ./lumina' emite rutas con prefijo './'; 'sort' las ordena como cadenas.
    names = sorted("./" + f.relative_to(root).as_posix() for f in files)
    lines = []
    for nm in names:
        h = hashlib.sha256((root / nm[2:]).read_bytes()).hexdigest()
        lines.append(f"{h}  {nm}\n")
    blob = "".join(lines).encode()
    agg = hashlib.sha256(blob).hexdigest()
    return agg, (agg == FREEZE_EXPECTED), len(files)


def _pip_freeze():
    try:
        out = subprocess.check_output([sys.executable, "-m", "pip", "freeze"], text=True)
        keep = ("numpy", "scipy", "matplotlib", "pydantic")
        return [l for l in out.splitlines() if l.lower().split("==")[0] in keep]
    except Exception:
        return []


def new_run_dir(test_id, base=None):
    """Crea results/run_<UTC-timestamp>_<test_id>/ con subcarpetas figures/ y raw/."""
    root = find_repo_root()
    base = Path(base) if base else (root / "construct-validation" / "results")
    ts = datetime.datetime.utcnow().strftime("%Y%m%dT%H%M%SZ")
    run = base / f"run_{ts}_{test_id}"
    (run / "figures").mkdir(parents=True, exist_ok=True)
    (run / "raw").mkdir(parents=True, exist_ok=True)
    return run


def latest_run_dir(test_id, base=None):
    """Devuelve el run dir más reciente para un test_id (o None si no hay ninguno)."""
    root = find_repo_root()
    base = Path(base) if base else (root / "construct-validation" / "results")
    if not base.exists():
        return None
    runs = sorted(base.glob(f"run_*_{test_id}"), key=lambda p: p.name)
    return runs[-1] if runs else None


def write_manifest(run_dir, test_id, ground_truth, baseline, results,
                   seeds, verdict, extra=None):
    agg, ok, n = freeze_hash()
    manifest = {
        "test_id": test_id,
        "timestamp_utc": datetime.datetime.utcnow().isoformat() + "Z",
        "environment": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "packages": _pip_freeze(),
        },
        "freeze": {"expected": FREEZE_EXPECTED, "recomputed": agg,
                   "match": ok, "n_files": n},
        "seeds": seeds,
        "ground_truth": ground_truth,
        "baseline": baseline,
        "results": results,
        "verdict": verdict,
    }
    if extra:
        manifest.update(extra)
    with open(Path(run_dir) / "manifest.json", "w") as fh:
        json.dump(manifest, fh, indent=2, default=float)
    return manifest


def setup_matplotlib():
    """Aplica el estándar de figuras del protocolo (§5)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": 220,
        "font.size": 12, "axes.titlesize": 13, "axes.labelsize": 12,
        "xtick.labelsize": 11, "ytick.labelsize": 11, "legend.fontsize": 11,
        "axes.grid": True, "grid.alpha": 0.3, "figure.autolayout": True,
        "axes.prop_cycle": plt.cycler(color=OKABE_ITO),
    })
    return plt


def save_figure(fig, run_dir, name):
    """Guarda PDF (vectorial) + PNG (>=220 DPI) en figures/."""
    figs = Path(run_dir) / "figures"
    fig.savefig(figs / f"{name}.pdf")
    fig.savefig(figs / f"{name}.png")
    import matplotlib.pyplot as plt
    plt.close(fig)
    return figs / f"{name}.png"
