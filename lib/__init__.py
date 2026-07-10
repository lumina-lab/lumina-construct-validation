"""
lib — utilidades compartidas del protocolo de validación de constructo de LUMINA.

Submódulos:
  generators : sistemas sintéticos de respuesta conocida (Kuramoto, mapa logístico).
  stats      : estadística (bias/RMSE, IC de Wilson/bootstrap, Kendall, signo, LOD).
  harness    : configuración (freeze), corridas, manifest, figuras (estándar §5).
"""
from . import generators, stats, harness  # noqa: F401
from .harness import (  # noqa: F401
    find_repo_root, ensure_lumina_path, freeze_hash, new_run_dir, latest_run_dir,
    write_manifest, setup_matplotlib, save_figure, OKABE_ITO, FREEZE_EXPECTED,
)
