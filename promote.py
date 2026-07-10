"""
promote.py — Promueve una corrida a evidencia curada.

results/ guarda TODAS las corridas (crudas, con timestamp, incluidas las de humo).
EVIDENCE/<ID>/ guarda la corrida que declaras OFICIAL para el veredicto de cada prueba:
su report.md, manifest.json, design.json y figuras definitivas.

Uso:
    python3 promote.py V-R              # promueve la última corrida de V-R
    python3 promote.py V-NU
    python3 promote.py V-XI RUN_DIR     # promueve una corrida específica
    python3 promote.py --list           # lista lo ya promovido en EVIDENCE/
"""
from __future__ import annotations
import sys, json, shutil, argparse, pathlib

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from lib.harness import latest_run_dir, freeze_hash, find_repo_root  # noqa: E402


def evidence_dir():
    return HERE / "EVIDENCE"


def promote(test_id, run_dir=None):
    src = pathlib.Path(run_dir) if run_dir else latest_run_dir(test_id)
    if src is None or not src.exists():
        raise SystemExit(f"No hay corrida para {test_id}. Corre primero su run.py.")
    if not (src / "manifest.json").exists():
        raise SystemExit(f"La corrida {src} no tiene manifest.json (¿corriste analyze.py?).")

    manifest = json.load(open(src / "manifest.json"))
    agg, ok, n = freeze_hash()
    if not ok:
        raise SystemExit("ABORTADO: el freeze del motor NO coincide. La evidencia quedaría inválida.")

    dst = evidence_dir() / test_id
    if dst.exists():
        shutil.rmtree(dst)
    (dst / "figures").mkdir(parents=True, exist_ok=True)
    for name in ("report.md", "manifest.json", "design.json"):
        if (src / name).exists():
            shutil.copy2(src / name, dst / name)
    figs = src / "figures"
    if figs.exists():
        for f in figs.iterdir():
            shutil.copy2(f, dst / "figures" / f.name)

    verdict = manifest.get("verdict", "?")
    print(f"[promote] {test_id}: {src.name} -> EVIDENCE/{test_id}/")
    print(f"          veredicto={verdict} · freeze MATCH ({n} archivos)")
    _write_index()
    return dst


def _write_index():
    ev = evidence_dir()
    lines = ["# EVIDENCE — corridas oficiales por prueba\n",
             "Evidencia curada que respalda el veredicto de cada prueba "
             "(distinta de results/, que son todas las corridas crudas).\n",
             "| Prueba | Veredicto | Corrida | Freeze |", "|---|---|---|---|"]
    for sub in sorted(p for p in ev.iterdir() if p.is_dir()):
        mpath = sub / "manifest.json"
        if mpath.exists():
            m = json.load(open(mpath))
            lines.append(f"| {sub.name} | {m.get('verdict','?')} | "
                         f"{m.get('timestamp_utc','?')} | "
                         f"{'MATCH' if m.get('freeze',{}).get('match') else 'NO'} |")
    (ev / "INDEX.md").write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("test_id", nargs="?", help="p.ej. V-R, V-NU, V-XI")
    ap.add_argument("run_dir", nargs="?", default=None)
    ap.add_argument("--list", action="store_true", help="lista lo promovido en EVIDENCE/")
    args = ap.parse_args()
    if args.list:
        ev = evidence_dir()
        if not ev.exists() or not any(ev.iterdir()):
            print("EVIDENCE/ vacío."); return
        for sub in sorted(p for p in ev.iterdir() if p.is_dir()):
            m = json.load(open(sub / "manifest.json")) if (sub / "manifest.json").exists() else {}
            print(f"  {sub.name}: veredicto={m.get('verdict','?')}")
        return
    if not args.test_id:
        ap.error("indica el test_id (p.ej. V-R) o usa --list")
    promote(args.test_id, args.run_dir)


if __name__ == "__main__":
    main()
