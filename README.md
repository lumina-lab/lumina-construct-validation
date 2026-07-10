# LUMINA v2.2.1b — Validación de constructo

Código y evidencia de la **validación de constructo** basada en simulación para el motor
**congelado** LUMINA v2.2.1b. Pregunta que responde: *¿cada métrica mide de verdad el concepto
que le da nombre?* No es verificación del cómputo (banco de oráculos, ya hecho) ni validación
clínica con datos reales (fuera de alcance). **Toda la evidencia es sintética**, de respuesta
conocida por construcción; nada aquí afirma algo sobre personas, señales fisiológicas reales u
organizaciones reales.

> **Empieza por `GUIA-DE-INICIO.md`** (puerta de entrada). El protocolo maestro —objetivos,
> ground truth, baselines, criterios pre-registrados y límites de cada prueba— está en
> `PROTOCOL/`; es la fuente de verdad formal. `RESULTADOS.md` consolida todos los hallazgos.

## Las nueve pruebas

Cada prueba aísla una métrica (o una propiedad) y la contrasta contra un ground truth analítico
o un método de referencia independiente. Veredictos de las corridas oficiales:

| Prueba | Qué valida | Sistema sintético | Veredicto |
|---|---|---|---|
| **V-R** | recuperación de **r** (cohesión / sincronía) | osciladores de Kuramoto, K conocido | PASS |
| **V-XI** | recuperación del eje **ξ** (identidad) | subespacios con ángulo conocido (cota de Wedin) | PASS |
| **V-NU** | recuperación de **ν** (vitalidad / dirección de complejidad) | mapa logístico, complejidad monótona | PASS |
| **V-TAU** | recuperación de **τ_m** (tensión) | ralentización crítica (CSD) vs nulos y AR(1) | PASS |
| **C-PHI-STAB** | estabilidad de identidad **Φ** | brazos estable / deriva / switch | PASS |
| **C-SCT** | score de compatibilidad técnica | dominios compatibles vs degradados | PASS |
| **J-MTMM** | especificidad multitrasgo-multimétodo | matriz de efectos métrica×manipulación | PASS *(con hallazgo F2)* |
| **J-ROC** | detección de transición crítica | trayectorias con/sin transición | PASS *(con hallazgo F2)* |
| **J-SURROGATE** | control de nulos y potencia | surrogates lineales vs no-lineales | **FAIL** *(hallazgo grave)* |

Los dos hallazgos **F2** y el **FAIL** no son defectos ocultos: son resultados honestos que el
paquete reporta de frente. En **J-ROC**, un ensamble de indicadores con pesos iguales no supera
al indicador clásico de alerta temprana (la señal vive en los canales primitivos, no en el
promedio). En **J-SURROGATE**, la prueba de surrogate de ν tiene una tasa de falsos positivos
alta sobre nulos lineales. Ver `FINDINGS.md` y `RESULTADOS.md` para el detalle.

## Instalación

La reproducción **requiere el motor congelado** LUMINA v2.2.1b, publicado aparte en
`lumina-lab/lumina-v2.2.1b`. Los scripts localizan el motor subiendo directorios hasta encontrar
`lumina/__init__.py`, así que basta con que este repo quede **dentro** (o bajo) el árbol del
motor. Por ejemplo:

```bash
git clone https://github.com/lumina-lab/lumina-v2.2.1b.git
cd lumina-v2.2.1b
git clone https://github.com/lumina-lab/lumina-construct-validation.git construct-validation
python -m venv .venv && source .venv/bin/activate
pip install -r construct-validation/env/requirements-validation.txt
```

## Cómo correr una prueba

Cada prueba tiene tres pasos: `generate` (diseño + semillas, sin tocar LUMINA), `run` (genera
datos y mide con LUMINA) y `analyze` (estadística, figuras, veredicto). En la práctica solo usas
`run.py` y `analyze.py`.

| Nivel | Comando | Para qué | Duración aprox. |
|---|---|---|---|
| Humo | `python3 run.py --quick` | confirmar que el código corre (NO es veredicto) | < 1 min |
| Estándar | `python3 run.py --jobs 8` | **veredicto real** con IC apretados | V-R ~20–40 min · V-NU ~5–15 min |
| Archival | `python3 run.py --full --jobs 8` | corrida completa pre-registrada (M=500) | horas |

`analyze.py` **encuentra solo** la última corrida de esa prueba; no hace falta pasarle ninguna
ruta:

```bash
cd construct-validation/tests/v_r
python3 run.py --jobs 8        # nivel estándar (predeterminado)
python3 analyze.py            # analiza la corrida recién hecha
```

Sube `--jobs` al número de núcleos de tu máquina (8 está bien). `run.py` crea
`results/run_<fecha>_<ID>/` con `design.json`, `raw/`, `figures/`, `report.md` y `manifest.json`.
El `manifest.json` recomputa el freeze SHA-256 del motor en cada corrida: si no coincide con el
esperado, la corrida queda invalidada.

> **`--quick` es prueba de humo del código** (malla y M reducidos), no veredicto. En quick,
> algunos criterios de V-R (LOD, β) no alcanzan su valor por resolución de malla, no por el
> motor. El veredicto se emite con el nivel estándar o archival.

## Estructura

```
lumina-construct-validation/
├── GUIA-DE-INICIO.md   puerta de entrada (léela 1º)
├── README.md           este archivo
├── RESULTADOS.md       reporte consolidado de las nueve pruebas
├── FINDINGS.md         bitácora de no-conformidades y control de cambios de diseño
├── PROTOCOL/           protocolo maestro + método (fuente de verdad formal)
├── promote.py          utilidad: promueve una corrida oficial a EVIDENCE/
├── env/                requirements de validación
├── lib/                el instrumento común:
│                        · generators — sistemas sintéticos de respuesta conocida
│                        · reference  — métodos independientes (oráculos numpy, etc.)
│                        · stats      — estimadores y pruebas
│                        · harness    — freeze, corridas, manifest, figuras
├── tests/<prueba>/     por prueba: generate.py · run.py · analyze.py  (las nueve)
├── EVIDENCE/           evidencia curada: por prueba, design/manifest/report + figuras
│   └── INDEX.md        índice de corridas oficiales con veredicto y estado del freeze
└── LICENSE · NOTICE    AGPL-3.0-only
```

Las nueve pruebas bajo `tests/` son `v_r`, `v_xi`, `v_nu`, `v_tau`, `c_phi_stab`, `c_sct`,
`j_mtmm`, `j_roc`, `j_surrogate`, todas con la misma estructura de tres pasos. El directorio
`results/` se genera localmente al correr (un subdirectorio por corrida) y no se versiona.

## Reproducibilidad

Semillas registradas (`design.json`, regla en cada prueba), entorno y freeze hash del motor en
cada `manifest.json`. Una reejecución con el mismo diseño produce los mismos resultados. El motor
está **congelado**; estas pruebas lo miden, no lo modifican.

## Licencia

AGPL-3.0-only. Ver `LICENSE` (texto completo y vinculante) y `NOTICE` (titularidad y avisos).
