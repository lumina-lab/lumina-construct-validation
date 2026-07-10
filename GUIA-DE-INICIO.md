# Guía de inicio — `lumina-construct-validation` (LUMINA v2.2.1b)

> **Empieza por aquí.** Este documento es la puerta de entrada al repositorio. Orden de
> lectura sugerido: **(1) esta guía → (2) `PROTOCOL/` → (3) `README.md` → (4) los reportes
> por prueba en `EVIDENCE/`**. `RESULTADOS.md` te da todos los hallazgos de un vistazo;
> léelo después de esta guía.

## 1. Qué es esto (en una página)

Este repositorio contiene la **validación de constructo** del motor **congelado** LUMINA
v2.2.1b: un conjunto de pruebas basadas en simulación que responden a una sola pregunta —

> **¿Cada métrica de LUMINA mide de verdad el concepto que le da nombre?**

No es verificación del cómputo (que las cuentas estén bien programadas — eso es el banco de
oráculos, ya hecho), ni validación clínica con datos reales (fuera de alcance). Es el paso
intermedio: demostrar, sobre sistemas sintéticos **de respuesta conocida por construcción**,
que cada métrica se comporta como debe.

**Alcance y honestidad (léelo antes de interpretar nada):**
- **Toda la evidencia es sintética.** Los datos se generan con modelos matemáticos y semillas
  fijas; el "valor verdadero" se conoce de antemano. **Nada aquí afirma algo sobre personas,
  señales fisiológicas reales u organizaciones reales.**
- La validación clínica/empírica con datos reales es un paso **posterior y fuera de este repo**.
- El motor está **congelado** (hash SHA-256 verificado en cada corrida). Estas pruebas lo
  miden; no lo modifican.

## 2. Las nueve pruebas de un vistazo

Cada prueba aísla una métrica (o una propiedad) y la contrasta contra un ground truth
analítico o un método de referencia independiente. Veredictos de las corridas oficiales:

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

Los dos **hallazgos F2** y el **FAIL** no son defectos ocultos: son resultados honestos que
el paquete reporta de frente (ver §5).

## 3. Mapa del repositorio

```
lumina-construct-validation/
├── GUIA-DE-INICIO.md   ← estás aquí
├── README.md           instalación y cómo correr (léelo 3º)
├── RESULTADOS.md       reporte final consolidado de todos los resultados (léelo tras esta guía)
├── FINDINGS.md         bitácora de no-conformidades y control de cambios de diseño
├── PROTOCOL/           protocolo maestro: objetivos, ground truth, baselines,
│                       criterios PRE-REGISTRADOS y límites de cada prueba. LÉELO 2º.
├── promote.py          utilidad: promueve una corrida oficial a EVIDENCE/
├── env/                requirements de validación
├── lib/                el instrumento común:
│                        · generators — sistemas sintéticos de respuesta conocida
│                        · reference  — métodos independientes (oráculos numpy, etc.)
│                        · stats      — estimadores y pruebas
│                        · harness    — freeze, corridas, manifest, figuras
├── tests/<prueba>/     por prueba: generate.py · run.py · analyze.py
├── EVIDENCE/           evidencia curada: por prueba, design/manifest/report + figuras
│   └── INDEX.md        índice de corridas oficiales con veredicto y estado del freeze
└── LICENSE · NOTICE    AGPL-3.0-only
```

> Nota: el `README.md` cubre instalación, niveles de corrida y un resumen de las nueve pruebas.
> Para el detalle formal de cada prueba (criterios pre-registrados y límites), la fuente de
> verdad es `PROTOCOL/`.

## 4. Cómo leer una prueba (y reproducirla)

**Para entenderla:** abre `EVIDENCE/<PRUEBA>/report.md` (veredicto + números + figuras) junto
a su `manifest.json` (valores de los criterios, semillas, freeze, entorno) y la sección
correspondiente de `PROTOCOL/`. El `design.json` fija el diseño y las semillas.

**Para reproducirla** (requiere el repo completo de LUMINA; ver `README.md`):
```bash
cd construct-validation/tests/v_r
python3 run.py --jobs 8     # nivel estándar = veredicto real (ver niveles en README)
python3 analyze.py          # analiza la corrida recién hecha
```
Cada corrida recomputa el freeze SHA-256 del motor; si no coincide, la corrida se invalida.
El nivel `--quick` es solo prueba de humo del código, **no** veredicto.

**Modelo de reproducibilidad:** semillas registradas + regla determinista + freeze del motor
en cada `manifest.json`. Misma diseño ⇒ mismos resultados.

## 5. Cómo interpretar los resultados (honestidad de reporte)

- **Oráculos diferenciales:** varias pruebas incluyen un "oráculo" que compara la métrica del
  motor contra una referencia numpy independiente sobre los mismos datos. Sirve para **aislar
  el cómputo de la medición**. En las corridas oficiales estos oráculos son cero (o del orden
  de 1e-5), es decir: el motor mide lo mismo que la referencia.
- **Hallazgos negativos, reportados de frente:**
  - **J-ROC (F2):** un ensamble de indicadores con pesos iguales **no supera** al indicador
    clásico de alerta temprana; la señal vive en los canales primitivos (ξ, r), no en el
    promedio. Es un hallazgo sobre el *ensamble*, no sobre las métricas.
  - **J-SURROGATE (FAIL):** la prueba de surrogate de **ν** tiene una **tasa de falsos
    positivos alta sobre nulos lineales** (detecta no-linealidad con potencia total, pero se
    dispara ante nulos). Está marcado como hallazgo grave a propósito.
- **Estimadores con máscara de régimen:** algunos criterios (p. ej. V-R C1a/C1b) promedian
  sobre una región restringida (acoplamiento K/Kc ≥ 1.5, el régimen donde la métrica tiene
  sentido). Es científicamente correcto y pre-registrado, pero el reporte **no siempre lo
  declara**: al leer un número de "cercanía al valor verdadero", conviene mirar en `analyze.py`
  sobre qué régimen se promedió, y considerar también el peor caso dentro del rango.

## 6. Qué mirar como colaborador

Si tu objetivo es entender el instrumento y verificar que está bien implementado (y desde ahí
proponer los siguientes pasos), un recorrido eficiente es:
1. `PROTOCOL/` — qué promete medir cada prueba y con qué criterios pre-registrados.
2. `lib/` — el instrumento: `generators` (¿el ground truth es correcto?), `reference` (¿los
   oráculos son independientes?), `stats` (¿los estimadores y pruebas son los adecuados?).
3. Un par de `tests/<prueba>/analyze.py` — cómo se calcula cada criterio (incluidas las
   máscaras de régimen del §5).
4. `EVIDENCE/` — los veredictos y figuras.
