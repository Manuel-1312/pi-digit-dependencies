# pi-digit-dependencies

**Autor:** Manuel Sánchez · Independent Researcher, Spain
**GitHub propuesto:** `Manuel-1312/pi-digit-dependencies`
**Asistencia de IA:** ver declaración en `manuscript/DRAFT.md` (Claude:
diseño, código, análisis estadístico; ChatGPT: auditoría independiente)

# Dependencias posicionales en los primeros 10⁹ decimales de π

Investigación retrospectiva v1.0 y protocolo prerregistrado v2.0 que
busca dependencias estadísticas entre dígitos de π en posiciones
relacionadas por transformaciones aritméticas de índice (cuadrática,
cúbica, lineal, composición de la función de conteo de primos, e
interacción trivariada). Resultado: **ningún rechazo** en ninguno de los
seis contrastes ensayados (T1–T6; T4 es una reproducción computacional, no
una prueba independiente), con potencia estadística cuantificada y
trazabilidad criptográfica de principio a fin.

Ver `manuscript/DRAFT.md` para la redacción narrativa completa, o
`reports/RESULTS_V2.md` / `results/v1/results_FINAL_ALL.json` para los
resultados crudos. **Ver `reports/AUDIT_ADDENDUM_V2.md`** para las
correcciones de descripción y reproducibilidad encontradas en las rondas
de auditoría externa (ninguna corrección cambia los estadísticos,
p-valores o decisiones ya reportados). El repositorio es público en
GitHub desde el 7 de diciembre de 2026 (versión `v2.0.0-rc.1`).

## Estructura del repositorio

```
.
├── reproduce.py                 # script maestro: ejecuta v1.0+v2.0 en orden desde un único directorio
├── LICENSE                      # MIT por defecto (el autor puede cambiarla)
├── CITATION.cff
├── .gitignore
├── requirements.txt
├── data/SOURCE.md                # fuente, hashes, instrucciones de descarga (no se vendoriza el .txt de 1GB)
├── preregistration/
│   ├── PREREGISTRATION_V1.md     # reconstrucción retrospectiva del protocolo v1.0 (ver nota de honestidad dentro)
│   └── PREREGISTRATION_V2.md     # prerregistro genuino, congelado antes de leer dígitos para T1-T6
├── src/
│   ├── v1/                       # E1 (d_n vs d_{p_n}), E2 (rachas), 5 controles sintéticos
│   └── v2/                       # diseño de índices T1-T6, calibración de potencia, IPF, discovery+validation,
│                                  # + adenda (ronda 1): v2_step2b (disjunción O(1) memoria), v2_audit2_* (solapes v1, con error conocido),
│                                  # v2_step08_09b (IPF con guardián de convergencia)
│                                  # + adenda (ronda 2): v2_step2c (diseño+calibración T6 optimizado, usado por reproduce.py),
│                                  # v2_audit3_overlap_fixed.py (solapes corregidos, reemplaza a v2_audit2_overlap_check.py)
├── results/
│   ├── v1/                       # JSON de resultados v1.0, incluida adenda de auditoría
│   └── v2/                       # JSON de resultados v2.0, calibraciones, tabla maestra,
│                                  # + datos brutos T6_observed_*.npy, T2_validation_*.npy, T2_permutation_stats.npy,
│                                  # + v2_audit3_overlap_fixed_results.json, v2_RESULTS_V2_hash_status.json
├── reports/
│   ├── RESULTS_V2.md             # informe narrativo de resultados v2.0 con conclusión final (congelado, hash verificado)
│   └── AUDIT_ADDENDUM_V2.md      # correcciones post-ejecución de descripción y reproducibilidad (3 rondas de auditoría externa)
├── audits/external/              # scripts, logs y JSON de auditoría externa recibidos como archivos reales,
│                                  # verificados por SHA-256 y reejecutados de forma independiente (ver AUDIT_ADDENDUM_V2.md A-04)
├── manifests/                    # manifiestos SHA-256 de congelamiento (prerregistro y resultados finales)
└── manuscript/DRAFT.md           # borrador de manuscrito (IMRaD)
```

## Entorno de ejecución original

Python 3.12.10 · NumPy 2.5.5 · SciPy 1.18.1 · cryptography 51.0.0 ·
Windows 11 Pro. Los requisitos de RAM/disco mencionados en
`reproduce.py` son **estimaciones de orden de magnitud** a partir del
tamaño de los arrays involucrados (no se usó un profiler de memoria
durante la ejecución original) — una auditoría externa reporta no haber
podido reproducir el procesamiento completo de los 10⁹ dígitos con ~5,8
GiB de RAM; usar `src/v2/v2_step2b_T6_disjointness_O1_memory.py` en lugar
del script original de diseño de T6 reduce sustancialmente ese requisito
(ver `reports/AUDIT_ADDENDUM_V2.md` A-05).

## Reproducción

```bash
pip install -r requirements.txt
python reproduce.py /ruta/a/un/directorio/vacio
```

`reproduce.py` no descarga nada por sí mismo: coloca primero
`pi-billion.txt` (fuente y SHA-256 en `data/SOURCE.md`) en ese directorio
vacío; el script verifica el hash antes de ejecutar nada y luego corre
todos los pasos de v1.0 y v2.0, en orden, desde ese único directorio de
trabajo (así cada script encuentra los `.npy` que genera el paso
anterior, sin ambigüedad sobre el directorio de ejecución).

Manualmente, en vez de `reproduce.py`:

1. Ejecutar, en orden, los scripts de `src/v1/` (genera `pi_digits.npy`,
   `primes.npy` y los cinco controles sintéticos; cada script indica en su
   cabecera qué archivos `.npy` espera y produce).
2. Ejecutar los scripts de `src/v2/` en el orden que lista `reproduce.py`
   (el diseño de índices y las calibraciones no requieren los dígitos
   reales de π — son sintéticos o combinatorios, por diseño, para separar
   la fase de calibración de la fase de lectura de datos, `step08_09_*`
   en adelante).
3. Cada script escribe su salida como JSON (o `.npy` para los datos
   brutos exportados tras auditoría, ver `AUDIT_ADDENDUM_V2.md` A-03) en
   el **directorio de trabajo desde el que se ejecuta** (el `RUN_DIR` de
   `reproduce.py`), no "junto a su propio archivo .py" en `src/`. Las
   copias ya congeladas de esas salidas, para comparar contra una
   reproducción nueva, viven en `results/v1/` y `results/v2/` de este
   repositorio — no en `src/`. Los manifiestos en `manifests/` dan el
   SHA-256 esperado de cada artefacto en el momento de su congelamiento —
   un hash distinto tras reproducir indica una divergencia a investigar
   (semilla, versión de NumPy/SciPy, orden de operaciones en punto
   flotante, etc.), no necesariamente un error.

Todas las semillas aleatorias están fijadas explícitamente en el código
(semilla principal `20261207` para los controles y calibraciones de v2.0;
ver cada script para las de v1.0). La reproducción debe ser determinista
bit a bit en la misma versión de NumPy/SciPy; pequeñas discrepancias en
paridad de punto flotante entre versiones de BLAS/LAPACK son posibles en
sumas de reducción de arrays muy grandes (T3, T6) y no deberían alterar
ninguna decisión estadística (los márgenes son de varios órdenes de
magnitud).

## Resultado en una línea

Con α_FWER=0,01 (Holm–Bonferroni, 5 pruebas confirmatorias T1/T2/T3/T5/T6),
ningún p-valor ajustado baja de 0,996 — no se encontró evidencia de
dependencia bivariada ni de interacción de tercer orden en las
transformaciones de índice ensayadas, dentro de la potencia cuantificada
en `preregistration/PREREGISTRATION_V2.md` §6 (95% de potencia para
fracciones de inyección de entre 0,026% y 13% según el contraste). Esto no
demuestra independencia universal ni normalidad de Borel de π.

## Limitaciones conocidas (honestidad metodológica)

- `PREREGISTRATION_V1.md` es una reconstrucción retrospectiva, no un
  prerregistro congelado antes de los datos (ver nota dentro del archivo).
- El test de permutación de T2 (N=495) se calibró con 1.000 réplicas
  nulas sintéticas; no se validó con un número mayor de réplicas por costo
  computacional.
- La validación IPF del contraste log-lineal de T6 usa una implementación
  propia (sin `statsmodels`, no disponible en el entorno de ejecución);
  se calibró su error Tipo I y su no-centralidad empírica, pero no se
  comparó directamente contra una implementación de referencia externa.
- Solo se examinaron seis transformaciones de índice entre un espacio
  combinatorio mucho mayor de transformaciones posibles — la ausencia de
  señal en estas seis no generaliza a transformaciones no ensayadas.
- `reports/RESULTS_V2.md` y `preregistration/PREREGISTRATION_V2.md`
  coinciden ambos exactamente con sus hashes históricos
  (`manifests/MANIFEST_V2_FINAL.json` y `manifests/MANIFEST_V2_PREREG.json`
  respectivamente) — restaurados en tres rondas de respuesta a auditoría
  externa; ver `reports/AUDIT_ADDENDUM_V2.md` A-08 para el detalle de por
  qué se rompió esa coincidencia y cómo se recuperó.

## Plan de publicación

- **GitHub** (`Manuel-1312/pi-digit-dependencies`): repositorio público,
  código, historial de cambios, incidencias.
- **Zenodo:** depósito permanente de la versión reproducible con DOI,
  archivando automáticamente cada *release* de GitHub.
- **arXiv:** preprint tras completar la revisión bibliográfica, sujeto a
  sus requisitos de admisión.
- **Revista candidata:** *Experimental Mathematics* (línea temática
  afín, ya ha publicado trabajos sobre aleatoriedad de π) — a confirmar
  tras evaluar el nivel de originalidad exigido.

## Control final antes de publicar

- [x] Experimentos v1.0 completados y reportados.
- [x] Experimentos v2.0 completados y reportados.
- [x] Sensibilidad estadística (potencia) cuantificada.
- [x] Resultados negativos conservados íntegramente (sin selección post-hoc).
- [x] Corrección por comparaciones múltiples (Holm–Bonferroni).
- [x] Referencias bibliográficas iniciales localizadas (`manuscript/DRAFT.md`).
- [ ] Revisión exhaustiva de originalidad (bibliografía completa, no solo preliminar).
- [ ] Auditoría externa del repositorio completo (45+ archivos) por un tercero.
- [ ] Reproducción independiente de los resultados por otro investigador.
- [ ] Verificación de volumen/página/DOI exactos de cada referencia.
- [ ] ORCID del autor (si aplica).
- [x] Publicación del repositorio en GitHub (`v2.0.0-rc.1`).
- [ ] Asignación de DOI vía Zenodo.
- [ ] Envío del manuscrito (arXiv y/o revista).
