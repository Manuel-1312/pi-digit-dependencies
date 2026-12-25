# Adenda de auditoría — v2.0

**Estado: adenda post-ejecución.** `preregistration/PREREGISTRATION_V2.md`
y `reports/RESULTS_V2.md` permanecen como registro histórico de lo
efectivamente prerregistrado y ejecutado; **no se modifica retroactivamente
ningún criterio, estadístico o decisión ya tomada tras observar
resultados.** Este documento corrige imprecisiones de *descripción* y
cierra huecos de *reproducibilidad* detectados en tres rondas de
auditoría externa exhaustivas realizadas sobre el repositorio real
(código, JSON, manifiestos, y en la tercera ronda un paquete de
evidencias con scripts y logs reales recibido, verificado por hash y
reejecutado de forma independiente) distribuido como archivo comprimido
para revisión, no sobre resúmenes de chat. Cuando se redactaron A-01 a
A-08 el repositorio aún no era público; se publicó en GitHub el 7 de
diciembre de 2026 como `v2.0.0-rc.1`. A-09 y A-10 se añadieron después
de esa publicación.

Cada punto cita el hallazgo original de la auditoría (A-01 a A-08, más
A-09 y A-10 tras la publicación) y la acción tomada. A fecha de esta versión, **A-02, A-03, A-04, A-07, A-08, A-09
y A-10 están resueltos**; A-01 tiene su cálculo corregido y verificado de forma
exhaustiva (70/70 pares); A-05/A-06 tienen una solución funcional
(`reproduce.py` ya no usa el script de memoria alta por defecto) con
mejoras adicionales señaladas como pendientes.

---

## A-01 (importante): los cinco contrastes confirmatorios no son
estadísticamente independientes entre sí, ni respecto a v1.0

**Hallazgo:** `PREREGISTRATION_V2.md` §3 y §5 describen T1, T2, T3, T5, T6
como pruebas sobre "subconjuntos de índices de π no examinados en v1.0",
lo que puede leerse como una afirmación de independencia mutua de los
datos subyacentes. Esto es incorrecto en dos sentidos: (1) E2 de v1.0
recorrió los 10⁹ decimales completos, por lo que trivialmente se solapa
con cualquier subconjunto usado después; (2) existe solapamiento real
entre los rangos de posiciones *objetivo* (Y, y Z en T6) de las distintas
transformaciones de v2.0 entre sí.

**Verificación independiente, corregida en una segunda ronda de auditoría**
(`src/v2/v2_audit3_overlap_fixed.py`, sin necesidad de los arrays de 10⁹
elementos): la primera versión de esta comprobación
(`src/v2/v2_audit2_overlap_check.py`, **conservado sin modificar como
registro histórico del error**) tenía un error real, señalado por una
segunda auditoría externa: su función `overlap()` calculaba
`max(0, hi-lo+1)`, es decir, la **longitud del intervalo de valores
solapado**, no el número de posiciones que los dos conjuntos
*efectivamente seleccionan* dentro de ese intervalo. T3_Y (`d_{2n}`),
T6_Y (`d_{2n}`) y T6_Z (`d_{3n}`) no son intervalos densos: son
progresiones aritméticas de paso 2 o 3, y T1_Y/T2_Y son potencias
(cuadrados/cubos) dentro de un rango de índice, no intervalos. Tratarlos
como intervalos densos sobreestimó sistemáticamente el solapamiento real.

`v2_audit3_overlap_fixed.py` recalcula cada par con la aritmética correcta
según el tipo de conjunto (progresión aritmética → conteo de múltiplos del
mcm; potencia → conteo de raíces en el rango; conjuntos indexados por
primos → búsqueda binaria sobre `primes.npy`), sin construir ningún
conjunto grande en memoria. Los 14 pares con solapamiento no nulo
(de 27 pares cruzados entre experimentos distintos comprobados en total,
los 13 restantes verificados como exactamente cero, no solo asumidos):

| Par | Posiciones solapadas (recalculado, corregido) |
|---|---|
| T1_val_Y ∩ T2_val_Y | 6 |
| T1_val_Y ∩ T3_val_X | 2.996 |
| T1_val_Y ∩ T3_val_Y | 2.118 |
| T1_val_Y ∩ T6_val_X | 1.591 |
| T1_val_Y ∩ T6_val_Y | 1.124 |
| T1_val_Y ∩ T6_val_Z | 918 |
| T2_val_Y ∩ T3_val_X | 72 |
| T2_val_Y ∩ T3_val_Y | 46 |
| T2_val_Y ∩ T6_val_X | 41 |
| T2_val_Y ∩ T6_val_Y | 25 |
| T2_val_Y ∩ T6_val_Z | 20 |
| T3_val_X ∩ T5_val_Y | 111.008 |
| T3_val_Y ∩ T6_val_Z | **27.777.778** |
| T4_val_Y ∩ T5_val_Y | 722.174 |

Estas 14 cifras coinciden, dígito a dígito, con las de la segunda auditoría
externa — incluida la corrección del par T3_val_Y∩T6_val_Z de 166.666.666
(primera versión, errónea, de este repositorio) a **27.777.778** (valor
correcto: la densidad de la intersección es 1/6, no la longitud completa
del intervalo solapado, porque un conjunto tiene paso 2 y el otro paso 3).
La cifra de 166.666.666 publicada en la versión anterior de esta adenda y
en `manuscript/DRAFT.md` **era incorrecta** y queda corregida en todo el
repositorio. Resultado completo, incluidos los 13 pares verificados en
cero: `results/v2/v2_audit3_overlap_fixed_results.json`. El archivo
`v2_audit2_overlap_check.py` y su salida `v2_audit2_overlap_results.json`
se conservan sin modificar, marcados aquí como **superados y con un error
conocido** — no se borran, para que el error y su corrección queden
documentados en vez de ocultados.

**Cobertura completa, confirmada con un script independiente recibido y
reejecutado:** `v2_audit3_overlap_fixed.py` solo comprobó los 27 pares
cruzados que involucran los conjuntos "objetivo" (Y, y Z/X en T6) más
relevantes. `audits/external/audit_exact_overlaps.py` (recibido como
archivo real, hash verificado contra `audits/external/SHA256SUMS.txt`,
revisado antes de ejecutarlo — no lee dígitos de π, solo construye una
criba de primos hasta 10⁹ y arrays de índices a partir de los umbrales
A/B ya congelados) comprueba los **70 pares cruzados posibles entre los
13 conjuntos X/Y/Z de las seis transformaciones** (incluidos los
conjuntos "fuente" X de T1, T2, T4, T5, que no se habían comprobado
hasta ahora). Reejecutado aquí de forma independiente
(`audits/external/second_audit_exact_overlaps.json`, 70 filas): confirma
**exactamente los mismos 14 pares no nulos y las mismas 56 cifras cero**
— cobertura completa, no solo de los pares que ya se sospechaba podían
solaparse.

**Por qué esto no invalida los resultados, pero sí su descripción:**
Holm–Bonferroni no requiere independencia entre los estadísticos de
prueba para controlar el FWER (es válido bajo dependencia arbitraria,
propiedad conocida del procedimiento step-down). La decisión de "ningún
rechazo" en `RESULTS_V2.md` **no cambia**. Lo que sí es incorrecto es la
descripción de los cinco contrastes como exploraciones de datos
"inéditos" o mutuamente independientes. La formulación correcta es:

> T1–T6 son cinco (seis, con T4) transformaciones aritméticas distintas
> aplicadas a los mismos mil millones de decimales de π, cuyos rangos de índice
> fuente (X) no se habían usado como variable fuente en v1.0 E1, pero
> cuyos rangos de índice objetivo (Y, Z) se solapan extensamente entre sí
> y con la totalidad de la secuencia ya recorrida por v1.0 E2. Son seis
> *sondas estadísticas distintas* sobre un único conjunto de datos, no
> seis muestras independientes.

Esta formulación sustituye, a todos los efectos interpretativos, la
lectura más fuerte ("subconjuntos no examinados") que podía desprenderse
de la redacción original del prerregistro.

---

## A-02 (importante): formulación imprecisa de H₀

**Hallazgo:** `PREREGISTRATION_V2.md` §2 describe H₀ como "la distribución
conjunta es el producto de las marginales **uniformes**". El código
(`chi2_indep` en `v2_step08_09_discovery_validation.py`) calcula las
frecuencias esperadas como `E_ij = R_i·C_j/N` — esto contrasta
**independencia** entre X e Y, sin exigir que sus marginales sean
uniformes. El código es correcto para su objetivo declarado
(independencia); la descripción de H₀ sobreespecificaba.

**Corrección:**

> H₀ (T1, T2, T3, T4, T5): X=d_n e Y=d_{T(n)} son estadísticamente
> independientes, cualesquiera que sean sus distribuciones marginales
> (no se asume ni se exige uniformidad marginal; el estadístico χ² de
> Pearson con E_ij=R_i·C_j/N contrasta independencia, no uniformidad
> conjunta).
>
> H₀ (T6): no existe interacción de tercer orden entre X=d_n, Y=d_{2n},
> Z=d_{3n} — el modelo log-lineal `[XY][XZ][YZ]` (todas las asociaciones
> de a pares permitidas, sin término triple) ajusta tan bien como el
> modelo saturado. Esto **permite** dependencia bivariada arbitraria entre
> cualesquiera dos de las tres variables; el contraste es específicamente
> sobre la interacción de tercer orden, no sobre independencia conjunta
> completa. (Esta precisión ya se había incorporado a la conclusión de
> `RESULTS_V2.md` tras una ronda de auditoría anterior; aquí se extiende
> formalmente a la definición de H₀ en el prerregistro.)

---

## A-03 (importante): faltaban datos brutos para reproducción estadística
directa

**Hallazgo:** los JSON de resultados de T2 y T6 almacenaban estadísticos
derivados (χ², G², p-valores, tabla conjunta 10×10 para T2) pero no las
tablas de contingencia 10×10×10 completas de T6 ni los vectores
ordenados/el array completo de estadísticos permutados de T2.

**Acción tomada:** se regeneraron y se añaden al repositorio (ver
`results/v2/`):

| Archivo | Contenido |
|---|---|
| `T6_observed_discovery.npy` | tabla de contingencia 10×10×10 cruda, discovery (int64, suma=55.555.555) |
| `T6_observed_validation.npy` | tabla de contingencia 10×10×10 cruda, validation (int64, suma=55.555.556) |
| `T2_validation_X.npy` | vector X de validation de T2 (495 valores, int8) |
| `T2_validation_Y.npy` | vector Y de validation de T2 (495 valores, int8) |
| `T2_permutation_stats.npy` | los 20.000 estadísticos χ² permutados (float64) |

**Verificación de cierre:** se recalculó G² directamente sobre
`T6_observed_validation.npy` con `src/v2/v2_step08_09b_T6_ipf_with_convergence_guard.py`
(IPF con guardián de convergencia, ver A-07): **G²=700,1834438712619**,
coincide exactamente (dígito a dígito) con el valor ya reportado. Se
recalculó también el recuento bruto de permutación de T2 a partir de
`T2_validation_X.npy`/`T2_validation_Y.npy` con la misma semilla:
**b=11.548** de 20.000, p=(11.548+1)/20.001=0,577421 — tercera
reproducción independiente del mismo resultado exacto (la auditoría
externa ya lo había reconstruido a partir del p-valor sin acceso a datos
brutos; ahora el dato bruto está disponible directamente).

---

## A-04 (importante): simulaciones de potencia de T6 citadas en
`RESULTS_V2.md` sin registro de ejecución verificable

**Hallazgo:** `RESULTS_V2.md` §5 citaba cifras de potencia empírica de T6
(94,4%/94,8%) atribuidas a verificaciones de ronda de auditoría previas,
sin script ni log adjunto.

**Acción tomada:** `RESULTS_V2.md` §5 se actualiza para señalar
explícitamente que esas cifras previas no cuentan con registro de
ejecución verificable en este repositorio, y a reemplazarlas por
cualquier simulación que llegue acompañada de su script y su log de
ejecución completos. Si el autor incorpora `audit_pi_repository.py` (el
script de auditoría externa referenciado, con semilla 20261208 y
resultado 95,2%/952 rechazos de 1.000), debe añadirse a
`src/v2/` o a una carpeta `audits/` junto con su log, y entonces (y solo
entonces) citarse como evidencia con procedencia verificable en este
repositorio.

**Estado: RESUELTO (tercera ronda).** El paquete de 12 archivos
(`pi_second_audit_evidence.zip`) se recibió como archivo real y se
verificó: `SHA256SUMS.txt` coincide exactamente con el hash de cada uno
de los 11 archivos que acompaña, calculado de forma independiente en este
repositorio. Se incorporan a `audits/external/`:
`audit_pi_repository.py`/`.log`, `first_audit_recheck.log`,
`second_audit_pi.py`/`.log`, `audit_exact_overlaps.py`/`.log`,
`second_audit_exact_overlaps.json`, `README_AUDIT.txt`, `SHA256SUMS.txt`.

**Revisión de código antes de incorporar (ninguno de los tres scripts
ejecuta código no inspeccionado):** los tres scripts solo leen archivos
del repositorio (manifiestos, JSON, `.npy`) y, para `audit_pi_repository.py`
y `second_audit_pi.py`, extraen mediante `ast.parse` únicamente
definiciones de función concretas (`ipf_no_3way`, `g2_stat`,
`chi2_stat_raw`, `ipf_no_3way_guarded`) de los scripts ya propios de este
repositorio — nunca ejecutan código de nivel superior arbitrario ni leen
los dígitos de π. No escriben ni modifican ningún archivo del repositorio
ni del ZIP de origen.

**Re-ejecución independiente aquí** (no solo lectura del log entregado):
`second_audit_pi.py` se corrió de nuevo contra el repositorio actual
(`audits/external/second_audit_pi_rerun_by_repo_author.log`) y reproduce
exactamente T2 (b=11.548, bitwise match) y T6 (G²=700,1834438712619,
diff=0,0) — tercera y cuarta reproducción independiente del mismo
resultado exacto, y confirma además que `PREREGISTRATION_V2.md` ya no
tiene discrepancias de hash (ver A-08) y que `RESULTS_V2.md` sí las
tenía *antes* de la restauración de este mismo turno.

**Precisión importante sobre la cifra de potencia:** el párrafo de
`RESULTS_V2.md` §5 ahora restaurado a su texto histórico exacto (ver
A-08) cita "944/1.000 (94,4%)" con "3.000 réplicas multinomiales" y una
parametrización bivariada propia. El script `audit_pi_repository.py`
ahora disponible, ejecutado sobre el ZIP original de 45 archivos, da
**952/1.000 (95,2%)** con 1.000 réplicas en el escenario de interacción
modular (y 4/1.000 en los otros dos escenarios, no 1/1.000 como cita el
texto histórico). Las cifras son compatibles en orden de magnitud con la
potencia teórica del 95% (`PREREGISTRATION_V2.md` §6), pero **no son el
mismo número**: la parametrización exacta usada para producir
"944/1.000" en el texto histórico de 2026 sigue sin tener un script
propio verificable en este repositorio — el script ahora incorporado usa
f=0,0006179646510595373 y una matriz de dependencia bivariada distinta
('pair', exponentes 1,0/0,7/0,5), no necesariamente la misma que generó
la cifra original. Se cita aquí el resultado del script **con su propia
cifra exacta (95,2%)**, no como validación retroactiva de "94,4%", que
permanece como una afirmación histórica sin script exactamente
coincidente — la distinción entre ambas cifras se mantiene explícita en
vez de fundirlas en una sola.

---

## A-05 (moderado): consumo de memoria innecesario en el diseño de T6

**Hallazgo:** `v2_step2_T6_design_and_calibration.py` construye tres
`set` de Python con 111.111.111 enteros cada uno para verificar
disjunción, lo que puede consumir decenas de GB de RAM en CPython.

**Acción tomada (primera ronda):** se añadió `src/v2/v2_step2b_T6_disjointness_O1_memory.py`,
que verifica la misma disjunción con tres comprobaciones algebraicas en
memoria O(1) (`2(A+1)>B`, `3(A+1)>2B`, `3B≤N`), válidas por la
inyectividad de n↦n, n↦2n, n↦3n sobre enteros positivos. **No cambia
A6, B6 ni el recuento de candidatos** (111.111.111, confirmado de nuevo).

**Corrección (segunda ronda de auditoría, hallazgo real):** esa primera
acción fue insuficiente. `reproduce.py` seguía llamando primero al script
original de consumo de memoria alto y *después* al de verificación O(1),
es decir, el problema de memoria permanecía en la ruta de reproducción
por defecto — el script O(1) solo *añadía* una comprobación barata, no
*sustituía* la cara. Se añade ahora `src/v2/v2_step2c_T6_design_and_calibration_OPTIMIZED.py`,
reemplazo completo del script de diseño+calibración (mismos controles
sintéticos de información mutua, mismo chequeo de grados de libertad
log-lineal) que sustituye únicamente la construcción de los tres `set()`
gigantes por la comprobación algebraica. **Verificado: produce exactamente
los mismos valores** que el script original (`candidates=111.111.111`,
mismas cifras de MI hasta el último dígit, mismos `df`), solo añade un
campo `method` como metadato. `reproduce.py` (ver A-06) ahora llama
únicamente a este script optimizado en su ruta por defecto; el script
original de 1.ª ronda se conserva sin tocar como registro histórico
congelado (su hash sigue coincidiendo con `MANIFEST_V2_PREREG.json`) pero
ya no se ejecuta por defecto. Mismo tratamiento recomendado (no aplicado
todavía) para T3 y los controles sintéticos de v1.0: usar
`np.load(..., mmap_mode="r")` y procesamiento por bloques.

---

## A-06 (moderado): instrucciones de reproducción incompletas

**Hallazgo:** no existía un script maestro de reproducción; los scripts
asumen ejecutarse desde un directorio de trabajo común, lo cual no estaba
declarado con suficiente claridad.

**Acción tomada:**
- `reproduce.py` (nuevo, raíz del repositorio): ejecuta todos los pasos
  de v1.0 y v2.0 en orden desde un único directorio de trabajo explícito,
  verificando el SHA-256 de `pi-billion.txt` antes de empezar.
- `LICENSE` (MIT, por defecto — el autor puede cambiarla).
- `CITATION.cff` añadido.
- `.gitignore` añadido (excluye los `.npy` grandes y regenerables por
  nombre explícito, preservando los pequeños exportados en A-03).
- Documentación de entorno (ver README, sección "Entorno de ejecución
  original"): Python 3.12.10, NumPy 2.5.5, SciPy 1.18.1, cryptography
  51.0.0, Windows 11 Pro. Los requisitos de RAM/disco en `reproduce.py`
  y el README son **estimaciones de orden de magnitud a partir del
  tamaño de los arrays involucrados, no mediciones de un profiler** —
  esto se declara explícitamente para no aparentar una precisión que no
  se tiene.

---

## Hallazgos menores de la tercera ronda de auditoría externa

- **`results_FINAL_ALL.json` sin generador explícito (moderado):** era
  exactamente la combinación de `results_pi.json` +
  `results_controls_part1.json` + `results_controls_part2.json`
  (verificado: `merged == final` byte a byte antes de cualquier cambio).
  Se añade `src/v1/step7_aggregate_results.py` (nuevo paso en
  `reproduce.py`, al final de `V1_STEPS`) que realiza exactamente esa
  combinación; probado en el propio `results/v1/` y confirmado que el
  hash de `results_FINAL_ALL.json` no cambia
  (`98b2166d...336ebab7`, igual en `manifests/MANIFEST_V1_FREEZE.json`).
- **Rutas de `audits/external/SHA256SUMS.txt` no coinciden con la
  estructura de este repositorio (bajo):** el paquete recibido tenía
  `historical_v2/preregistration/...` y `historical_v2/reports/...`,
  que aquí se usaron para restaurar `preregistration/PREREGISTRATION_V2.md`
  y `reports/RESULTS_V2.md` en su ubicación normal, no como copia aparte.
  `SHA256SUMS.txt` y `README_AUDIT.txt` se conservan sin editar (igual a
  como se recibieron); se añade `audits/external/PATH_MAPPING.md` con la
  tabla de correspondencia de rutas, sin tocar los archivos recibidos.
- **README describía incorrectamente dónde escriben los scripts su
  salida (bajo):** decía "junto a su nombre" (dando a entender
  `src/`); corregido para indicar que escriben en el directorio de
  trabajo (`RUN_DIR` de `reproduce.py`), mientras que las copias
  congeladas para comparar viven en `results/v1/` y `results/v2/`.
- **Docstring de `reproduce.py` mencionaba una descarga automática
  inexistente (bajo):** corregido — el script nunca descarga
  `pi-billion.txt`, solo verifica su hash si ya está en `RUN_DIR`.
- **Advertencias `RuntimeWarning` inocuas al calcular 0·log(0) en el
  control sintético (bajo):** `v2_step2c_T6_design_and_calibration_OPTIMIZED.py`
  ahora envuelve ese cálculo en `np.errstate(divide='ignore', invalid='ignore')`,
  igual que ya hacía `mi_bits()` en el mismo archivo. Verificado con
  `python -W error`: cero advertencias, mismos valores numéricos exactos.
- **Manuscrito (`manuscript/DRAFT.md`):** matizada la frase sobre
  potencia estadística en el control positivo de v1.0 ("detectado en
  esta realización, con elevada potencia teórica", no "detectado de
  forma fiable a partir de f=0,001"); añadida una salvedad explícita en
  §4.3 de que un análisis de potencia no es una prueba de equivalencia ni
  un límite de confianza riguroso sobre el efecto real; reformulada la
  afirmación de prerregistro para distinguir "coincide con la versión
  archivada por hash" de "se puede certificar independientemente cuándo
  se creó"; añadida una distinción explícita entre auditoría
  computacional mediante IA (documentada) y revisión científica humana
  independiente (pendiente); completados el venue de Jaditz (2000, *The
  American Statistician*) y la referencia completa de Sourabh,
  Chakraborty & Das (2009).

---

## A-07 (moderado): el ajuste IPF no interrumpía la ejecución si no
convergía

**Hallazgo:** el código registraba `ipf_converged` pero calculaba G² y su
p-valor aunque la convergencia fallara. En los datos archivados la
convergencia fue limpia (4 iteraciones, error de margen 2,328×10⁻¹⁰), por
lo que el resultado reportado no se ve afectado.

**Acción tomada:** `src/v2/v2_step08_09b_T6_ipf_with_convergence_guard.py`
reimplementa el ajuste con una comprobación explícita que **lanza una
excepción** (`RuntimeError`) si no converge dentro de `max_iter` o si el
error máximo de margen excede una tolerancia explícita
(`margin_tol=1e-6`), en vez de reportar silenciosamente un G²
potencialmente inválido. Ejecutado sobre `T6_observed_validation.npy`:
converge (4 iteraciones, mismos errores de margen ~2,3×10⁻¹⁰), G²
idéntico al ya reportado.

---

## A-08 (importante, segunda ronda): discrepancias de hash en los
manifiestos históricos tras la primera adenda

**Hallazgo (segunda auditoría externa):** al añadir notas-puntero hacia
esta adenda directamente en `preregistration/PREREGISTRATION_V2.md` y
`reports/RESULTS_V2.md` durante la primera ronda de respuesta, se rompió
la cadena de verificación criptográfica de esos dos documentos:
`PREREGISTRATION_V2.md` dejó de coincidir con `manifests/MANIFEST_V2_PREREG.json`
(12/13 archivos coincidían) y `RESULTS_V2.md` con
`manifests/MANIFEST_V2_FINAL.json` (22/24). Esto contradice directamente
la instrucción original de conservar los documentos congelados intactos
— una nota-puntero, aunque no cambie ningún criterio ni resultado, sigue
siendo una modificación de un archivo cuyo hash está congelado en un
manifiesto.

**Acción tomada (primera ronda, parcial):**
- `PREREGISTRATION_V2.md`: la nota-puntero se eliminó por completo,
  restaurando la coincidencia exacta con `manifests/MANIFEST_V2_PREREG.json`.
- `reports/RESULTS_V2.md`: solo se pudo eliminar la nota-puntero del
  encabezado. El párrafo de §5 sobre A-04 (editado en sitio durante la
  primera ronda, sin copia de respaldo del texto previo) **no pudo**
  revertirse a su redacción original exacta en ese momento, dejando el
  archivo sin coincidir con `MANIFEST_V2_FINAL.json`.

**Estado: RESUELTO (tercera ronda).** El paquete de evidencias incluye
`historical_v2/reports/RESULTS_V2.md` y
`historical_v2/preregistration/PREREGISTRATION_V2.md`, recuperados por la
segunda auditoría externa del primer ZIP de 45 archivos publicado. Se
verificó, **antes de usarlos**, que su SHA-256 coincide exactamente con
`SHA256SUMS.txt` del propio paquete y, de forma independiente, con los
hashes ya registrados en `manifests/MANIFEST_V2_PREREG.json` y
`manifests/MANIFEST_V2_FINAL.json` respectivamente:

| Archivo | SHA-256 (verificado) | Coincide con manifiesto histórico |
|---|---|---|
| `PREREGISTRATION_V2.md` | `bd91fdd3...0b31dd1` | Sí, `MANIFEST_V2_PREREG.json` |
| `RESULTS_V2.md` | `32ea7326...641d44` | Sí, `MANIFEST_V2_FINAL.json` |

`reports/RESULTS_V2.md` se sustituyó por esta copia byte-exacta
recuperada. **Ambos documentos congelados coinciden ahora exactamente con
sus manifiestos históricos** (confirmado de nuevo con
`audits/external/second_audit_pi.py`, reejecutado aquí:
`mismatch: []` en ambos manifiestos — ver
`audits/external/second_audit_pi_rerun_by_repo_author.log`). Ninguna
cifra, p-valor, tabla o estadístico fue tocado en ningún momento de este
proceso — solo se restauró el texto exacto que ya existía antes de la
primera ronda de respuesta a la auditoría. `results/v2/v2_RESULTS_V2_hash_status.json`
se actualiza para reflejar `matches_historical_freeze: true`.

---

## A-09 (importante, tras la publicación): 27 archivos no coincidían con `MANIFEST_REPO.json` en un clon de GitHub

**Hallazgo (revisión del autor tras la publicación):** en un clon limpio
de `v2.0.0-rc.1`, 27 de los 80 archivos listados en `MANIFEST_REPO.json`
tenían un SHA-256 distinto del registrado: los 26 JSON de `results/v1/`,
`results/v2/` y `manifests/`, y el log
`audits/external/second_audit_pi_rerun_by_repo_author.log`. En
consecuencia, `python audits/external/second_audit_pi.py .` fallaba en su
primera comprobación (`AssertionError` en la verificación del
manifiesto). Los de esos 27 archivos que también figuran en
`manifests/MANIFEST_V1_FREEZE.json`, `MANIFEST_V2_PREREG.json` y
`MANIFEST_V2_FINAL.json` tampoco coincidían con esos manifiestos.

**Causa:** los hashes se calcularon sobre archivos con fin de línea CRLF
(el entorno original era Windows 11), y esos 27 archivos se subieron con
LF. El contenido es el mismo salvo el fin de línea: al convertir cada uno
de LF a CRLF, su SHA-256 y su tamaño coinciden exactamente con los del
manifiesto.

**Acción tomada:** se restauraron los bytes originales (CRLF) de esos 27
archivos. `.gitattributes` (`* -text`, presente desde `v2.0.0-rc.1`)
impide que git convierta los fines de línea. No cambió ningún valor,
estadístico ni decisión. Tras el cambio, 80/80 archivos coinciden con
`MANIFEST_REPO.json`, y `second_audit_pi.py .` supera la comprobación del
manifiesto y recalcula los estadísticos de T1–T5 con los mismos valores
ya reportados. Las entradas de `README.md`, `CITATION.cff` y esta adenda
en `MANIFEST_REPO.json` se actualizaron porque estos tres archivos se
editaron en esta ronda.

---

## A-10 (menor): fracción de inyección mínima detectable distinta entre documentos (0,024% frente a 0,026%)

**Hallazgo:** `reports/RESULTS_V2.md` §8 dice que la potencia del 95% se
alcanza con fracciones de inyección "de 0,024%–13%"; `README.md` y
`manuscript/DRAFT.md` dicen 0,026%.

**Explicación:** la cifra calculada para T3 en `manuscript/DRAFT.md`
§3.3, con α/5 = 0,002, es 0,025879%, que se redondea a 0,026%. El valor
0,024% coincide con la fracción de T3 para α = 0,01 en
`preregistration/PREREGISTRATION_V2.md` §6 (0,0240%). Para el umbral α/5
de los cinco contrastes confirmatorios, la cifra correcta es 0,026%.
`RESULTS_V2.md` no se corrige porque está congelado por hash (ver A-08).

---

## A-11 (importante): el README presentaba v2.0 como "prerregistro genuino"

**Hallazgo:** `README.md` llamaba a `PREREGISTRATION_V2.md` "prerregistro
genuino, congelado antes de leer dígitos". Un lector no puede comprobarlo:
el protocolo y los resultados se publicaron por primera vez en el mismo
commit (`ac8757d`, 7 de diciembre de 2026) y no hay sello de tiempo de un
tercero. `manuscript/DRAFT.md` ya lo advertía; el README no.

**Acción tomada:** el README dice ahora qué prueban los hashes y qué
depende de la palabra del autor. También se quitaron del README el plan de
publicación y la lista de control internos (lo pendiente queda en su
sección "Pendiente"), y de `LICENSE` una nota ajena al texto MIT. No
cambia ningún protocolo, dato, estadístico ni resultado.

---

## Bibliografía — correcciones confirmadas por auditoría externa

Ver `manuscript/DRAFT.md`, sección de Referencias, ya actualizada con:

- Champernowne (1933): Journal of the London Mathematical Society,
  vol. 8(4), pp. 254–260.
- Bailey, Borwein & Plouffe (1997): Mathematics of Computation,
  vol. 66(218), pp. 903–913.
- Borwein, Borwein & Galway (2004): Canadian Journal of Mathematics
  (verificar: la auditoría da vol. 56(5), pp. 897–925), **corrección de
  autoría: el segundo autor es David Borwein, no Peter B. Borwein** —
  pendiente de verificación final por el autor contra la fuente original
  antes de envío.
- Drmota, Mauduit & Rivat (2019): Journal of the European Mathematical
  Society, vol. 21(2), pp. 507–548.
- Jaditz (2000): título corregido a *Are the Digits of π an Independent
  and Identically Distributed Sequence?*, vol. 54(1), pp. 12–16 (el
  manuscrito tenía un título distinto, incorrecto).
- Marsaglia (2005): *On the Randomness of Pi and Other Decimal
  Expansions*, InterStat.
- Sourabh, Chakraborty & Das (2009): *Are Subsequences of Decimal Digits
  of PI Random?*, Anale. Seria Informatică — añadida en la segunda ronda
  de auditoría; no estaba en la bibliografía anterior.
- Bailey et al. (2012): *An Empirical Approach to the Normality of π*,
  Experimental Mathematics, vol. 21(4), pp. 375–384.
- Bailey, Borwein, Brent & Reisi (2017): *Reproducibility in
  Computational Science: A Case Study: Randomness of the Digits of Pi*,
  Experimental Mathematics, vol. 26(3), pp. 298–305 (confirmado por
  segunda auditoría externa).

---

## Qué no se ha hecho en esta adenda (actualizado tras la tercera ronda)

- No se ha repetido el procesamiento íntegro de los 10⁹ decimales desde
  cero en un entorno con RAM restringida (ninguna de las auditorías
  externas lo ha logrado con ~5,8 GiB de RAM; esta adenda no lo
  contradice ni lo confirma de forma independiente).
- La cifra histórica de potencia "944/1.000 (94,4%)" en `RESULTS_V2.md`
  §5 (texto original, restaurado) sigue sin un script que la reproduzca
  exactamente — el script ahora recibido e incorporado da una cifra
  cercana pero distinta (95,2%, ver A-04). No se ha intentado adivinar
  la parametrización exacta que produjo la cifra original.
- No se ha completado la revisión bibliográfica exhaustiva de
  originalidad (sigue pendiente, como ya señalaba el manuscrito).
- No se ha aplicado la optimización de memoria por bloques/`mmap_mode`
  sugerida para T3 y los controles sintéticos de v1.0 (señalada como
  pendiente en A-05, no implementada en esta adenda).
- No se ha ejecutado `audit_pi_repository.py` contra el ZIP ORIGINAL de
  45 archivos en este repositorio de trabajo (requeriría conservar ese
  ZIP; se confía en el log ya entregado, verificado por hash, y en la
  reejecución aquí de `second_audit_pi.py` sobre el repositorio actual).
- La reproducción íntegra del procesamiento de los 10⁹ dígitos de π
  desde cero (A-06) sigue sin confirmarse de forma independiente en
  ningún entorno, con o sin restricción de RAM. **Dato positivo, no un
  hueco:** `requirements.txt` fija NumPy 2.5.5/SciPy 1.18.1 (la versión
  de este repositorio de trabajo); las auditorías externas se
  ejecutaron con NumPy 2.3.5/SciPy 1.17.0, una versión distinta, y
  obtuvieron los mismos estadísticos — evidencia de robustez entre
  versiones, no una brecha de verificación. Lo que sigue sin confirmarse
  es específicamente el *procesamiento completo desde `pi-billion.txt`*
  (no la recomputación desde JSON/`.npy` ya archivados), que requiere
  más RAM/disco de lo que ambas auditorías han podido destinar hasta
  ahora.
- La revisión científica por un investigador humano independiente (no
  solo auditoría computacional mediante otra herramienta de IA) sigue
  pendiente — ver declaración de asistencia por IA en el manuscrito.
