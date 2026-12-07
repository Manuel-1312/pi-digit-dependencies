# Resultados — Protocolo v2.0 (pasos 08–09 ejecutados sobre π real)

**Estado: ejecución completada sobre los 10⁹ dígitos reales de π
(`pi-billion.txt`, SHA-256 `f5b642520190fea7f15589a6dc2d364aa7dac4c70f8b02685ed75d3c4b64e03e`),
sin modificar ningún criterio, transformación ni umbral de
`PREREGISTRATION_V2.md` tras observar discovery.**

---

## 1. Resultado global

**Ningún contraste de la familia confirmatoria (T1, T2, T3, T5, T6) rechaza
H₀ bajo Holm–Bonferroni (α=0,01, 5 pruebas).** El p-valor más pequeño de la
familia (T1, p=0,199235) no alcanza siquiera el umbral más laxo de la
escalera de Holm (α/5=0,002), por lo que el procedimiento se detiene en el
primer paso: **no se rechaza ninguna hipótesis**.

**T4 (reproducción computacional de v1.0, fuera de la familia confirmatoria)
reproduce exactamente los valores de v1.0** (`match=True`): mismo χ², misma
información mutua, mismo tamaño muestral. Confirma que el pipeline es
determinista y reproducible, pero no aporta evidencia estadística nueva
(ver nota en `PREREGISTRATION_V2.md` §3).

---

## 2. Tabla de resultados (validation, estadístico primario)

| Exp. | N validation | Estadístico | Valor | df | p-valor | Umbral Holm (rango) | Rechazo |
|---|---|---|---|---|---|---|---|
| T1 (n²) | 15.723 | χ² | 91,5097 | 81 | 0,199235 | α/5=0,002 (rango 1) | No |
| T2 (n³) | 495 | permutación | χ²_obs=78,1502 | — | **0,577421** | α/4=0,0025 (rango 2) | No |
| T3 (2n) | 125.000.000 | χ² | 77,3703 | 81 | 0,593649 | α/3=0,003333 (rango 3) | No |
| T5 (p_{p_n}) | 1.514.666 | χ² | 76,2288 | 81 | 0,629229 | α/2=0,005 (rango 4) | No |
| T6 (trivariante) | 55.555.556 | G² (log-lineal, IPF) | 700,1834 | 729 | 0,772571 | α/1=0,01 (rango 5) | No |

Ninguno de los cinco p-valores está ni remotamente cerca de su umbral de
Holm correspondiente (la razón p-valor/umbral va de ~100× en T1 hasta
~77× en T6). No hay indicio de señal parcial ni de un "casi-rechazo".

**T2 — nota metodológica:** el estadístico primario preregistrado es el
test de permutación (20.000 permutaciones, semilla 20261207), no la
aproximación asintótica χ² (que también se calculó y da p=0,569073,
consistente con el resultado de permutación). Ambos coinciden en no
rechazar H₀. **Recuento exacto de permutaciones** (recuperado para
trazabilidad, auditoría externa lo había reconstruido a partir del
p-valor sin acceso a los datos brutos): de 20.000 estadísticos
permutados, **b=11.548** son ≥ al estadístico observado (χ²_obs=78,1502);
p=(b+1)/(N_perm+1)=11.549/20.001=0,577421 — confirma exactamente la
reconstrucción independiente, y la reejecución con la misma semilla
reproduce bit a bit el resultado original.

**T6 — verificación de convergencia IPF** (condición explícita antes de
aceptar G², por auditoría): el ajuste del modelo `[XY][XZ][YZ]` convergió
en 4 iteraciones tanto en discovery como en validation, con error máximo
absoluto en los tres márgenes bivariados de 2,328×10⁻¹⁰ — convergencia
numérica completa, G² aceptado sin reservas.

---

## 3. Información mutua complementaria (discovery y validation por separado)

| Exp. | I_corr discovery (bits) | I_corr validation (bits) |
|---|---|---|
| T1 | −0,00042734 | 0,00050492 |
| T2 | −0,01992663 | 0,00469008 |
| T3 | 0,00000014 | −0,00000002 |
| T4\* | 0,00000044 | 0,00000037 (idéntico a v1.0) |
| T5 | 0,00000205 | −0,00000228 |
| T6 (pares) | I(X;Y)=−0,00000013 / I(X;Z)=0,00000020 / I(Y;Z)=0,00000003 (disc) ; 0,00000020 / −0,00000039 / 0,00000014 (val) | |

\*T4 fuera de la familia confirmatoria (reproducción).

Todas las cifras son consistentes con ruido de muestreo alrededor de cero
(compárese con el sesgo de Miller–Madow ya sustraído); ninguna señal supera
el orden de magnitud esperado por azar para estos tamaños muestrales. T2
muestra el valor de discovery más alejado de cero (−0,0199 bits, N=495),
pero es exactamente el comportamiento esperado de la varianza de MI con
muestras pequeñas (495 pares, 100 celdas), y su contraste de validación
(el que decide) no lo confirma (p=0,577 en el test de permutación).

---

## 4. Condiciones de ejecución (verificadas)

- **No se modificó ningún contraste, transformación ni umbral** después de
  observar discovery. Los scripts (`v2_step08_09_discovery_validation.py`,
  `v2_step08_09_T6_trivariate.py`, `v2_step10_holm_summary.py`) ejecutan
  discovery y validation en la misma corrida, con los índices y umbrales
  ya congelados en `PREREGISTRATION_V2.md`.
- **Los cinco contrastes se mantienen en la familia de Holm** sin excepción,
  independientemente del resultado de discovery (que era puramente
  exploratorio, tal como estaba prerregistrado).
- **T2 usa el estimador (b+1)/(N_perm+1)** tanto en el test real sobre
  validation como en la calibración de error Tipo I (sección 5).
- **Trazabilidad:** se conservan los p-valores sin corregir y corregidos,
  las tablas de contingencia completas (discovery y validation, 2-way y
  3-way), y este documento reporta el resultado negativo íntegro, sin
  selección post-hoc.

---

## 5. Calibración de T2 a α/5=0,002 (recuperada, trazabilidad completa)

Rerun con registro completo de los 1.000 p-valores nulos (misma semilla
20261207, mismos 20.000 permutaciones por réplica que la calibración
original): a **α=0,01, 6/1.000=0,600%** (idéntico al resultado original,
confirma reproducibilidad exacta). A **α/5=0,002 (umbral Holm real de la
familia de 5 pruebas), 1/1.000=0,100%** (SE binomial≈0,141%) — por debajo
del nominal, sin inflación en la cola relevante. Ver
`v2_T2_calibration_full_pvalues.json`.

**Comprobación cruzada independiente de T6 (auditoría externa):** usando
una parametrización propia de las dependencias bivariadas (no idéntica al
IPF de este documento), 3.000 réplicas multinomiales con semilla 20261207,
N=55.555.556, α=0,002: independencia uniforme 1/1.000 (0,1%), dependencia
exclusivamente bivariada 1/1.000 (0,1%), interacción triple plantada al f
objetivo 944/1.000 (94,4%) — compatible con la potencia teórica del 95% y
con la cifra de 94,9% de una verificación previa. Ambas comprobaciones
confirman que el contraste no rechaza por dependencia bivariada por sí
sola, solo por interacción genuinamente triple.

---

## 6. Tabla maestra final (p-valores originales y ajustados por Holm)

| Exp. | N_val | Estadístico | Valor | df | p original | p ajustado (Holm) | Rechazo |
|---|---|---|---|---|---|---|---|
| T1 | 15.723 | χ² | 91,51 | 81 | 0,199235 | 0,996177 | No |
| T2 | 495 | permutación | 78,15 | — | 0,577421 | 1,000000 | No |
| T3 | 125.000.000 | χ² | 77,37 | 81 | 0,593649 | 1,000000 | No |
| T5 | 1.514.666 | χ² | 76,23 | 81 | 0,629229 | 1,000000 | No |
| T6 | 55.555.556 | G² (IPF) | 700,18 | 729 | 0,772571 | 1,000000 | No |
| T4\* | 12.711.884 | χ² | 87,48 | 81 | 0,291801 | (fuera de familia) | n/a |

\*T4: reproducción computacional de v1.0, `matches_v1_exactly=True`, excluida
de la corrección Holm. p-valor ajustado = min(1, (m−rango+1)·p), definición
monótona estándar; ver `v2_MASTER_TABLE.json`.

## 7. Artefactos generados

- `v2_step08_09_bivariate_results.json` — T1, T2, T3, T4, T5 completos
  (discovery + validation, MI, χ², conteos conjuntos).
- `v2_step08_09_T6_results.json` — T6 completo (discovery + validation,
  MI por pares, diagnóstico de convergencia IPF, G², p-valor).
- `v2_FINAL_HOLM_SUMMARY.json` — decisión Holm–Bonferroni ordenada por
  p-valor, con umbrales exactos por rango.
- `v2_T2_calibration_full_pvalues.json` — calibración de error Tipo I de
  T2 con traza completa de 1.000 p-valores, a α=0,01 y α/5=0,002.
- `v2_MASTER_TABLE.json` — tabla maestra consolidada con p-valores
  originales y ajustados por Holm.

---

## 8. Conclusión

Con los cinco contrastes prerregistrados (T1: n²; T2: n³; T3: 2n; T5:
p_{p_n}; T6: dependencia trivariante d_n/d_{2n}/d_{3n}), **no se encuentra
evidencia de dependencia posicional en los dígitos decimales de π** más
allá de lo esperado por azar, bajo control riguroso de comparaciones
múltiples. El resultado es coherente con v1.0 (T4, reproducción exacta) y
extiende la ausencia de señal a transformaciones de crecimiento polinómico
superior (T2), lineal con razón 2 (T3), composición doble de la función
prima (T5), y — de manera más novedosa — a una interacción genuinamente
trivariada (T6) que ningún par de las tres variables detectaría por
separado. Dentro de la sensibilidad cuantificada en `PREREGISTRATION_V2.md`
§6 (potencia del 95% para fracciones de inyección de 0,024%–13%, según el
contraste), los dígitos de π en estos conjuntos de índices se comportan
como ruido uniforme independiente.

Este es un resultado negativo honesto, reportado íntegramente según lo
prerregistrado.

**Corrección de alcance (incorporada tras auditoría externa):** la
formulación "se comportan como ruido uniforme independiente" en el párrafo
anterior sobregeneraliza lo que los contrastes realmente prueban — T6
específicamente contrasta la ausencia de interacción de tercer orden
*permitiendo* dependencias bivariadas arbitrarias (el modelo nulo de IPF
preserva los márgenes 2-way observados, no los fuerza a ser uniformes), y
no todos los contrastes evalúan directamente la uniformidad marginal de
cada dígito por separado. La formulación correcta, y la que se adopta como
conclusión final de v2.0, es:

> No se encontró evidencia estadísticamente significativa de dependencia
> bivariada ni de interacción de tercer orden en las relaciones
> posicionales examinadas, dentro de los primeros 10⁹ decimales de π y
> bajo los criterios y modelos estadísticos prerregistrados.

Esto **no** demuestra independencia universal de los dígitos de π, ni su
normalidad en el sentido de Borel, ni refuta H₂ en general — solo que,
para las cinco transformaciones de índice ensayadas y con la potencia
cuantificada en `PREREGISTRATION_V2.md` §6, no se detecta la señal
específica que cada contraste buscaba.
