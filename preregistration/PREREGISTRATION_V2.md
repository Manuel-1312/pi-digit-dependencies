# Preregistro — Protocolo v2.0
## Dependencias posicionales en los dígitos decimales de π

**Estado: CONGELADO antes de ejecutar discovery o validation sobre π.**
Este documento fija hipótesis, construcción de índices, exclusiones, partición
discovery/validation, estadísticos, umbrales de rechazo y corrección por
comparaciones múltiples. Ninguna cifra de este documento se ha calibrado
usando los dígitos reales de π; las digitadas usadas para diseño y
calibración son enteramente sintéticas (ChaCha20 / uniforme i.i.d.) o
puramente combinatorias (aritmética de índices).

Herencia de v1.0: el protocolo v1.0 (10⁹ dígitos, E1 sobre d_n vs d_{p_n}, E2
rachas de 0/9) queda congelado con su adenda de auditoría. v2.0 es una
extensión, no una revisión retroactiva de v1.0.

---

## 1. Principio de separación confirmatorio/exploratorio

Los criterios de éxito de cada experimento T1–T6 se fijan en este documento
**antes** de leer los dígitos de π para esa transformación. El orden de
ejecución autorizado es:

1. Congelar v1.0 y su adenda de auditoría. ✅ (completado)
2. Generar manifiesto SHA-256 de los artefactos de v1.0. ✅ (completado, `MANIFEST_V1_FREEZE.json`)
3. Redactar y congelar este documento. ✅ (este archivo)
4. Calcular cardinalidades efectivas de T1–T6. ✅ (sección 3)
5. Verificar ausencia de solapamiento dentro de cada experimento. ✅ (sección 3, verificado por código, no por fórmula)
6. Calibrar potencia y tasas de falsos positivos. ✅ (secciones 4–6,
   cifras finales verificadas en auditoría independiente — `v2_audit_verification.json`)
7. Validar los controles sintéticos. ✅ (secciones 5, 6, 7 — incluye
   calibración final de T2 por permutación y validación IPF del
   contraste log-lineal de T6, ambas cerradas)
8. Ejecutar discovery sobre π. **PENDIENTE — no autorizado hasta nueva instrucción explícita.**
9. Ejecutar validation sin modificar el protocolo. **PENDIENTE.**
10. Documentar todos los resultados, incluidos los negativos. **PENDIENTE.**

---

## 2. Hipótesis

Para cada transformación T_k(n), con X=d_n, Y=d_{T_k(n)} (o la tupla
correspondiente en T6):

- **H₀ (nula, por transformación):** X e Y son independientes; la
  distribución conjunta es el producto de las marginales uniformes.
- **H₁ (alternativa, por transformación):** existe dependencia detectable
  por el estadístico primario definido en la sección 4.

No se formula una hipótesis global "π es dependiente/independiente": cada
T_k se trata como una prueba independiente sobre una transformación de
índice concreta, con su propio tamaño muestral y su propia potencia.

---

## 3. Transformaciones, cardinalidades exactas y exclusión de solapamiento

Construcción general: para cada transformación monótona T(n), se restringe
n a un subrango superior (A, B] tal que el rango de n y el rango de T(n)
sean conjuntos de índices disjuntos, verificado programáticamente (no solo
por fórmula) antes de cualquier lectura de dígitos. B es el límite natural
de disponibilidad de dígitos (T(n) ≤ 10⁹); A es el umbral mínimo que
garantiza disjunción, hallado por búsqueda exacta.

| Exp. | Transformación | B (máx. natural) | A (umbral disjunción) | Candidatos exactos | Verificación |
|---|---|---|---|---|---|
| T1 | n² | 31.622 | 177 | **31.445** | Solapamiento=0, T inyectiva, comprobado por código |
| T2 | n³ | 1.000 | 10 | **990** | Solapamiento=0, T inyectiva, comprobado por código |
| T3 | 2n | 500.000.000 | 250.000.000 | **250.000.000** | Solapamiento=0, comprobado por código |
| T4 | p_n | 50.847.534 | 25.423.767 | **25.423.767** | Construcción **idéntica a v1.0 E1**, fijada por continuidad (ver nota) |
| T5 | p_{p_n} | 3.048.955 | 19.624 | **3.029.331** | Solapamiento=0, T inyectiva, comprobado por búsqueda numérica exacta |
| T6 | (d_n, d_{2n}, d_{3n}) trivariante | 333.333.333 | 222.222.222 | **111.111.111** tripletas | Tres conjuntos de posiciones pairwise-disjuntos, comprobado por código |

**Nota sobre T4:** se mantiene exactamente la construcción de índices de
v1.0 (no se reoptimiza para maximizar candidatos) porque su función es
distinta: es una **reproducción computacional** del cálculo de v1.0 (mismo
pipeline, mismos índices, mismos dígitos), no una replicación estadística
independiente. Una repetición exacta de E1 sobre los mismos dígitos no
constituye evidencia nueva contra H₀; solo confirma que el cómputo es
determinista y reproducible. Cualquier afirmación sobre "replicación" para
T4 se reportará como reproducción computacional, explícitamente etiquetada
como tal. **Por esta misma razón, T4 queda excluida de la familia
confirmatoria de comparaciones múltiples (sección 5): no aporta una prueba
estadística nueva, por lo que incluirla en el ajuste de Holm–Bonferroni
diluiría innecesariamente el umbral de las cinco pruebas que sí son
evidencia independiente.** Nótese además que v2.0 reutiliza, para T4, un
conjunto de dígitos de π ya analizado íntegramente en v1.0 (misma mitad de
validation de E1); T4 no usa datos "no vistos" en ningún sentido, a
diferencia de T1, T2, T3, T5 y T6, que usan subconjuntos de índices de π no
examinados en v1.0.

**Nota sobre T6:** la construcción con razón de escalado 1:2:3 exige que la
condición más restrictiva sea la disjunción entre el rango 2n y el rango 3n
(no entre n y 2n), lo que fija A=⌈2B/3⌉ aproximadamente. Esto da
111.111.111 tripletas candidatas, superior a la estimación de trabajo previa
de 83.333.333 — la diferencia no invalida el diseño anterior (ambas cifras
son válidas bajo esquemas de exclusión distintos); se adopta aquí la cifra
mayor porque la disjunción se verificó exhaustivamente por código, no por
aproximación.

**Observación general:** la pérdida de candidatos por la exigencia de
disjunción es muy pequeña para transformaciones de crecimiento rápido (T1:
0,56% perdido; T2: 1,0% perdido; T5: 0,64% perdido) y exactamente la mitad
para transformaciones lineales (T3: 50% perdido por construcción, ya que la
razón de escalado es 2). T6, con razón 3, pierde **2/3 (66,67%)** de los
candidatos del dominio natural (B6=333.333.333) y retiene exactamente 1/3
(33,33% = 111.111.111/333.333.333) — corregido de una versión anterior de
este documento que afirmaba erróneamente una pérdida de 1/3.

---

## 4. Estadísticos, partición discovery/validation y umbrales

Para cada T_k (bivariante: T1–T5):

1. Candidatos exactos de la sección 3 → partición discovery/validation
   50/50 (±1 si es impar, asignando el excedente a validation, como en
   v1.0).
2. **Estadístico primario:** χ² de independencia de Pearson sobre
   validation, con los grados de libertad correspondientes al alfabeto
   (81 para 10×10 bivariante; 729 para el contraste de interacción
   triple en T6 — ver sección 7).
3. **Métrica complementaria:** información mutua corregida por sesgo
   (Miller–Madow), reportada en discovery y validation por separado.
4. **Confirmación:** exclusivamente sobre validation. Discovery es
   exploratorio y no decide rechazo.
5. **Excepción T2:** dado el tamaño muestral pequeño (495 pares en
   validation, frecuencia esperada ≈4,95/celda), el estadístico primario es
   un **test de permutación** (no la aproximación asintótica χ²), con
   20.000 permutaciones y semilla prerregistrada 20261207 — ver sección 6.

---

## 5. Corrección por comparaciones múltiples

- **Familia confirmatoria:** T1, T2, T3, T5, T6 — **cinco** pruebas
  estadísticas independientes sobre subconjuntos de índices de π no
  examinados en v1.0. T4 queda **excluida** de esta familia (ver nota en
  sección 3): es una reproducción computacional de v1.0, no una prueba
  nueva, y se reporta aparte sin corrección por comparaciones múltiples
  (su "umbral de rechazo" es, en rigor, la comparación directa con el
  resultado ya obtenido en v1.0, no un nuevo test de hipótesis).
- **FWER global objetivo:** α = 0,01, compartido entre las cinco
  transformaciones de la familia confirmatoria, no α por transformación.
- **Procedimiento:** Holm–Bonferroni (step-down): se ordenan los cinco
  p-valores de menor a mayor, p₍₁₎ ≤ ... ≤ p₍₅₎, y se rechaza H₀ para la
  i-ésima hipótesis ordenada si p₍ⱼ₎ ≤ α/(5−j+1) para todo j≤i. Esto
  controla el FWER exacto en 0,01 sin asumir independencia entre las
  cinco pruebas, y es válido aunque los tamaños muestrales difieran
  radicalmente entre transformaciones (990 en T2 frente a 250.000.000 en
  T3) porque el procedimiento opera sobre el ranking de p-valores, no
  sobre magnitudes de estadístico. El umbral más conservador de la
  familia (para la hipótesis con menor p-valor) es α/5 = 0,002, no
  α/6≈0,001667 como en un borrador anterior de este documento que incluía
  T4 en la familia.
- Las cinco pruebas (T1, T2, T3, T5, T6) se declaran como la **familia de
  comparación completa** de v2.0 fase 1. Un eventual T7+ en una fase
  posterior constituiría una nueva familia con su propia corrección.

---

## 6. Calibración de potencia (modelo de inyección diagonal sintético)

Modelo de referencia (idéntico al validado en la adenda de auditoría de
v1.0): con probabilidad f, el par tiene dependencia perfecta (Y=X); con
probabilidad (1−f), independencia uniforme. Parámetro de no-centralidad
λ=9Nf² (df=81, bivariante). **N_val corregido** (error de off-by-one en una
versión anterior, detectado en auditoría): la partición discovery/validation
asigna la mitad **floor** a discovery y el resto (mitad **ceiling**) a
validation, por continuidad con v1.0; una versión anterior de esta sección
usaba por error `total // 2` (la mitad floor, es decir el tamaño de
*discovery*) también para N_val en T1, T4 y T5.

| Exp. | N validation (corregido) | f (95%, α=0,01) | pares (α=0,01) | f (95%, α/5=0,002) | pares (α/5) |
|---|---|---|---|---|---|
| T1 | 15.723 | 2,1383% | 336 | 2,3075% | 363 |
| T2 | 495 | — (ver 6.1, test de permutación) | — | — | — |
| T3 | 125.000.000 | 0,0240% | 29.978 | 0,0259% | 32.349 |
| T4\* | 12.711.884 | 0,0752% | 9.560 | — (excluida de la familia, sección 5) | — |
| T5 | 1.514.666 | 0,2179% | 3.300 | 0,2351% | 3.561 |
| T6 | 55.555.556 | 0,05766% | 32.031 | 0,06180% | 34.331 |

\*T4 se reporta con su α=0,01 individual únicamente como control de
consistencia del método (reproduce el valor ya confirmado en la adenda de
v1.0); no participa en la corrección Holm de 5 pruebas (sección 5).

*(Resuelto numéricamente con `scipy.stats.ncx2.sf`, crit=χ²_{1-α}(81),
λ=9Nf², mismo método verificado en la adenda de v1.0 y reverificado en esta
auditoría — `v2_audit_verification.py` / `v2_audit_verification.json`. Los
valores de α/5 reemplazan a los de α/6 de un borrador anterior, consistente
con la exclusión de T4 de la familia confirmatoria de 6 a 5 pruebas; se
conserva también el umbral α/6 como referencia de sensibilidad: T1
2,3246%/366; T3 0,0261%/32.590; T5 0,2368%/3.587; T6 0,06221%/34.563 — ver
`v2_audit_verification.json`.)*

### 6.1 Calibración específica de T2 (test de permutación)

Con N_validation=495 (celda esperada ≈4,95), la aproximación asintótica χ²
es cuestionable, tal como se señaló en la auditoría. Se validó la tasa de
error Tipo I del test de permutación bajo H₀ pura (datos sintéticos
uniformes i.i.d., **no π**) con 1.000 repeticiones independientes de
N=495 pares nulos, cada una evaluada con 20.000 permutaciones (p-valor
estimado como (b+1)/(N_perm+1), b=número de estadísticos permutados
≥ el observado), semilla 20261207.

**Resultado final (ver `v2_T2_permutation_calibration.json`):** 6/1.000
rechazos a α=0,01 → tasa empírica de error Tipo I = **0,600%**. Intervalo
de confianza exacto (Clopper–Pearson) al 95%: **[0,2205%, 1,3013%]**,
que contiene el valor nominal 1% — calibración correcta, sin evidencia de
sesgo sistemático del test de permutación para este tamaño muestral.
Ejemplos de p-valores bajo H₀ (primeras 5 repeticiones): 0,639; 0,489;
0,672; 0,121; 0,468.

### 6.2 T6: control positivo multivariante

Control sintético: X,Y ~ Uniforme(10) i.i.d., Z=(X+Y) mod 10. Verificado
con M=5.000.000 muestras sintéticas:

| Cantidad | Valor verificado | Valor esperado |
|---|---|---|
| I(X;Y) | 0,00000095 bits | 0 |
| I(X;Z) | 0,00000081 bits | 0 |
| I(Y;Z) | −0,00000069 bits | 0 |
| H(Z\|X,Y) | 0,00000000 bits | 0 |
| I(Z; X,Y) | 3,321926 bits | log₂(10) = 3,321928 |

Confirma: una dependencia trivariante perfecta es completamente invisible a
los tres estadísticos bivariados por pares, y solo aparece en el análisis
trivariado conjunto. Este es el fundamento empírico de por qué T6 necesita
un estadístico distinto de χ²-bivariado (sección 7).

---

## 7. T6: modelo log-lineal para la interacción de tercer orden

Tabla de contingencia 10×10×10 (K=10, alfabeto decimal). Grados de
libertad:

- Modelo saturado: K³−1 = **999**
- Contraste de interacción de tercer orden (diferencia entre el modelo
  saturado y el modelo con todas las interacciones por pares pero sin
  término de tercer orden): **(K−1)³ = 729** — confirmado por cálculo
  directo, coincide con el valor propuesto.

**Estadístico primario de T6:** razón de verosimilitudes (G²) del
contraste de interacción de tercer orden, df=729, evaluado sobre
validation. Dado el tamaño de la tabla (1.000 celdas) y el tamaño muestral
disponible (111.111.111 tripletas candidatas, ≈55.555.556 en validation —
ver corrección de N_val en sección 6), la aproximación asintótica es
apropiada (frecuencia esperada por celda ≈55.556, muy por encima del
mínimo convencional de 5).

**Ajuste del modelo [XY][XZ][YZ] sin término triple:** se calcula mediante
iterative proportional fitting (IPF) sobre la tabla 10×10×10, preservando
exactamente los tres márgenes bivariados observados (XY, XZ, YZ) e
imponiendo la ausencia de interacción de tercer orden. `statsmodels` no
está disponible en el entorno de ejecución; se implementó IPF directamente
(`v2_step4_loglinear_IPF_validation.py`), validado así:

- **Calibración nula** (X,Y,Z i.i.d. uniformes, sin dependencia alguna):
  a N≥50.000 (≈50 recuento medio/celda), la media de G² iguala 729±2 SE
  (sin sesgo sistemático) y la tasa de error Tipo I empírica es consistente
  con el nivel nominal. A N=20.000 (≈20 recuento medio/celda) se observó un
  sesgo positivo reproducible (+12 a +13 en la media de G², en dos
  corridas independientes con semillas distintas) — atribuible a sesgo de
  tabla dispersa a bajo recuento por celda, y **sin relevancia para el test
  real** (recuento medio por celda ≈55.556, cuatro órdenes de magnitud por
  encima del régimen donde aparece el sesgo). Ver `v2_T6_loglinear_IPF_validation.json`
  y `v2_null_bias_scaling.json`.
- **No-centralidad bajo inyección** (Z=(X+Y) mod 10 con probabilidad f,
  uniforme independiente en otro caso): se deriva analíticamente λ=9Nf²
  para el contraste de 729 g.l. — misma forma que el caso bivariado, válida
  porque bajo esta inyección los márgenes bivariados poblacionales
  permanecen exactamente uniformes/independientes, de modo que el ajuste
  IPF del modelo sin interacción triple converge al modelo totalmente
  independiente (1/1.000 por celda). Confirmado empíricamente contra G²
  real calculado vía IPF (N=200.000, 150 repeticiones por f): f=0,005 →
  razón empírico/analítico=1,01; f=0,01 → 0,99; f=0,02 → 0,94 (desviación
  esperada al alejarse del régimen lineal en f). El f objetivo para
  potencia 95% (≈0,0006, sección 6) es 10–30× menor que los valores
  probados, dentro del régimen donde la aproximación analítica es más
  fiable. Esta validación confirma el contraste log-lineal real (G² vía
  IPF), no solo la descomposición de información mutua de la sección 6.2.

---

## 8. Qué NO se ha hecho en este documento

- No se ha leído ningún dígito real de π para T1–T6.
- No se ha calculado ningún estadístico sobre π bajo las nuevas
  transformaciones.
- Las cifras de potencia de la sección 6 son teóricas, bajo un modelo de
  inyección específico; no sustituyen una curva de potencia empírica con
  múltiples semillas (pendiente, explícitamente fuera del alcance de este
  congelamiento).
- La calibración del test de permutación de T2 (sección 6.1), ya cerrada
  con resultado final, usó exclusivamente datos sintéticos — igual que la
  validación IPF del contraste log-lineal de T6 (sección 7).

---

## 9. Congelamiento

Este documento se considera congelado en el momento de su primer hash
SHA-256 (ver manifiesto `MANIFEST_V2_PREREG.json`, generado inmediatamente
después de guardar este archivo). Cualquier modificación posterior a los
criterios de las secciones 3–7 constituye un protocolo v2.1 distinto, no
una edición de v2.0.
