# Beyond Digit Normality: Arithmetic-Indexed Dependencies in the First Billion Decimal Digits of π

*Más allá de la normalidad de los dígitos: dependencias entre índices
aritméticos en los primeros mil millones de decimales de π.*

**Autor:** Manuel Sánchez
**Afiliación:** Independent Researcher, Spain
**GitHub:** [Manuel-1312](https://github.com/Manuel-1312)
**ORCID:** [PENDIENTE — añadir si se dispone de uno]
**Palabras clave:** π, digit normality, mutual information, arithmetic
subsequences, log-linear models, reproducibility.
**Tipo de artículo:** Computational research article.

> El título evita deliberadamente la palabra "prerregistrada" en sentido
> global: **v2.0** (T1–T6) se describe como un protocolo **congelado
> internamente antes de ejecutar los nuevos contrastes**, según el
> registro de investigación (ver `preregistration/PREREGISTRATION_V2.md`
> y los manifiestos SHA-256 en `manifests/`); **v1.0** (E1, E2) fue
> reconstruido retrospectivamente a partir de la transcripción de su
> ejecución (ver nota de honestidad en
> `preregistration/PREREGISTRATION_V1.md`). **Precisión añadida tras una
> tercera ronda de auditoría externa:** los hashes SHA-256 verifican que
> el contenido de `PREREGISTRATION_V2.md` coincide con la versión
> archivada en cada etapa; no certifican de forma independiente *cuándo*
> se creó ese contenido (no hay sellado de tiempo de un tercero ni
> repositorio git con historial verificable). La afirmación de
> congelamiento se apoya en el registro de la conversación de
> investigación, no en una prueba criptográfica de antelación temporal.
> Esta distinción se mantiene explícita en todo el manuscrito y determina
> el grado de evidencia que cada fase puede reclamar.

## Declaración de asistencia por inteligencia artificial

Dos asistentes de IA (ChatGPT y Claude) participaron en este trabajo como
herramientas, no como autores: Claude ejecutó el diseño de índices, la
programación de los scripts de `src/`, los cálculos estadísticos
(información mutua, χ², test de permutación, ajuste IPF del modelo
log-lineal, análisis de potencia con `scipy.stats.ncx2`) y redactó
borradores de este manuscrito bajo dirección del autor; ChatGPT realizó
una **auditoría computacional** matemática y metodológica (ejecución de
scripts propios, recomputación de estadísticos desde los datos archivados,
verificación de hashes) en varias rondas, detectando errores reales (ver
`reports/AUDIT_ADDENDUM_V2.md` e historial de revisiones) que se
corrigieron antes de, y después de, ejecutar los pasos de lectura de
datos. **Distinción señalada tras una tercera ronda de auditoría
externa, que se mantiene explícita:** esta auditoría computacional
mediante otra herramienta de IA es de naturaleza distinta a una
**revisión científica por un investigador humano independiente** (peer
review) — la primera está documentada íntegramente en este repositorio;
la segunda **sigue pendiente** y es condición necesaria antes de
cualquier afirmación de validez científica externa al propio equipo
autor-herramientas. La responsabilidad científica final, la
interpretación de los resultados y las decisiones de diseño son del autor
humano.

> Borrador de trabajo. Todas las cifras numéricas provienen directamente de
> `results/v1/`, `results/v2/` y `reports/RESULTS_V2.md` de este
> repositorio; ninguna se ha redondeado más allá de lo ya redondeado en
> esos archivos. Las referencias bibliográficas incluidas en la sección
> final fueron localizadas en una revisión preliminar; el autor debe
> verificar volumen/página/DOI exactos contra la fuente original antes de
> enviar a revisión.

---

## Resumen (Abstract)

La conjetura de normalidad de π —que cada dígito y cada bloque de dígitos
en base 10 aparece con la frecuencia límite esperada bajo independencia
uniforme— sigue sin demostrarse. Es lógicamente compatible con que π sea
computable (y por tanto no aleatorio en el sentido de Martin-Löf) y a la
vez normal: la normalidad es una propiedad estadística de frecuencias
límite, no de incompresibilidad algorítmica. Esto deja abierta una
pregunta distinta y más limitada: ¿existen regularidades estadísticas
detectables entre dígitos situados en posiciones relacionadas por
transformaciones aritméticas simples del índice (cuadrática, cúbica,
lineal, composiciones de la función que devuelve el n-ésimo primo
(p_n, no la función de conteo de primos π(x)), o interacciones
de orden superior)? Presentamos una investigación retrospectiva v1.0 y
un protocolo prerregistrado v2.0 (v2.0 congelado antes de la lectura de
datos; v1.0 reconstruido retrospectivamente con honestidad metodológica
explícita — ver `preregistration/`), que examina seis transformaciones de
índice (T1–T6)
sobre los primeros 10⁹ decimales de π, con controles sintéticos
(criptográfico, normal-no-independiente, automático, automático-normal, e
inyección calibrada), análisis de potencia estadística mediante
`scipy.stats.ncx2`, corrección Holm–Bonferroni por comparaciones múltiples,
y — para la interacción trivariada T6 — un contraste log-lineal validado
mediante ajuste proporcional iterativo (IPF) implementado y calibrado de
forma independiente. Ningún contraste de la familia confirmatoria (T1, T2,
T3, T5, T6; T4 es una reproducción computacional de v1.0, no una prueba
independiente) rechaza la hipótesis nula bajo un error familiar nominal
del 1%. Reportamos este resultado negativo de forma completa y
cuantificada, junto con los 24 artefactos y sus hashes SHA-256 que
permiten su reproducción exacta.

---

## 1. Introducción

### 1.1 Motivación

Un número computable (como π, mediante cualquiera de sus series o
algoritmos de dígito-extracción) no puede ser aleatorio en el sentido de
Martin-Löf: su secuencia de dígitos es generada por un programa finito, y
por tanto es comprimible en el límite por ese programa. Esto no implica,
sin embargo, que sus dígitos sean *predecibles* en un sentido útil, ni que
violen la normalidad de Borel (la propiedad de que cada bloque de longitud
k aparece con frecuencia límite 10⁻ᵏ). La distinción entre tres nociones
—**generar** (calcular dígitos mediante una fórmula conocida),
**predecir** (deducir un dígito a partir de relaciones internas de la
secuencia sin recorrer todos los dígitos previos) y **comprimir**
(encontrar una regla más eficiente que las conocidas)— estructura el
espacio de preguntas abiertas y motiva este trabajo: no investigamos si π
es "verdaderamente aleatorio" (pregunta mal planteada para un número
computable) sino si existen dependencias estadísticas *detectables* entre
posiciones de dígitos relacionadas aritméticamente, que serían
incompatibles con el modelo nulo de dígitos i.i.d. uniformes incluso si π
es normal.

### 1.2 Contexto matemático relevante

- **Fórmulas de extracción de dígitos (tipo BBP):** permiten calcular el
  n-ésimo dígito hexadecimal de π sin calcular los anteriores (Bailey,
  Borwein & Plouffe, 1997). No se conoce una fórmula equivalente general en
  base 10 de tipo Machin; Borwein, Borwein y Galway (2004) demostraron la
  no-existencia de una familia concreta de fórmulas de extracción de
  dígito individual en base b — un resultado que restringe esa familia
  específica, no la posibilidad general de extraer dígitos decimales de π
  por otros medios.
- **Champernowne (1933):** la constante 0,123456789101112…, formada por la
  concatenación de los enteros, es demostrablemente normal en base 10
  (Champernowne, 1933), pero trivialmente *predecible* (determinista y
  comprimible por construcción) — el contraejemplo canónico de que
  normalidad y ausencia de dependencia estadística detectable son
  propiedades distintas. Confirmado empíricamente en este trabajo (v1.0,
  control positivo estructural, ver §4.1): I_corr≈0,0038 bits, χ²≈66.650,
  p≈0 bajo el mismo test E1 que se aplica a π.
- **Secuencias automáticas y Thue-Morse:** una secuencia automática tiene
  complejidad de subpalabra acotada, lo que la hace incompatible con la
  normalidad; Agafonov (1968) demostró que la normalidad se preserva bajo
  reglas de selección de estado finito. Drmota, Mauduit y Rivat (2019)
  demostraron que la secuencia de Thue-Morse evaluada en los índices
  cuadrados *sí* es normal en base 2 — un contraejemplo útil en la
  dirección opuesta (una transformación cuadrática del índice puede
  "normalizar" una secuencia que de otro modo no lo sería).
- **Medida de irracionalidad:** Zeilberger y Zudilin (2020) acotan la
  medida de irracionalidad de π; cotas de este tipo restringen en
  principio la longitud de rachas de un mismo dígito, motivando el umbral
  de anomalía de E2 (v1.0, R_max≥11).

### 1.3 Trabajo relacionado y originalidad

La independencia estadística de los dígitos de π se ha estudiado
repetidamente: Jaditz (2000) aplicó contrastes de independencia a los
dígitos decimales; Marsaglia (2005) sometió 10⁹ decimales a la batería
Diehard; Sourabh, Chakraborty y Das (2009) analizaron segmentos extraídos
de posiciones arbitrarias; Bailey, Borwein, Brent y Reisi (2017)
reevaluaron y en varios casos refutaron anomalías estadísticas reportadas
previamente en π, insistiendo en la importancia de la reproducibilidad.
Bailey et al. (2012) extendieron este tipo de análisis a escalas de hasta
~4×10¹² dígitos hexadecimales. Estos trabajos establecen con claridad que
ni el volumen de 10⁹ dígitos ni el estudio de independencia estadística
de π son, por sí solos, un territorio inexplorado.

Lo que distingue el enfoque de este trabajo no es la escala ni la
pregunta de independencia en sí, sino **qué se compara**: en lugar de
frecuencias de dígitos, bloques consecutivos, rachas o baterías de
aleatoriedad generales, se examinan dependencias entre posiciones
relacionadas por **transformaciones aritméticas explícitas del índice**
(cuadrática, cúbica, lineal, composición de la función de conteo de
primos) y, de forma más novedosa, una **interacción genuinamente
trivariada** (T6) invisible a cualquier contraste bivariado por pares, con
sensibilidad estadística cuantificada para cada contraste. En la revisión
bibliográfica preliminar realizada para este manuscrito no se ha
localizado un trabajo previo que combine estas transformaciones
aritméticas específicas, el diseño de índices disjuntos, los controles de
dependencia graduada y el contraste log-lineal de tercer orden — aunque
esto no debe leerse como una afirmación de prioridad científica sin una
revisión bibliográfica exhaustiva adicional, pendiente de completar antes
del envío.

| Enfoques previos habituales | Enfoque de este trabajo |
|---|---|
| Frecuencias de dígitos | Relaciones entre índices aritméticos (T1–T3) |
| Bloques consecutivos | Composición de índices primos (T4\*, T5) |
| Rachas y autocorrelación | Interacciones de tercer orden (T6) |
| Baterías de aleatoriedad generales (Diehard, etc.) | Sensibilidad estadística cuantificada por contraste |

\*T4 es reproducción, no evidencia nueva (§2.3).

### 1.4 Pregunta de investigación

¿Existe dependencia estadística detectable entre d_n (el n-ésimo decimal
de π) y d_{T(n)} para transformaciones aritméticas T de crecimiento
variado — cuadrática, cúbica, lineal, composición de la función de
posición de primos — o, de forma más general, una interacción
genuinamente trivariada entre d_n, d_{2n} y d_{3n} que ningún par de
estas tres variables revelaría por separado?

---

## 2. Métodos

### 2.1 Datos

10⁹ decimales de π desde una fuente pública verificada por hash (ver
`data/SOURCE.md`). Indexación 1-based: `d_k` es el k-ésimo decimal.

### 2.2 Fase v1.0: E1 (d_n vs d_{p_n}) y E2 (rachas extremas)

**E1:** con `total_primes=π(10⁹)=50.847.534`, se restringe n a la mitad
superior del rango de primos para garantizar que las posiciones fuente y
objetivo sean disjuntas (`n ∈ (25.423.767, 50.847.534]`), partición
discovery/validation 12.711.883 / 12.711.884, estadístico primario χ² de
independencia (df=81) sobre validation, complementado con información
mutua corregida por sesgo de Miller–Madow.

**E2:** longitud de la racha más larga de un dígito fijo (0 o 9) en toda
la secuencia, contrastada contra una cota de unión
`P(R_max≥r)≤2(N−r+1)·10⁻ʳ`, con umbral de anomalía prerregistrado R_max≥11.

**Controles:** ChaCha20 (negativo, criptográfico), Champernowne (positivo
estructural: normal pero no independiente bajo este test), Thue-Morse
(negativo, automática), Thue-Morse-al-cuadrado (negativo, normal en base
2 pero generada por regla automática), e inyección diagonal calibrada
(`d_{p_n}=d_n` con probabilidad f) para verificar sensibilidad del
pipeline a una dependencia conocida.

Ver `preregistration/PREREGISTRATION_V1.md` (nota de honestidad: protocolo
reconstruido retrospectivamente de la transcripción, no congelado
ex-ante) y §4.1 para resultados.

### 2.3 Fase v2.0: T1–T6

Construcción general: para cada transformación T(n), se restringe n a un
subrango superior (A,B] tal que los rangos de n y de T(n) sean conjuntos
de índices disjuntos, verificado programáticamente (búsqueda exacta o
fórmula cerrada para transformaciones monótonas: `isqrt`/`icbrt`/división
entera), no solo analíticamente.

| Exp. | Transformación | Candidatos | N validación |
|---|---|---|---|
| T1 | n² | 31.445 | 15.723 |
| T2 | n³ | 990 | 495 |
| T3 | 2n | 250.000.000 | 125.000.000 |
| T4\* | p_n (= v1.0 E1) | 25.423.767 | 12.711.884 |
| T5 | p_{p_n} | 3.029.331 | 1.514.666 |
| T6 | (d_n, d_{2n}, d_{3n}) | 111.111.111 tripletas | 55.555.556 |

\*T4 reutiliza exactamente la construcción de índices y los dígitos de
v1.0 E1: es una **reproducción computacional**, no una prueba estadística
independiente, y se excluye de la familia confirmatoria por esa razón
(ver `preregistration/PREREGISTRATION_V2.md` §3, §5).

**Estadísticos:** χ² de Pearson (df=81) para T1/T3/T4/T5 sobre
validation; test de permutación (20.000 permutaciones, estimador
p=(b+1)/(N_perm+1)) para T2, dado su tamaño muestral pequeño (frecuencia
esperada ≈4,95/celda); razón de verosimilitudes G² (df=729) del contraste
de interacción de tercer orden para T6, calculado mediante ajuste
proporcional iterativo (IPF) del modelo log-lineal `[XY][XZ][YZ]` (todas
las interacciones de a pares, sin término triple), implementado sin
`statsmodels` (no disponible en el entorno).

**Corrección por comparaciones múltiples:** Holm–Bonferroni step-down,
α_FWER=0,01, sobre la familia confirmatoria de **cinco** pruebas (T1, T2,
T3, T5, T6) — T4 excluida por ser reproducción, no prueba nueva.
**Nota de precisión (añadida tras auditoría externa post-ejecución, ver
`reports/AUDIT_ADDENDUM_V2.md` A-01):** aunque los rangos de índice
*fuente* (X) de T1–T6 no se solapan entre sí por construcción dentro de
cada transformación, sus rangos de índice *objetivo* (Y, y Z en T6) se
solapan entre transformaciones (por ejemplo, 27.777.778 posiciones
compartidas entre los rangos objetivo de T3 y T6, corregido tras una
segunda ronda de auditoría externa que identificó un error de cálculo en
la primera verificación — ver `reports/AUDIT_ADDENDUM_V2.md` A-01), y E2 de
v1.0 recorrió los 10⁹ dígitos completos. Holm–Bonferroni controla el FWER
sin requerir independencia entre los estadísticos de prueba, por lo que
la decisión de rechazo no se ve afectada; pero T1–T6 deben entenderse
como seis sondas estadísticas distintas sobre un único conjunto de datos
compartido, no como seis muestras mutuamente independientes.

**Análisis de potencia:** modelo de inyección diagonal (bivariado:
probabilidad f de dependencia perfecta Y=X, si no independencia uniforme;
no-centralidad λ=9Nf², derivada analíticamente y verificada) y modelo de
inyección modular (trivariado para T6: Z=(X+Y) mod 10 con probabilidad f;
misma forma analítica λ=9Nf², derivada a partir de que los márgenes
bivariados poblacionales permanecen exactamente uniformes bajo esta
inyección). Resuelto numéricamente con `scipy.stats.ncx2` para potencia
del 95% al umbral Holm más conservador (α/5=0,002).

**Validación del contraste log-lineal de T6 (IPF):** calibración nula
(X,Y,Z i.i.d. uniformes) confirma ausencia de sesgo sistemático en G² para
recuento medio por celda ≥50 (el test real opera a ≈55.556/celda); la
no-centralidad empírica bajo inyección modular coincide con la predicción
analítica λ=9Nf² dentro de ~1–6% para f∈[0,005; 0,02], con desviación
esperada al alejarse del régimen lineal en f mayor.

### 2.4 Trazabilidad

Cada versión del protocolo y cada lote de resultados se congela con un
manifiesto SHA-256 (`manifests/`). Ningún criterio se modificó después de
observar resultados de discovery o de validation (verificable comparando
timestamps de commit/hash con el código de ejecución en `src/v2/`).

---

## 3. Resultados

### 3.1 v1.0

| Experimento | Estadístico | Valor | df | p-valor | Resultado |
|---|---|---|---|---|---|
| E1 (d_n vs d_{p_n}) | χ² | 87,4789 | 81 | 0,291801 | No rechazo |
| E2 (racha máxima) | R_max | 9 | — | (umbral: ≥11) | No excede umbral |

**Controles:** ChaCha20 χ²=93,66, p=0,159 (no rechazo, como se espera de
un generador criptográfico). Champernowne χ²=66.649,98, p≈0 (**rechazo
claro** — confirma que el test detecta dependencia estructural cuando
existe, en una secuencia demostrablemente normal). Thue-Morse: nulo en
E1, racha máxima=2. Thue-Morse-al-cuadrado: nulo en E1, racha máxima=28.
Control positivo por inyección calibrada: detectado en esta realización,
con elevada potencia teórica bajo el modelo de inyección diagonal, a
f=0,001 (p=7,5×10⁻¹⁶); no detectado a f=0,0001 (p=0,122) — el pipeline
tiene sensibilidad demostrada en el rango relevante.

### 3.2 v2.0

| Exp. | N_val | Estadístico | Valor | df | p original | p ajustado (Holm) | Rechazo |
|---|---|---|---|---|---|---|---|
| T1 | 15.723 | χ² | 91,51 | 81 | 0,199235 | 0,996177 | No |
| T2 | 495 | permutación | 78,15 | — | 0,577421 | 1,000000 | No |
| T3 | 125.000.000 | χ² | 77,37 | 81 | 0,593649 | 1,000000 | No |
| T5 | 1.514.666 | χ² | 76,23 | 81 | 0,629229 | 1,000000 | No |
| T6 | 55.555.556 | G² (IPF) | 700,18 | 729 | 0,772571 | 1,000000 | No |
| T4\* | 12.711.884 | χ² | 87,48 | 81 | 0,291801 | (fuera de familia) | n/a |

\*Reproduce exactamente v1.0 E1 (`matches_v1_exactly=True`).

### 3.3 Sensibilidad cuantificada (potencia 95%, α/5=0,002)

| Transformación | Fracción de inyección mínima detectable |
|---|---|
| T3 (2n) | 0,025879% |
| T6 (trivariante) | 0,061797% |
| T5 (p_{p_n}) | 0,235098% |
| T1 (n²) | 2,307489% |
| T2 (n³)\* | 13,004832% |

\*T2: aproximación asintótica orientativa; potencia empírica de su test de
permutación no fue estimada directamente (costo computacional).

---

## 4. Discusión

### 4.1 Qué muestra este trabajo

No se encontró evidencia estadísticamente significativa de dependencia
bivariada ni de interacción de tercer orden en las relaciones posicionales
examinadas, dentro de los primeros 10⁹ decimales de π y bajo los criterios
y modelos estadísticos prerregistrados.

### 4.2 Qué no muestra

Esto **no** demuestra independencia universal de los dígitos de π, ni su
normalidad en el sentido de Borel, ni descarta en general que existan
dependencias detectables bajo transformaciones de índice no ensayadas
aquí. En particular, T6 contrasta específicamente la *ausencia de
interacción de tercer orden*, permitiendo dependencias bivariadas
arbitrarias en su modelo nulo (el ajuste IPF preserva los márgenes 2-way
observados, no los fuerza a ser uniformes) — no es un test de
independencia conjunta completa. Tampoco todos los contrastes evalúan
directamente la uniformidad marginal de cada dígito por separado (que ya
está bien establecida empíricamente para π por trabajos previos de mucha
mayor escala).

### 4.3 El valor de un resultado negativo bien cuantificado

El protocolo reporta explícitamente la potencia estadística a la que cada
contraste habría detectado una dependencia de magnitud dada, en lugar de
limitarse a "no se encontró significación". Esto permite matizar la
distinción habitual entre "ausencia de evidencia" y "evidencia de
ausencia" dentro del rango de sensibilidad declarado (0,026%–13% de
fracción de inyección según el contraste) — **con una salvedad
importante, señalada en una tercera ronda de auditoría externa**: un
análisis de potencia frente a un modelo alternativo concreto (inyección
diagonal o modular calibrada) no constituye, por sí mismo, una prueba de
equivalencia estadística ni un límite superior de confianza riguroso
sobre el tamaño del efecto real. Lo que el análisis de potencia permite
afirmar con precisión es más limitado y más correcto: que, *si* existiera
una dependencia de la forma funcional específica modelada y de magnitud
igual o mayor a la indicada, el contraste la habría detectado con la
probabilidad reportada — no que cualquier forma de dependencia por debajo
de ese umbral esté excluida con ese mismo nivel de confianza.

---

## 5. Limitaciones

- `PREREGISTRATION_V1.md` es una reconstrucción retrospectiva del
  protocolo v1.0 (ver nota de honestidad dentro de ese archivo) — no tiene
  el mismo valor epistémico que un prerregistro congelado ex-ante como
  v2.0.
- Solo seis transformaciones de índice de un espacio combinatorio mucho
  mayor fueron examinadas.
- La calibración del test de permutación de T2 y la validación IPF del
  contraste log-lineal de T6 usan un número finito de réplicas sintéticas
  (1.000–3.000); no se exploró la convergencia asintótica con un número
  mayor de réplicas por costo computacional.
- La implementación de IPF para T6 es propia (no se dispuso de
  `statsmodels` en el entorno de ejecución); se calibró su comportamiento
  bajo el nulo y su no-centralidad empírica, pero no se comparó
  directamente contra una implementación de referencia externa de uso
  extendido.
- Los rangos de índice *objetivo* de T1–T6 se solapan parcialmente entre
  sí en 14 de los pares cruzados comprobados (ver
  `reports/AUDIT_ADDENDUM_V2.md` A-01); no son seis muestras mutuamente
  independientes, sino seis sondas estadísticas distintas sobre los
  mismos mil millones de dígitos. Esto no afecta la validez de
  Holm–Bonferroni, pero sí la interpretación de "evidencia acumulada" —
  no debe leerse como seis réplicas independientes que se refuerzan entre
  sí estadísticamente.
- Dos rondas de auditoría externa sobre el código y los datos de este
  repositorio de trabajo (que no ha sido publicado públicamente todavía)
  encontraron deficiencias de reproducibilidad práctica (consumo de
  memoria, falta de datos brutos para T2/T6, ausencia de un script
  maestro de reproducción, un error de cálculo en la verificación de
  solapamientos de A-01, y discrepancias de hash en los documentos
  congelados tras la primera corrección) documentadas y, en la medida de
  lo posible, corregidas en `reports/AUDIT_ADDENDUM_V2.md` y en el código
  añadido en `src/v2/`; la reproducción completa del procesamiento de los
  10⁹ dígitos en hardware con RAM muy limitada (≲8 GiB) sigue sin
  confirmarse de forma independiente.

---

## 6. Disponibilidad de datos y código

Todo el código, los resultados intermedios y finales, y los manifiestos
SHA-256 de congelamiento están en este repositorio. Los dígitos de π no se
distribuyen directamente (ver `data/SOURCE.md` para la fuente verificada
por hash). [PENDIENTE: DOI/repositorio público permanente antes de envío.]

---

## 7. Conclusión

Se ejecutó una investigación retrospectiva v1.0 y un protocolo
prerregistrado v2.0 sobre los primeros 10⁹ decimales de π, examinando
seis transformaciones de índice con controles negativos y positivos,
análisis de potencia, corrección por comparaciones múltiples, y
validación independiente del contraste log-lineal trivariado. Ningún
contraste rechazó su correspondiente hipótesis nula bajo un error
familiar del 1% (para T6 específicamente, ausencia de interacción de
tercer orden, no independencia conjunta completa — ver
`reports/AUDIT_ADDENDUM_V2.md` A-02). No se ha resuelto la
normalidad de π —tampoco era el objetivo—, pero se produce un resultado
negativo cuantificado, con controles, prerregistro y trazabilidad
criptográfica completa, reproducible por terceros.

---

## Referencias

> Localizadas en revisión bibliográfica preliminar (ver turno de ChatGPT
> en el historial de revisión). El autor debe verificar volumen, número de
> página y DOI exactos contra la fuente original antes del envío —
> ninguno se reproduce aquí sin esa verificación final por evitar
> fabricar un dato bibliográfico no confirmado directamente.

**Fundamentos matemáticos**

- Champernowne, D. G. (1933). *The Construction of Decimals Normal in the
  Scale of Ten*. Journal of the London Mathematical Society, 8(4),
  254–260.
- Bailey, D. H., Borwein, P. B., & Plouffe, S. (1997). *On the Rapid
  Computation of Various Polylogarithmic Constants*. Mathematics of
  Computation, 66(218), 903–913.
- Borwein, J. M., Borwein, D., & Galway, W. F. (2004). *Finding and
  Excluding b-ary Machin-Type Individual Digit Formulae*. Canadian
  Journal of Mathematics, 56(5), 897–925. **Nota de corrección:** el
  segundo autor es David Borwein, no Peter B. Borwein como figuraba en una
  versión anterior de este manuscrito (corregido tras auditoría externa;
  pendiente de verificación final por el autor contra la fuente original).
  Sus resultados excluyen una familia concreta de fórmulas tipo Machin en
  base b; no demuestran la imposibilidad general de extraer dígitos
  decimales de π por otros medios.
- Drmota, M., Mauduit, C., & Rivat, J. (2019). *Normality along squares*.
  Journal of the European Mathematical Society, 21(2), 507–548.
- Agafonov, V. N. (1968). *Normal Sequences and Finite Automata*. Doklady
  Akademii Nauk SSSR.
- Zeilberger, D., & Zudilin, W. (2020). *The Irrationality Measure of π
  Is at Most 7.103205334137…*. arXiv preprint.

**Metodología estadística**

- Holm, S. (1979). *A Simple Sequentially Rejective Multiple Test
  Procedure*. Scandinavian Journal of Statistics.
- Phipson, B., & Smyth, G. K. (2010). *Permutation P-values Should Never
  Be Zero*. Statistical Applications in Genetics and Molecular Biology.
- Darroch, J. N., & Ratcliff, D. (1972). *Generalized Iterative Scaling
  for Log-Linear Models*. Annals of Mathematical Statistics. (Base
  teórica del ajuste proporcional iterativo, IPF, usado en `src/v2/` para
  T6.)

**Trabajo experimental relacionado (establece el contexto de
originalidad, §1.3)**

- Jaditz, T. (2000). *Are the Digits of π an Independent and Identically
  Distributed Sequence?*. The American Statistician, 54(1), 12–16.
  (Título y venue corregidos tras auditoría externa; una versión anterior
  de este manuscrito citaba un título distinto e incorrecto y dejaba el
  venue sin especificar.)
- Marsaglia, G. (2005). *On the Randomness of Pi and Other Decimal
  Expansions*. InterStat.
- Sourabh, S., Chakraborty, S., & Das, S. (2009). *Are Subsequences of
  Decimal Digits of PI Random?*. Anale. Seria Informatică (confirmado por
  una segunda ronda de auditoría externa; título y venue añadidos en esa
  ronda, no estaban en la bibliografía preliminar).
- Bailey, D. H., et al. (2012). *An Empirical Approach to the Normality
  of π*. Experimental Mathematics, 21(4), 375–384.
- Bailey, D. H., Borwein, J. M., Brent, R. P., & Reisi, M. (2017).
  *Reproducibility in Computational Science: A Case Study: Randomness of
  the Digits of Pi*. Experimental Mathematics, 26(3), 298–305 (venue
  confirmado por una segunda ronda de auditoría externa).

> El volumen/página/DOI exactos de cada referencia anterior se localizaron
> en revisiones bibliográficas realizadas por asistentes de IA (ver
> `AUDIT_ADDENDUM_V2.md`), no por el autor humano contra la fuente
> primaria. Deben verificarse por el autor antes de envío a revisión —
> ver declaración de asistencia por IA al inicio de este manuscrito sobre
> la distinción entre auditoría computacional y revisión humana.
