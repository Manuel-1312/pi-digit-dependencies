# Preregistro — Protocolo v1.0 (reconstrucción retrospectiva)
## Dependencias posicionales en los dígitos decimales de π

> **Nota de honestidad metodológica:** v1.0 se diseñó y ejecutó por completo
> dentro de una conversación, antes de adoptar la práctica de congelar el
> protocolo en un archivo versionado con hash SHA-256 (práctica introducida
> a partir de v2.0). Este documento **reconstruye** el protocolo tal como
> fue especificado y ejecutado, a partir de la transcripción de la sesión y
> del código fuente en `src/v1/`, sin alterar ningún criterio a posteriori.
> No tiene el mismo valor epistémico que un prerregistro congelado *antes*
> de ver los datos: aquí se reconstruye *después* de tenerlos, aunque el
> código y los resultados muestran que ningún criterio se ajustó tras
> observar los resultados (ver `reports/` y el historial de la sesión).
> Para v2.0 en adelante, ver `PREREGISTRATION_V2.md`, que sí es un
> prerregistro genuino congelado antes del paso de lectura de dígitos.

---

## 1. Alcance

10⁹ decimales de π (ver `data/SOURCE.md`). Dos experimentos principales
(E1, E2) y cinco controles sintéticos.

## 2. Hipótesis

- **H₀ (E1):** d_n y d_{p_n} (n-ésimo dígito y dígito en la posición del
  n-ésimo número primo) son independientes.
- **H₁ (E1):** existe dependencia detectable por información mutua o χ².
- **H₀ (E2):** la longitud máxima de racha de un dígito fijo (0 o 9) en
  los 10⁹ decimales es consistente con el comportamiento esperado bajo
  dígitos uniformes i.i.d. (cota de unión).
- **H₁ (E2):** la racha máxima excede sustancialmente esa cota, sugiriendo
  una estructura de peor caso incompatible con independencia (motivado por
  la pregunta de si una cota de medida de irracionalidad constriñe
  rachas de dígitos — ver discusión en el manuscrito).

## 3. Construcción de índices (E1)

Para evitar que la posición fuente n y la posición objetivo p_n se
solapen, se restringe n a la mitad superior del rango de primos
disponibles:

- `total_primes = π(10⁹) = 50.847.534`
- `half = total_primes // 2 = 25.423.767`
- rango de prueba: `n ∈ (half, total_primes] = (25.423.767, 50.847.534]`
  → 25.423.767 valores de n
- disjunción verificada: para todo n en ese rango, `p_n > total_primes`
  (el dígito objetivo cae siempre fuera del rango de n usado como fuente)

## 4. Partición discovery/validation

- `disc_size = upper_count // 2 = 12.711.883`
- `val_size = upper_count - disc_size = 12.711.884`
- Discovery es exploratorio; la decisión de rechazo se basa exclusivamente
  en validation (mismo principio adoptado formalmente en v2.0 §4).

## 5. Estadísticos (E1)

- **Primario:** χ² de independencia de Pearson sobre validation, tabla
  10×10, df=81.
- **Complementario:** información mutua corregida por sesgo de
  Miller–Madow, reportada en discovery y validation por separado.
- **Exploratorio adicional:** mejora de entropía cruzada (modelo
  condicional P(Y|X) entrenado en discovery, evaluado en validation, frente
  al modelo marginal) — no decide rechazo, solo contextualiza.

## 6. Estadístico y umbral (E2)

- **R_max:** longitud de la racha más larga de 0s o de 9s en los 10⁹
  dígitos completos (no se particiona en disc/val: es un estadístico de
  orden sobre toda la secuencia).
- **Umbral de anomalía preregistrado:** R_max ≥ 11 (motivado por la cota
  de unión `P(R_max ≥ r) ≤ 2·(N−r+1)·10⁻ʳ`, que predice un máximo esperado
  en el entorno de r=9–10 para N=10⁹; r=11 se fija como umbral de
  "worst-case" que excede claramente la expectativa típica).

## 7. Controles (ver `data/SOURCE.md` para construcción exacta)

| Control | Propósito |
|---|---|
| ChaCha20 | Control negativo: generador criptográfico, debe dar MI≈0 y χ² no significativo |
| Champernowne | Control positivo estructural: normal pero *no* independiente bajo este test — debe mostrar dependencia detectable |
| Thue-Morse | Control negativo de secuencia automática: complejidad de subpalabra acotada, incompatible con normalidad |
| Thue-Morse-al-cuadrado | Control negativo (teorema de Drmota–Mauduit–Rivat: normal en base 2) |
| Control positivo (inyección diagonal) | Calibración: `d_{p_n}=d_n` inyectado con fracción f, para verificar que el pipeline detecta dependencia conocida cuando existe |

## 8. Qué se considera evidencia

Un resultado se reporta como señal solo si el estadístico primario de
validation (χ² para E1, R_max≥11 para E2) cruza su umbral; un hallazgo en
discovery sin confirmación en validation se reporta como exploratorio, no
como evidencia.

## 9. Resultados

Ver `reports/` y `results/v1/results_FINAL_ALL.json` para el resultado
completo, incluida la adenda de auditoría (corrección del bug de
autosolape del control positivo, documentado en `src/v1/step5_audit_A.py`
y `results/v1/results_audit_A.json`).
