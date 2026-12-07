# Fuente de datos

Este repositorio **no** incluye el archivo de dígitos (sería ~1 GB por
archivo y hay varios: π, ChaCha20, Champernowne, Thue-Morse, Thue-Morse al
cuadrado, control positivo). En su lugar, documenta la fuente exacta y los
hashes para que cualquiera pueda regenerarlos de forma determinista.

## π (10⁹ decimales)

- **Fuente:** https://stuff.mit.edu/afs/sipb/contrib/pi/
- **Archivo:** `pi-billion.txt` (texto, `"3."` seguido de 1.000.000.000
  dígitos decimales, sin salto de línea final)
- **Tamaño:** 1.000.000.002 bytes
- **MD5:** `3901670f41a84174103bd6a8f07651c0`
- **SHA-256:** `f5b642520190fea7f15589a6dc2d364aa7dac4c70f8b02685ed75d3c4b64e03e`

Verificar tras descargar:

```bash
sha256sum pi-billion.txt
# debe coincidir con el hash de arriba
```

`src/v1/step1_sieve_and_load.py` convierte este archivo de texto en
`pi_digits.npy` (array NumPy `uint8`, `pi_digits[k-1] = k`-ésimo decimal,
1-indexado) y genera `primes.npy` (criba de primos hasta 10⁹, 50.847.534
primos exactos).

## Controles sintéticos (v1.0)

Generados programáticamente, no descargados:

- **ChaCha20:** `src/v1/step3_controls.py` — semilla etiqueta
  `"pi-experiment-control-v1"`, clave/nonce derivados por SHA-256,
  muestreo por rechazo (descarta bytes ≥250) para dígitos decimales sin
  sesgo.
- **Champernowne:** `src/v1/step4_champernowne_thue_morse.py` —
  construcción vectorizada por bloques de longitud de dígito.
- **Thue-Morse / Thue-Morse-al-cuadrado:** mismo script, popcount
  vectorizado (SWAR) de `n` y de `n²`.
- **Control positivo:** `src/v1/step3_controls.py` (versión inicial, con
  el bug de autosolape documentado) y `src/v1/step5_audit_A.py` (versión
  corregida, restringida al rango disjunto de validación).

Todos son reproducibles exactamente con las semillas fijadas en cada
script.
