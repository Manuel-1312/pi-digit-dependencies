import numpy as np
import time, sys

t0 = time.time()

# --- Load pi digits ---
with open('pi-billion.txt', 'rb') as f:
    raw = f.read()
assert raw[:2] == b'3.'
digits = np.frombuffer(raw[2:], dtype=np.uint8) - ord('0')
assert digits.min() >= 0 and digits.max() <= 9
N = len(digits)
print(f"[{time.time()-t0:.1f}s] digits loaded: N={N}", flush=True)
np.save('pi_digits.npy', digits)
print(f"[{time.time()-t0:.1f}s] digits saved to pi_digits.npy", flush=True)

# --- Sieve of Eratosthenes up to N (1e9) ---
limit = N
is_prime = np.ones(limit + 1, dtype=bool)
is_prime[0:2] = False
sqrt_limit = int(limit**0.5) + 1
for i in range(2, sqrt_limit):
    if is_prime[i]:
        is_prime[i*i::i] = False
print(f"[{time.time()-t0:.1f}s] sieve done", flush=True)

primes = np.flatnonzero(is_prime).astype(np.int64)
del is_prime
print(f"[{time.time()-t0:.1f}s] prime count = {len(primes)}", flush=True)
print(f"expected (confirmed via search): 50847534", flush=True)
assert len(primes) == 50847534, f"MISMATCH: got {len(primes)}"
np.save('primes.npy', primes)
print(f"[{time.time()-t0:.1f}s] primes saved to primes.npy. Largest prime: {primes[-1]}", flush=True)
print("STEP1 OK", flush=True)
