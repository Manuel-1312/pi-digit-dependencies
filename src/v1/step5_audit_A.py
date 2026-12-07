import numpy as np, time, math, json

t0 = time.time()
primes = np.load('primes.npy')
chacha_digits = np.load('chacha_digits.npy')
total_primes = len(primes)

def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

# ---- Diagnose: how many n in the E1 upper-half test range are themselves prime? ----
half = total_primes // 2
n_start = half + 1
n_end = total_primes
n_test_range = np.arange(n_start, n_end + 1)

is_prime_lookup = np.zeros(total_primes + 1, dtype=bool)  # is_prime_lookup[v]=True if v (<=total_primes) is prime... need actual primality
# Build a boolean sieve up to n_end (<=50,847,534) to check which n in range are themselves prime numbers
limit = n_end
sieve = np.ones(limit + 1, dtype=bool)
sieve[0:2] = False
for i in range(2, int(limit**0.5) + 1):
    if sieve[i]:
        sieve[i*i::i] = False
n_is_prime = sieve[n_test_range]
frac_prime = n_is_prime.mean()
log(f"Fraction of n in E1 upper-half test range that are themselves prime numbers: {frac_prime:.6f}")
log(f"1/ln(n) heuristic at n~{n_test_range.mean():.3e}: {1/math.log(n_test_range.mean()):.6f}")

# ---- Theoretical mixture-model prediction for observed positive-control MI ----
q = 1 - frac_prime  # fraction where X=Y holds cleanly
p_diag = q/10 + (1-q)/100
p_offdiag = (1-q)/100
H_X = math.log2(10)
H_XY = -10*p_diag*math.log2(p_diag) - 90*p_offdiag*math.log2(p_offdiag)
MI_predicted = 2*H_X - H_XY
log(f"q (fraction with clean X=Y) = {q:.6f}")
log(f"PREDICTED mixture-model MI = {MI_predicted:.6f} bits  (observed was 2.86845 bits)")

# ---- Rebuild positive control WITHOUT self-overlap: inject only for n restricted to the SAME
#      upper-half range used in the E1 test, where source positions (n, all < 51M) and target
#      positions (p_n, all > 480M) are index-disjoint by construction ----
positive_clean = chacha_digits.copy()
p_n_test = primes[n_test_range - 1]      # target positions, all > 480M, disjoint from n_test_range (<51M)
assert p_n_test.min() > n_test_range.max(), "target/source ranges unexpectedly overlap"
positive_clean[p_n_test - 1] = positive_clean[n_test_range - 1]
log("Rebuilt CLEAN positive control: injected d_{p_n}=d_n only for n in the exact upper-half test range (source/target index-disjoint by construction, matching the real E1 pair-building logic)")

def joint_counts(X, Y):
    idx = X.astype(np.int64) * 10 + Y.astype(np.int64)
    return np.bincount(idx, minlength=100).reshape(10, 10).astype(np.float64)

def mutual_info_bits(counts):
    Ntot = counts.sum()
    pxy = counts / Ntot
    px = pxy.sum(axis=1, keepdims=True); py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = pxy / (px * py)
        terms = np.where(pxy > 0, pxy * np.log2(ratio), 0.0)
    I_raw = terms.sum()
    bias = 81 / (2 * Ntot * math.log(2))
    return I_raw, I_raw - bias, Ntot

X_clean = positive_clean[n_test_range - 1]
Y_clean = positive_clean[p_n_test - 1]
counts_clean = joint_counts(X_clean, Y_clean)
I_raw, I_corr, Ntot = mutual_info_bits(counts_clean)
log(f"CLEAN positive control E1: I_raw={I_raw:.6f} bits, I_corrected={I_corr:.6f} bits over N={int(Ntot)} pairs")
log(f"Theoretical maximum log2(10) = {math.log2(10):.6f} bits")

result = {
    'A_diagnosis': {
        'fraction_n_prime_in_test_range': float(frac_prime),
        'predicted_MI_mixture_model_bits': float(MI_predicted),
        'originally_observed_MI_bits': 2.86844597,
        'clean_rebuilt_positive_control_MI_bits': float(I_corr),
        'theoretical_max_log2_10': float(math.log2(10)),
    }
}
with open('results_audit_A.json', 'w') as f:
    json.dump(result, f, indent=2)
log("saved results_audit_A.json")
print("STEP5 OK", flush=True)
