import numpy as np, time, math, json
from scipy.stats import chi2 as chi2dist

t0 = time.time()
primes = np.load('primes.npy')
chacha_digits = np.load('chacha_digits.npy')
total_primes = len(primes)

def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

half = total_primes // 2
n_start = half + 1
n_end = total_primes
n_test_range = np.arange(n_start, n_end + 1)
p_n_test = primes[n_test_range - 1]
assert p_n_test.min() > n_test_range.max()
M = len(n_test_range)

disc_size = M // 2
n_disc_idx = np.arange(0, disc_size)
n_val_idx = np.arange(disc_size, M)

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
    return I_raw - bias

rng = np.random.default_rng(20261207)  # documented seed for reproducibility
fractions = [0.0, 0.0001, 0.001, 0.01, 0.05, 0.1, 0.5, 1.0]
results = []
for f in fractions:
    arr = chacha_digits.copy()
    n_mod_count = int(round(f * M))
    if n_mod_count > 0:
        chosen = rng.choice(M, size=n_mod_count, replace=False)   # indices into n_test_range to inject
        src = n_test_range[chosen]
        tgt = p_n_test[chosen]
        arr[tgt - 1] = arr[src - 1]
    X = arr[n_test_range - 1]
    Y = arr[p_n_test - 1]
    X_disc, Y_disc = X[n_disc_idx], Y[n_disc_idx]
    X_val, Y_val = X[n_val_idx], Y[n_val_idx]
    counts_disc = joint_counts(X_disc, Y_disc)
    I_disc = mutual_info_bits(counts_disc)
    counts_val = joint_counts(X_val, Y_val)
    I_val = mutual_info_bits(counts_val)
    row_sums = counts_val.sum(axis=1, keepdims=True); col_sums = counts_val.sum(axis=0, keepdims=True)
    expected = row_sums * col_sums / counts_val.sum()
    chi2_stat = ((counts_val - expected) ** 2 / expected).sum()
    p_value = chi2dist.sf(chi2_stat, 81)
    detected = p_value < 0.01
    log(f"f={f:<8} n_injected={n_mod_count:<10} I_disc={I_disc:.8f} I_val={I_val:.8f} chi2={chi2_stat:.3f} p={p_value:.4g} detected(p<0.01)={detected}")
    results.append({'fraction_injected': f, 'n_injected_pairs': n_mod_count,
                     'I_corrected_disc_bits': float(I_disc), 'I_corrected_val_bits': float(I_val),
                     'chi2_stat': float(chi2_stat), 'p_value': float(p_value), 'detected_single_run': bool(detected)})

with open('results_graduated_controls.json', 'w') as f_out:
    json.dump({'seed': 20261207, 'note': 'single realization per fraction level, not a repeated-trial power curve', 'results': results}, f_out, indent=2)
log("saved results_graduated_controls.json")
print("STEP6 OK", flush=True)
