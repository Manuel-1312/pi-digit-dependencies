import numpy as np
import time, json, math
from scipy.stats import chi2 as chi2dist

t0 = time.time()
digits = np.load('pi_digits.npy')
primes = np.load('primes.npy')  # primes[i-1] = i-th prime, 1-indexed
N = len(digits)
total_primes = len(primes)
print(f"[{time.time()-t0:.1f}s] loaded digits N={N}, primes={total_primes}", flush=True)

results = {}

# =========================================================
# E1: dependence between d_n and d_{p_n}, upper half of n-range
# =========================================================
half = total_primes // 2
n_start = half + 1          # 1-indexed
n_end = total_primes
upper_count = n_end - n_start + 1
assert upper_count == 25423767, upper_count

disc_size = upper_count // 2
val_size = upper_count - disc_size
assert disc_size == 12711883 and val_size == 12711884, (disc_size, val_size)

n_disc = np.arange(n_start, n_start + disc_size)          # 1-indexed n values
n_val  = np.arange(n_start + disc_size, n_end + 1)

def build_pairs(n_arr):
    # n_arr: 1-indexed n values. X = d_n, Y = d_{p_n}
    X = digits[n_arr - 1]
    p_n = primes[n_arr - 1]          # p_n values (1-indexed prime positions)
    assert p_n.max() <= N
    Y = digits[p_n - 1]
    return X, Y

X_disc, Y_disc = build_pairs(n_disc)
X_val, Y_val = build_pairs(n_val)
print(f"[{time.time()-t0:.1f}s] pairs built: disc={len(X_disc)}, val={len(X_val)}", flush=True)
print(f"  disc n range: [{n_disc[0]}, {n_disc[-1]}], p_n range: [{primes[n_disc[0]-1]}, {primes[n_disc[-1]-1]}]")
print(f"  val  n range: [{n_val[0]}, {n_val[-1]}], p_n range: [{primes[n_val[0]-1]}, {primes[n_val[-1]-1]}]")
# sanity: predictor index range must be disjoint from target index range
assert n_val[-1] < primes[n_disc[0]-1], "overlap risk disc"
assert n_disc[-1] < primes[n_disc[0]-1]

def joint_counts(X, Y):
    idx = X.astype(np.int64) * 10 + Y.astype(np.int64)
    counts = np.bincount(idx, minlength=100).reshape(10, 10).astype(np.float64)
    return counts

def mutual_info_bits(counts):
    N = counts.sum()
    pxy = counts / N
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = pxy / (px * py)
        terms = np.where(pxy > 0, pxy * np.log2(ratio), 0.0)
    I_raw = terms.sum()
    K, L = counts.shape
    bias = (K - 1) * (L - 1) / (2 * N * math.log(2))
    return I_raw, I_raw - bias, bias, N

counts_disc = joint_counts(X_disc, Y_disc)
I_raw_disc, I_corr_disc, bias_disc, n_disc_total = mutual_info_bits(counts_disc)
print(f"[{time.time()-t0:.1f}s] DISCOVERY mutual info: raw={I_raw_disc:.8f} bits, bias={bias_disc:.8f}, corrected={I_corr_disc:.8f} bits", flush=True)

counts_val = joint_counts(X_val, Y_val)
I_raw_val, I_corr_val, bias_val, n_val_total = mutual_info_bits(counts_val)
print(f"[{time.time()-t0:.1f}s] VALIDATION mutual info: raw={I_raw_val:.8f} bits, bias={bias_val:.8f}, corrected={I_corr_val:.8f} bits", flush=True)

# chi-square independence test on VALIDATION set (pre-registered)
row_sums = counts_val.sum(axis=1, keepdims=True)
col_sums = counts_val.sum(axis=0, keepdims=True)
expected = row_sums * col_sums / counts_val.sum()
chi2_stat = ((counts_val - expected) ** 2 / expected).sum()
df = 81
p_value = chi2dist.sf(chi2_stat, df)
print(f"[{time.time()-t0:.1f}s] VALIDATION chi2 = {chi2_stat:.4f}, df={df}, p-value={p_value:.6g}", flush=True)

# cross-entropy: model trained on DISCOVERY, evaluated on VALIDATION
laplace = 1.0
cond_table = (counts_disc + laplace) / (counts_disc.sum(axis=1, keepdims=True) + 10 * laplace)  # P(Y|X) from discovery
marg_Y_disc = (counts_disc.sum(axis=0) + laplace) / (counts_disc.sum() + 10 * laplace)  # P(Y) marginal from discovery

# cross entropy of validation Y given conditional model vs given marginal model
cond_probs = cond_table[X_val, Y_val]
marg_probs = marg_Y_disc[Y_val]
H_cond = -np.mean(np.log2(cond_probs))
H_marg = -np.mean(np.log2(marg_probs))
improvement_bits = H_marg - H_cond
print(f"[{time.time()-t0:.1f}s] cross-entropy marginal model = {H_marg:.6f} bits/symbol", flush=True)
print(f"[{time.time()-t0:.1f}s] cross-entropy conditional model = {H_cond:.6f} bits/symbol", flush=True)
print(f"[{time.time()-t0:.1f}s] predictive improvement = {improvement_bits:.6f} bits/symbol (positive = conditional model better)", flush=True)

results['E1'] = {
    'n_disc': int(n_disc_total), 'n_val': int(n_val_total),
    'I_raw_disc_bits': float(I_raw_disc), 'I_corrected_disc_bits': float(I_corr_disc), 'bias_disc_bits': float(bias_disc),
    'I_raw_val_bits': float(I_raw_val), 'I_corrected_val_bits': float(I_corr_val), 'bias_val_bits': float(bias_val),
    'chi2_stat': float(chi2_stat), 'df': df, 'p_value': float(p_value),
    'cross_entropy_marginal_bits': float(H_marg), 'cross_entropy_conditional_bits': float(H_cond),
    'predictive_improvement_bits': float(improvement_bits),
    'conditional_table_P(Y|X)_discovery': cond_table.tolist(),
    'joint_counts_validation': counts_val.tolist(),
}

# =========================================================
# E2: extreme runs of 0s and 9s across all N digits
# =========================================================
def runs_of_value(arr, value):
    mask = (arr == value)
    padded = np.concatenate(([False], mask, [False]))
    d = np.diff(padded.astype(np.int8))
    starts = np.flatnonzero(d == 1)       # 0-indexed position in `arr`
    ends = np.flatnonzero(d == -1)
    lengths = ends - starts
    return starts, lengths

starts0, len0 = runs_of_value(digits, 0)
starts9, len9 = runs_of_value(digits, 9)
print(f"[{time.time()-t0:.1f}s] runs of 0 computed: {len(len0)} runs, max={len0.max()}", flush=True)
print(f"[{time.time()-t0:.1f}s] runs of 9 computed: {len(len9)} runs, max={len9.max()}", flush=True)

max0_idx = np.argmax(len0)
max9_idx = np.argmax(len9)
pos0 = starts0[max0_idx] + 1   # 1-indexed decimal position
pos9 = starts9[max9_idx] + 1
R_max = max(len0.max(), len9.max())
which = '0' if len0.max() >= len9.max() else '9'

print(f"[{time.time()-t0:.1f}s] longest run of 0s: length={len0.max()} starting at decimal position {pos0}", flush=True)
print(f"[{time.time()-t0:.1f}s] longest run of 9s: length={len9.max()} starting at decimal position {pos9}", flush=True)
print(f"[{time.time()-t0:.1f}s] R_max overall = {R_max} (digit '{which}')", flush=True)

# distribution of run lengths >= 5 for context
from collections import Counter
c0 = Counter(len0.tolist())
c9 = Counter(len9.tolist())
dist = {}
for L in range(5, max(len0.max(), len9.max()) + 1):
    dist[L] = {'zeros': int(c0.get(L, 0)), 'nines': int(c9.get(L, 0))}

# union bound predicted P(R_max >= r) for comparison, r=10..15
union_bound = {}
for r in range(8, 16):
    p = min(1.0, 2 * (N - r + 1) * (10.0 ** (-r)))
    union_bound[r] = p

results['E2'] = {
    'N': N,
    'num_runs_of_0': int(len(len0)), 'max_run_of_0': int(len0.max()), 'pos_max_run_of_0': int(pos0),
    'num_runs_of_9': int(len(len9)), 'max_run_of_9': int(len9.max()), 'pos_max_run_of_9': int(pos9),
    'R_max': int(R_max), 'R_max_digit': which,
    'run_length_distribution_ge5': dist,
    'union_bound_prediction': union_bound,
    'preregistered_anomaly_threshold': 11,
    'exceeds_threshold': bool(R_max >= 11),
}

with open('results_pi.json', 'w') as f:
    json.dump(results, f, indent=2)
print(f"[{time.time()-t0:.1f}s] results saved to results_pi.json", flush=True)
print("STEP2 OK", flush=True)
