import numpy as np, time, json, math
from scipy.stats import chi2 as chi2dist

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

digits = np.load('pi_digits.npy')
primes = np.load('primes.npy')
N = len(digits)
total_primes = len(primes)
log(f"loaded digits N={N}, primes={total_primes}")

K = 10
results = {}

def joint_counts(X, Y, Kk=10):
    idx = X.astype(np.int64) * Kk + Y.astype(np.int64)
    return np.bincount(idx, minlength=Kk * Kk).reshape(Kk, Kk).astype(np.float64)

def mutual_info_bits(counts):
    Ntot = counts.sum()
    pxy = counts / Ntot
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = pxy / (px * py)
        terms = np.where(pxy > 0, pxy * np.log2(ratio), 0.0)
    I_raw = terms.sum()
    Kd, Ld = counts.shape
    bias = (Kd - 1) * (Ld - 1) / (2 * Ntot * math.log(2))
    return I_raw, I_raw - bias, bias, Ntot

def chi2_indep(counts, df=81):
    row = counts.sum(axis=1, keepdims=True)
    col = counts.sum(axis=0, keepdims=True)
    expected = row * col / counts.sum()
    with np.errstate(divide='ignore', invalid='ignore'):
        terms = np.where(expected > 0, (counts - expected) ** 2 / expected, 0.0)
    stat = terms.sum()
    p = chi2dist.sf(stat, df)
    return float(stat), df, float(p)

def run_bivariate(name, n_disc, n_val, T_func):
    """T_func(n_arr) -> T(n) values (1-indexed target positions)."""
    X_disc = digits[n_disc - 1]
    Y_disc = digits[T_func(n_disc) - 1]
    X_val = digits[n_val - 1]
    Y_val = digits[T_func(n_val) - 1]

    counts_disc = joint_counts(X_disc, Y_disc)
    I_raw_d, I_corr_d, bias_d, n_d = mutual_info_bits(counts_disc)
    counts_val = joint_counts(X_val, Y_val)
    I_raw_v, I_corr_v, bias_v, n_v = mutual_info_bits(counts_val)
    stat, df, p = chi2_indep(counts_val, df=81)

    log(f"[{name}] disc: n={n_d}, I_corr={I_corr_d:.8f} bits | val: n={n_v}, I_corr={I_corr_v:.8f} bits | "
        f"chi2={stat:.4f} df={df} p={p:.6g}")

    return {
        'n_disc': int(n_d), 'n_val': int(n_v),
        'I_raw_disc_bits': float(I_raw_d), 'I_corrected_disc_bits': float(I_corr_d), 'bias_disc_bits': float(bias_d),
        'I_raw_val_bits': float(I_raw_v), 'I_corrected_val_bits': float(I_corr_v), 'bias_val_bits': float(bias_v),
        'chi2_stat': stat, 'df': df, 'p_value': p,
        'joint_counts_validation': counts_val.tolist(),
        'joint_counts_discovery': counts_disc.tolist(),
    }

# =========================================================
# T1: n^2.  A=177, B=31622, candidates=31445, disc=15722, val=15723
# =========================================================
A1, B1 = 177, 31622
n_range1 = np.arange(A1 + 1, B1 + 1)
disc1, val1 = 15722, 15723
assert len(n_range1) == disc1 + val1 == 31445
n_disc1 = n_range1[:disc1]
n_val1 = n_range1[disc1:]
results['T1'] = run_bivariate('T1 (n^2)', n_disc1, n_val1, lambda n: n * n)

# =========================================================
# T2: n^3.  A=10, B=1000, candidates=990, disc=495, val=495
# =========================================================
A2, B2 = 10, 1000
n_range2 = np.arange(A2 + 1, B2 + 1)
disc2, val2 = 495, 495
assert len(n_range2) == disc2 + val2 == 990
n_disc2 = n_range2[:disc2]
n_val2 = n_range2[disc2:]
results['T2'] = run_bivariate('T2 (n^3)', n_disc2, n_val2, lambda n: n ** 3)

# T2 permutation test on REAL validation data (pre-registered: 20000 perms, seed 20261207)
X2v = digits[n_val2 - 1]
Y2v = digits[(n_val2 ** 3) - 1]
def chi2_stat_raw(X, Y, Kk=10):
    idx = X.astype(np.int64) * Kk + Y.astype(np.int64)
    counts = np.bincount(idx, minlength=Kk * Kk).reshape(Kk, Kk).astype(np.float64)
    row = counts.sum(axis=1, keepdims=True); col = counts.sum(axis=0, keepdims=True)
    expected = row * col / counts.sum()
    with np.errstate(divide='ignore', invalid='ignore'):
        terms = np.where(expected > 0, (counts - expected) ** 2 / expected, 0.0)
    return terms.sum()

rng_t2 = np.random.default_rng(20261207)
obs_stat_T2 = chi2_stat_raw(X2v, Y2v)
N_PERM = 20000
perm_stats = np.empty(N_PERM)
for p in range(N_PERM):
    Yp = rng_t2.permutation(Y2v)
    perm_stats[p] = chi2_stat_raw(X2v, Yp)
p_perm_T2 = (np.sum(perm_stats >= obs_stat_T2) + 1) / (N_PERM + 1)
log(f"[T2] PERMUTATION TEST on real validation data: obs_chi2={obs_stat_T2:.4f}, "
    f"p_permutation={p_perm_T2:.6g} (N_perm={N_PERM}, seed=20261207)")
results['T2']['permutation_test'] = {
    'obs_chi2': float(obs_stat_T2), 'N_perm': N_PERM, 'seed': 20261207,
    'p_value_permutation': float(p_perm_T2),
    'note': 'primary statistic for T2 per preregistration (asymptotic chi2 p_value in main dict is informational only)',
}

# =========================================================
# T3: 2n.  A=250000000, B=500000000, candidates=250000000, disc=val=125000000
# =========================================================
A3, B3 = 250_000_000, 500_000_000
n_range3 = np.arange(A3 + 1, B3 + 1)
disc3 = val3 = 125_000_000
assert len(n_range3) == disc3 + val3 == 250_000_000
n_disc3 = n_range3[:disc3]
n_val3 = n_range3[disc3:]
results['T3'] = run_bivariate('T3 (2n)', n_disc3, n_val3, lambda n: 2 * n)

# =========================================================
# T4: p_n.  IDENTICAL to v1.0 construction -- computational reproduction only
# A=25423767, B=50847534, candidates=25423767, disc=12711883, val=12711884
# =========================================================
A4, B4 = total_primes // 2, total_primes
n_range4 = np.arange(A4 + 1, B4 + 1)
disc4, val4 = 12_711_883, 12_711_884
assert len(n_range4) == disc4 + val4 == 25_423_767
n_disc4 = n_range4[:disc4]
n_val4 = n_range4[disc4:]
results['T4'] = run_bivariate('T4 (p_n, reproduction of v1.0)', n_disc4, n_val4,
                               lambda n: primes[n - 1].astype(np.int64))
results['T4']['note'] = 'computational reproduction of v1.0 E1 (not part of Holm confirmatory family)'

# cross-check against v1.0 results_pi.json
with open('results_pi.json') as f:
    v1 = json.load(f)
v1_e1 = v1['E1']
match = (
    abs(v1_e1['I_corrected_val_bits'] - results['T4']['I_corrected_val_bits']) < 1e-9 and
    abs(v1_e1['chi2_stat'] - results['T4']['chi2_stat']) < 1e-6 and
    v1_e1['n_val'] == results['T4']['n_val']
)
log(f"[T4] reproduction match vs v1.0 results_pi.json E1: {match}")
results['T4']['matches_v1_exactly'] = bool(match)

# =========================================================
# T5: p_{p_n}.  A=19624, B=3048955, candidates=3029331, disc=1514665, val=1514666
# =========================================================
A5, B5 = 19624, 3_048_955
n_range5 = np.arange(A5 + 1, B5 + 1)
disc5, val5 = 1_514_665, 1_514_666
assert len(n_range5) == disc5 + val5 == 3_029_331
n_disc5 = n_range5[:disc5]
n_val5 = n_range5[disc5:]

def T5_func(n_arr):
    pn = primes[n_arr - 1]
    return primes[pn - 1].astype(np.int64)

results['T5'] = run_bivariate('T5 (p_p_n)', n_disc5, n_val5, T5_func)

with open('v2_step08_09_bivariate_results.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved v2_step08_09_bivariate_results.json (T1-T5)")
print("STEP08_09_BIVARIATE_OK", flush=True)
