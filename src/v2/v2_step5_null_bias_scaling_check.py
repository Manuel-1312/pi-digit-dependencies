import numpy as np, time, json
from scipy.stats import chi2 as chi2dist

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

K = 10
df_729 = 729

def ipf_no_3way(obs_counts, max_iter=500, tol=1e-10):
    N = obs_counts.sum()
    mXY = obs_counts.sum(axis=2); mXZ = obs_counts.sum(axis=1); mYZ = obs_counts.sum(axis=0)
    fit = np.full((K, K, K), N / (K**3), dtype=np.float64)
    for it in range(max_iter):
        prev = fit.copy()
        fit = fit * np.where(fit.sum(axis=2, keepdims=True) > 0, mXY[:, :, None] / fit.sum(axis=2, keepdims=True), 0.0)
        fit = fit * np.where(fit.sum(axis=1, keepdims=True) > 0, mXZ[:, None, :] / fit.sum(axis=1, keepdims=True), 0.0)
        fit = fit * np.where(fit.sum(axis=0, keepdims=True) > 0, mYZ[None, :, :] / fit.sum(axis=0, keepdims=True), 0.0)
        if np.abs(fit - prev).max() < tol:
            break
    return fit

def g2_stat(obs, fit):
    mask = obs > 0
    return float(2 * np.sum(obs[mask] * np.log(obs[mask] / fit[mask])))

def make_table(X, Y, Z):
    idx = (X.astype(np.int64) * K + Y.astype(np.int64)) * K + Z.astype(np.int64)
    return np.bincount(idx, minlength=K**3).reshape(K, K, K).astype(np.float64)

rng = np.random.default_rng(777)
results = {}
for N in [20000, 50000, 100000, 300000]:
    n_trials = 200 if N <= 100000 else 100
    g2s = []
    for _ in range(n_trials):
        X = rng.integers(0, 10, N); Y = rng.integers(0, 10, N); Z = rng.integers(0, 10, N)
        obs = make_table(X, Y, Z)
        fit = ipf_no_3way(obs)
        g2s.append(g2_stat(obs, fit))
    g2s = np.array(g2s)
    mean_g2 = g2s.mean(); se = g2s.std(ddof=1) / np.sqrt(n_trials)
    rate01 = float((g2s > chi2dist.ppf(0.99, df_729)).mean())
    log(f"N={N} (mean_cell_count={N/1000:.1f}, trials={n_trials}): mean(G2)={mean_g2:.2f} +/- {se:.2f} "
        f"(expected {df_729}), bias={mean_g2-df_729:.2f}, Type-I@0.01={rate01:.4f}")
    results[N] = {'mean_g2': float(mean_g2), 'se': float(se), 'bias': float(mean_g2 - df_729),
                  'type1_at_0.01': rate01, 'n_trials': n_trials, 'mean_cell_count': N/1000}

with open('v2_null_bias_scaling.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved v2_null_bias_scaling.json")
print("BIAS_SCALING_OK", flush=True)
