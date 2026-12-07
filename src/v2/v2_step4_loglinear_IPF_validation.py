import numpy as np, math, json, time
from scipy.stats import chi2 as chi2dist

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

K = 10
results = {}

def ipf_no_3way(obs_counts, max_iter=500, tol=1e-10):
    """Fit the homogeneous-association model [XY][XZ][YZ] (no 3-way term)
    via iterative proportional fitting to a KxKxK contingency table.
    Returns fitted counts (same total N as obs_counts)."""
    N = obs_counts.sum()
    mXY = obs_counts.sum(axis=2)
    mXZ = obs_counts.sum(axis=1)
    mYZ = obs_counts.sum(axis=0)
    fit = np.full((K, K, K), N / (K**3), dtype=np.float64)
    for it in range(max_iter):
        prev = fit.copy()
        cur_XY = fit.sum(axis=2, keepdims=True)
        fit = fit * np.where(cur_XY > 0, mXY[:, :, None] / cur_XY, 0.0)
        cur_XZ = fit.sum(axis=1, keepdims=True)
        fit = fit * np.where(cur_XZ > 0, mXZ[:, None, :] / cur_XZ, 0.0)
        cur_YZ = fit.sum(axis=0, keepdims=True)
        fit = fit * np.where(cur_YZ > 0, mYZ[None, :, :] / cur_YZ, 0.0)
        delta = np.abs(fit - prev).max()
        if delta < tol:
            break
    return fit, it + 1

def g2_stat(obs_counts, fit_counts):
    mask = obs_counts > 0
    return float(2 * np.sum(obs_counts[mask] * np.log(obs_counts[mask] / fit_counts[mask])))

def make_table(X, Y, Z, K=10):
    idx = (X.astype(np.int64) * K + Y.astype(np.int64)) * K + Z.astype(np.int64)
    return np.bincount(idx, minlength=K**3).reshape(K, K, K).astype(np.float64)

# =========================================================
# A) NULL calibration: X,Y,Z all iid uniform (no 3-way interaction at all)
#    Check G2 ~ chi2(729) and empirical Type-I error at alpha levels.
# =========================================================
rng = np.random.default_rng(20261207)
N_SMALL = 20000
N_TRIALS_NULL = 300
g2_null = []
iters_list = []
for trial in range(N_TRIALS_NULL):
    X = rng.integers(0, 10, N_SMALL)
    Y = rng.integers(0, 10, N_SMALL)
    Z = rng.integers(0, 10, N_SMALL)
    obs = make_table(X, Y, Z)
    fit, niter = ipf_no_3way(obs)
    g2 = g2_stat(obs, fit)
    g2_null.append(g2)
    iters_list.append(niter)
g2_null = np.array(g2_null)
df_729 = 729
mean_g2 = g2_null.mean()
var_g2 = g2_null.var()
log(f"NULL calibration (N={N_SMALL}, trials={N_TRIALS_NULL}): mean(G2)={mean_g2:.2f} (expected df=729), "
    f"var(G2)={var_g2:.2f} (expected 2*df=1458), max IPF iters={max(iters_list)}")
alpha_levels = [0.01, 0.01/6, 0.01/5]
type1 = {}
for a in alpha_levels:
    crit = chi2dist.ppf(1 - a, df_729)
    rate = float((g2_null > crit).mean())
    type1[f'alpha_{a:.6f}'] = {'critical_value': crit, 'empirical_rejection_rate': rate}
    log(f"  alpha={a:.6f}: critical={crit:.2f}, empirical Type-I rate={rate:.4f}")
results['null_calibration'] = {
    'N': N_SMALL, 'n_trials': N_TRIALS_NULL, 'mean_G2': mean_g2, 'expected_mean_df': df_729,
    'var_G2': var_g2, 'expected_var_2df': 2*df_729, 'type1_rates': type1,
}

# =========================================================
# B) POWER / noncentrality check: inject Z=(X+Y)%10 w.p. f, else uniform.
#    Compare empirical mean(G2) to analytic prediction df + 9*N*f^2.
# =========================================================
N_POWER = 200000
N_TRIALS_POWER = 150
f_values = [0.002, 0.005, 0.01, 0.02]
power_check = {}
for f in f_values:
    g2s = []
    for trial in range(N_TRIALS_POWER):
        X = rng.integers(0, 10, N_POWER)
        Y = rng.integers(0, 10, N_POWER)
        hit = rng.random(N_POWER) < f
        Z = np.where(hit, (X + Y) % 10, rng.integers(0, 10, N_POWER))
        obs = make_table(X, Y, Z)
        fit, _ = ipf_no_3way(obs)
        g2s.append(g2_stat(obs, fit))
    g2s = np.array(g2s)
    mean_obs = g2s.mean()
    lam_analytic = 9 * N_POWER * f * f
    mean_analytic = df_729 + lam_analytic
    power_check[f] = {
        'N': N_POWER, 'mean_G2_empirical': float(mean_obs),
        'mean_G2_analytic_df_plus_9Nf2': float(mean_analytic),
        'lambda_analytic': float(lam_analytic),
        'lambda_empirical_estimate': float(mean_obs - df_729),
        'ratio_empirical_to_analytic_lambda': float((mean_obs - df_729) / lam_analytic) if lam_analytic > 0 else None,
    }
    log(f"f={f}: mean(G2) empirical={mean_obs:.2f}, analytic df+9Nf^2={mean_analytic:.2f}, "
        f"lambda_emp={mean_obs-df_729:.2f} vs lambda_analytic={lam_analytic:.2f} "
        f"(ratio={ (mean_obs-df_729)/lam_analytic:.4f})")
results['power_noncentrality_check'] = power_check

with open('v2_T6_loglinear_IPF_validation.json', 'w') as fjson:
    json.dump(results, fjson, indent=2)
log("saved v2_T6_loglinear_IPF_validation.json")
print("IPF_VALIDATION_OK", flush=True)
