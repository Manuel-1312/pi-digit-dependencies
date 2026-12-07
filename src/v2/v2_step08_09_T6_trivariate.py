import numpy as np, time, json, math
from scipy.stats import chi2 as chi2dist

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

digits = np.load('pi_digits.npy')
N = len(digits)
log(f"loaded digits N={N}")

K = 10
df_3way = 729

def make_table(X, Y, Z, Kk=10):
    idx = (X.astype(np.int64) * Kk + Y.astype(np.int64)) * Kk + Z.astype(np.int64)
    return np.bincount(idx, minlength=Kk**3).reshape(Kk, Kk, Kk).astype(np.float64)

def ipf_no_3way(obs_counts, max_iter=1000, tol=1e-10):
    Ntot = obs_counts.sum()
    mXY = obs_counts.sum(axis=2); mXZ = obs_counts.sum(axis=1); mYZ = obs_counts.sum(axis=0)
    fit = np.full((K, K, K), Ntot / (K**3), dtype=np.float64)
    converged = False
    it_used = max_iter
    for it in range(max_iter):
        prev = fit.copy()
        fit = fit * np.where(fit.sum(axis=2, keepdims=True) > 0, mXY[:, :, None] / fit.sum(axis=2, keepdims=True), 0.0)
        fit = fit * np.where(fit.sum(axis=1, keepdims=True) > 0, mXZ[:, None, :] / fit.sum(axis=1, keepdims=True), 0.0)
        fit = fit * np.where(fit.sum(axis=0, keepdims=True) > 0, mYZ[None, :, :] / fit.sum(axis=0, keepdims=True), 0.0)
        delta = np.abs(fit - prev).max()
        if delta < tol:
            converged = True
            it_used = it + 1
            break
    # verify margins match to high precision (convergence check requested by user)
    margin_err_XY = float(np.abs(fit.sum(axis=2) - mXY).max())
    margin_err_XZ = float(np.abs(fit.sum(axis=1) - mXZ).max())
    margin_err_YZ = float(np.abs(fit.sum(axis=0) - mYZ).max())
    return fit, converged, it_used, margin_err_XY, margin_err_XZ, margin_err_YZ

def g2_stat(obs, fit):
    mask = obs > 0
    return float(2 * np.sum(obs[mask] * np.log(obs[mask] / fit[mask])))

def mi_bits(A, B, Kk=10):
    idx = A.astype(np.int64) * Kk + B.astype(np.int64)
    counts = np.bincount(idx, minlength=Kk * Kk).reshape(Kk, Kk).astype(np.float64)
    Ntot = counts.sum()
    pxy = counts / Ntot
    px = pxy.sum(axis=1, keepdims=True); py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        terms = np.where(pxy > 0, pxy * np.log2(pxy / (px * py)), 0.0)
    I_raw = terms.sum()
    bias = (Kk - 1) ** 2 / (2 * Ntot * math.log(2))
    return I_raw, I_raw - bias

# =========================================================
# T6 index design: A6=222222222, B6=333333333, candidates=111111111
# disc=55555555, val=55555556
# =========================================================
A6, B6 = 222_222_222, 333_333_333
n_range6 = np.arange(A6 + 1, B6 + 1)
disc6, val6 = 55_555_555, 55_555_556
assert len(n_range6) == disc6 + val6 == 111_111_111
n_disc6 = n_range6[:disc6]
n_val6 = n_range6[disc6:]
log(f"T6 ranges built: n_disc={len(n_disc6)}, n_val={len(n_val6)}")

results = {}

def analyze_T6(label, n_arr):
    X = digits[n_arr - 1]
    Y = digits[2 * n_arr - 1]
    Z = digits[3 * n_arr - 1]
    I_XY, I_XY_c = mi_bits(X, Y)
    I_XZ, I_XZ_c = mi_bits(X, Z)
    I_YZ, I_YZ_c = mi_bits(Y, Z)
    obs = make_table(X, Y, Z)
    fit, converged, it_used, merr_xy, merr_xz, merr_yz = ipf_no_3way(obs)
    g2 = g2_stat(obs, fit)
    p = chi2dist.sf(g2, df_3way)
    log(f"[T6-{label}] n={len(n_arr)} | I(X;Y)_corr={I_XY_c:.8f} I(X;Z)_corr={I_XZ_c:.8f} I(Y;Z)_corr={I_YZ_c:.8f} bits")
    log(f"[T6-{label}] IPF converged={converged} in {it_used} iters, margin errs: XY={merr_xy:.3e} XZ={merr_xz:.3e} YZ={merr_yz:.3e}")
    log(f"[T6-{label}] G2={g2:.4f}, df={df_3way}, p={p:.6g}")
    return {
        'n': int(len(n_arr)),
        'I_XY_corrected_bits': float(I_XY_c), 'I_XZ_corrected_bits': float(I_XZ_c), 'I_YZ_corrected_bits': float(I_YZ_c),
        'ipf_converged': bool(converged), 'ipf_iterations': int(it_used),
        'ipf_margin_max_abs_error_XY': merr_xy, 'ipf_margin_max_abs_error_XZ': merr_xz, 'ipf_margin_max_abs_error_YZ': merr_yz,
        'G2_stat': float(g2), 'df': df_3way, 'p_value': float(p),
    }

results['discovery'] = analyze_T6('discovery', n_disc6)
results['validation'] = analyze_T6('validation', n_val6)
results['note'] = 'confirmatory statistic for T6 is G2 (log-linear, df=729) on validation only; discovery is exploratory'

with open('v2_step08_09_T6_results.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved v2_step08_09_T6_results.json")
print("STEP08_09_T6_OK", flush=True)
