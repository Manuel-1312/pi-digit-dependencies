"""Addendum (post-audit, A-07): re-derives T6's G2 directly from the raw
observed contingency table (results/v2/T6_observed_validation.npy,
exported per audit A-03), using an IPF implementation that HALTS instead
of silently reporting a statistic if convergence or margin tolerance is
not met. The original v2_step08_09_T6_trivariate.py recorded
`ipf_converged` but did not stop execution on failure; in the data
actually recorded for π, convergence was clean (4 iterations, max margin
error 2.328e-10), so this guard does not change the reported result -- it
only prevents a future, unconverged run from silently producing a
misleading G2/p-value.
"""
import numpy as np, json
from scipy.stats import chi2 as chi2dist

K = 10
DF_3WAY = 729
MARGIN_TOL = 1e-6  # stricter, human-auditable tolerance for the guard


def ipf_no_3way_guarded(obs_counts, max_iter=1000, tol=1e-10, margin_tol=MARGIN_TOL):
    obs_counts = obs_counts.astype(np.float64)
    Ntot = obs_counts.sum()
    mXY = obs_counts.sum(axis=2)
    mXZ = obs_counts.sum(axis=1)
    mYZ = obs_counts.sum(axis=0)
    fit = np.full((K, K, K), Ntot / (K ** 3), dtype=np.float64)
    converged = False
    it_used = max_iter
    for it in range(max_iter):
        prev = fit.copy()
        fit = fit * np.where(fit.sum(axis=2, keepdims=True) > 0, mXY[:, :, None] / fit.sum(axis=2, keepdims=True), 0.0)
        fit = fit * np.where(fit.sum(axis=1, keepdims=True) > 0, mXZ[:, None, :] / fit.sum(axis=1, keepdims=True), 0.0)
        fit = fit * np.where(fit.sum(axis=0, keepdims=True) > 0, mYZ[None, :, :] / fit.sum(axis=0, keepdims=True), 0.0)
        if np.abs(fit - prev).max() < tol:
            converged = True
            it_used = it + 1
            break

    margin_err_XY = float(np.abs(fit.sum(axis=2) - mXY).max())
    margin_err_XZ = float(np.abs(fit.sum(axis=1) - mXZ).max())
    margin_err_YZ = float(np.abs(fit.sum(axis=0) - mYZ).max())
    max_margin_err = max(margin_err_XY, margin_err_XZ, margin_err_YZ)

    if not converged:
        raise RuntimeError(
            f"IPF did not converge within {max_iter} iterations "
            f"(last delta check used tol={tol}). Refusing to report G2/p-value."
        )
    if max_margin_err > margin_tol:
        raise RuntimeError(
            f"IPF 'converged' by the delta criterion but margins are not within "
            f"margin_tol={margin_tol} (max error={max_margin_err}). Refusing to report G2/p-value."
        )
    return fit, converged, it_used, margin_err_XY, margin_err_XZ, margin_err_YZ


def g2_stat(obs, fit):
    mask = obs > 0
    return float(2 * np.sum(obs[mask] * np.log(obs[mask] / fit[mask])))


table_val = np.load('T6_observed_validation.npy')  # expects CWD = run directory, same convention as every other script
fit, converged, it_used, e_xy, e_xz, e_yz = ipf_no_3way_guarded(table_val)
g2 = g2_stat(table_val, fit)
p = float(chi2dist.sf(g2, DF_3WAY))

print(f"guarded IPF: converged={converged}, iters={it_used}, margin errs: XY={e_xy:.3e} XZ={e_xz:.3e} YZ={e_yz:.3e}")
print(f"G2={g2}, df={DF_3WAY}, p={p}")
print(f"matches original reported value (700.1834438712619): {abs(g2 - 700.1834438712619) < 1e-6}")

with open('v2_T6_ipf_guarded_recheck.json', 'w') as f:
    json.dump({
        'converged': converged, 'iterations': it_used,
        'margin_error_XY': e_xy, 'margin_error_XZ': e_xz, 'margin_error_YZ': e_yz,
        'G2': g2, 'df': DF_3WAY, 'p_value': p,
        'matches_original_report': abs(g2 - 700.1834438712619) < 1e-6,
    }, f, indent=2)
print("saved results/v2/v2_T6_ipf_guarded_recheck.json")
