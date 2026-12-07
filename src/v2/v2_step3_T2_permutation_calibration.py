import numpy as np, time, json, math

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

# T2 exact validation-set size (from v2_T1_T5_design.json: 990 candidates, 50/50 split)
N_val_T2 = 990 // 2  # 495
alpha = 0.01
N_PERM = 20000
N_TRIALS = 1000
SEED = 20261207

log(f"T2 permutation-test calibration: N_val={N_val_T2}, N_perm={N_PERM}, N_null_trials={N_TRIALS}, seed={SEED}")

rng = np.random.default_rng(SEED)

def chi2_stat(X, Y, K=10):
    idx = X * K + Y
    counts = np.bincount(idx, minlength=K * K).reshape(K, K).astype(np.float64)
    row = counts.sum(axis=1, keepdims=True)
    col = counts.sum(axis=0, keepdims=True)
    expected = row * col / counts.sum()
    with np.errstate(divide='ignore', invalid='ignore'):
        terms = np.where(expected > 0, (counts - expected) ** 2 / expected, 0.0)
    return terms.sum()

rejections = 0
example_p_values = []
for trial in range(N_TRIALS):
    X = rng.integers(0, 10, N_val_T2)
    Y = rng.integers(0, 10, N_val_T2)
    obs_stat = chi2_stat(X, Y)
    perm_stats = np.empty(N_PERM)
    for p in range(N_PERM):
        Yp = rng.permutation(Y)
        perm_stats[p] = chi2_stat(X, Yp)
    p_value = (np.sum(perm_stats >= obs_stat) + 1) / (N_PERM + 1)
    if p_value < alpha:
        rejections += 1
    if trial < 5:
        example_p_values.append(float(p_value))
    if (trial + 1) % 200 == 0:
        log(f"  trial {trial+1}/{N_TRIALS}, rejections so far={rejections}")

empirical_type1 = rejections / N_TRIALS
se = math.sqrt(alpha * (1 - alpha) / N_TRIALS)
log(f"Empirical Type-I error rate = {empirical_type1:.5f} (nominal alpha={alpha}, binomial SE~{se:.5f})")
log(f"Example p-values from first 5 null trials: {example_p_values}")

result = {
    'N_val_T2': N_val_T2, 'N_perm': N_PERM, 'N_null_trials': N_TRIALS, 'seed': SEED,
    'empirical_type1_error': empirical_type1, 'nominal_alpha': alpha,
    'binomial_SE': se, 'within_2SE_of_nominal': abs(empirical_type1 - alpha) <= 2 * se,
    'example_p_values_first5': example_p_values,
}
with open('v2_T2_permutation_calibration.json', 'w') as f:
    json.dump(result, f, indent=2)
log("saved v2_T2_permutation_calibration.json")
print("V2_STEP3 OK", flush=True)
