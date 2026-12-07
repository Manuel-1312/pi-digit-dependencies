import numpy as np, time, json, math

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

N_val_T2 = 990 // 2  # 495
N_PERM = 20000
N_TRIALS = 1000
SEED = 20261207

log(f"T2 null calibration (FULL p-value trace): N_val={N_val_T2}, N_perm={N_PERM}, trials={N_TRIALS}, seed={SEED}")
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

all_p = []
for trial in range(N_TRIALS):
    X = rng.integers(0, 10, N_val_T2)
    Y = rng.integers(0, 10, N_val_T2)
    obs_stat = chi2_stat(X, Y)
    perm_stats = np.empty(N_PERM)
    for p in range(N_PERM):
        Yp = rng.permutation(Y)
        perm_stats[p] = chi2_stat(X, Yp)
    p_value = (np.sum(perm_stats >= obs_stat) + 1) / (N_PERM + 1)
    all_p.append(float(p_value))
    if (trial + 1) % 200 == 0:
        log(f"  trial {trial+1}/{N_TRIALS}")

all_p = np.array(all_p)
alpha_levels = [0.01, 0.002, 0.01/5]
rates = {}
for a in alpha_levels:
    rej = int((all_p < a).sum())
    se = math.sqrt(a * (1 - a) / N_TRIALS)
    rates[f'alpha_{a}'] = {'alpha': a, 'rejections': rej, 'rate': rej / N_TRIALS, 'binomial_SE': se}
    log(f"alpha={a}: rejections={rej}/{N_TRIALS} = {rej/N_TRIALS:.4f} (SE~{se:.4f})")

result = {
    'N_val_T2': N_val_T2, 'N_perm': N_PERM, 'N_trials': N_TRIALS, 'seed': SEED,
    'rejection_rates_by_alpha': rates, 'all_p_values': all_p.tolist(),
}
with open('v2_T2_calibration_full_pvalues.json', 'w') as f:
    json.dump(result, f, indent=2)
log("saved v2_T2_calibration_full_pvalues.json")
print("T2_FULL_CALIBRATION_OK", flush=True)
