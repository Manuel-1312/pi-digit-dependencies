import numpy as np, json

digits = np.load('pi_digits.npy')

# ---- T6: export the raw 10x10x10 contingency tables (discovery + validation) ----
A6, B6 = 222_222_222, 333_333_333
n_range6 = np.arange(A6 + 1, B6 + 1)
disc6, val6 = 55_555_555, 55_555_556
n_disc6 = n_range6[:disc6]
n_val6 = n_range6[disc6:]

def make_table(X, Y, Z, K=10):
    idx = (X.astype(np.int64) * K + Y.astype(np.int64)) * K + Z.astype(np.int64)
    return np.bincount(idx, minlength=K**3).reshape(K, K, K).astype(np.int64)

Xd, Yd, Zd = digits[n_disc6 - 1], digits[2 * n_disc6 - 1], digits[3 * n_disc6 - 1]
Xv, Yv, Zv = digits[n_val6 - 1], digits[2 * n_val6 - 1], digits[3 * n_val6 - 1]

table_disc = make_table(Xd, Yd, Zd)
table_val = make_table(Xv, Yv, Zv)
np.save('T6_observed_discovery.npy', table_disc)
np.save('T6_observed_validation.npy', table_val)
assert table_disc.sum() == len(n_disc6)
assert table_val.sum() == len(n_val6)
print(f"T6 contingency tables saved: discovery sum={table_disc.sum()}, validation sum={table_val.sum()}")

# ---- T2: export raw validation vectors, observed stat, and full permutation-stat array ----
A2, B2 = 10, 1000
n_range2 = np.arange(A2 + 1, B2 + 1)
disc2, val2 = 495, 495
n_val2 = n_range2[disc2:]
X2v = digits[n_val2 - 1]
Y2v = digits[(n_val2 ** 3) - 1]
np.save('T2_validation_X.npy', X2v.astype(np.int8))
np.save('T2_validation_Y.npy', Y2v.astype(np.int8))

def chi2_stat_raw(X, Y, K=10):
    idx = X.astype(np.int64) * K + Y.astype(np.int64)
    counts = np.bincount(idx, minlength=K * K).reshape(K, K).astype(np.float64)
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
b = int(np.sum(perm_stats >= obs_stat_T2))
np.save('T2_permutation_stats.npy', perm_stats)

print(f"T2 raw vectors saved. obs_stat={obs_stat_T2}, b={b}, p=(b+1)/{N_PERM+1}={(b+1)/(N_PERM+1)}")

with open('v2_audit2_raw_data_manifest.json', 'w') as f:
    json.dump({
        'T6_observed_discovery.npy': {'shape': list(table_disc.shape), 'sum': int(table_disc.sum())},
        'T6_observed_validation.npy': {'shape': list(table_val.shape), 'sum': int(table_val.sum())},
        'T2_validation_X.npy': {'shape': list(X2v.shape)},
        'T2_validation_Y.npy': {'shape': list(Y2v.shape)},
        'T2_permutation_stats.npy': {'shape': list(perm_stats.shape)},
        'T2_obs_stat': float(obs_stat_T2), 'T2_b': b, 'T2_p_value': (b + 1) / (N_PERM + 1),
    }, f, indent=2)
print("saved v2_audit2_raw_data_manifest.json")
