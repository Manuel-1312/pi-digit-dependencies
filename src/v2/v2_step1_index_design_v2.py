import numpy as np, time, json, math

t0 = time.time()
N = 1_000_000_000
primes = np.load('primes.npy')
total_primes = len(primes)

def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

results = {}

def verify_disjoint_closed_form(A, B, T_func_scalar_check, name):
    """Spot-check disjointness with a small sample instead of materializing huge arrays."""
    n_min = A + 1
    n_max = B
    assert T_func_scalar_check(n_min) > B, f"{name}: boundary check failed at n_min"
    # sample a few points across the range for sanity
    for n in [n_min, n_min + (n_max - n_min)//3, n_max]:
        assert T_func_scalar_check(n) > B
    cand = n_max - n_min + 1
    log(f"[{name}] A={A}, B={B}, candidates={cand}, boundary T(A+1)={T_func_scalar_check(n_min)} (must be > B)")
    return cand

# ---------- T1: n^2 ----------
B1 = math.isqrt(N)
assert B1*B1 <= N < (B1+1)**2
A1 = math.isqrt(B1)
cnt1 = verify_disjoint_closed_form(A1, B1, lambda n: n*n, "T1 (n^2)")
results['T1'] = {'transform': 'n^2', 'B_max': B1, 'A_threshold': A1, 'candidates': cnt1}

# ---------- T2: n^3 ----------
B2 = round(N ** (1/3))
while B2**3 > N: B2 -= 1
while (B2+1)**3 <= N: B2 += 1
def icbrt(x):
    r = round(x ** (1/3))
    while r**3 > x: r -= 1
    while (r+1)**3 <= x: r += 1
    return r
A2 = icbrt(B2)
cnt2 = verify_disjoint_closed_form(A2, B2, lambda n: n**3, "T2 (n^3)")
results['T2'] = {'transform': 'n^3', 'B_max': B2, 'A_threshold': A2, 'candidates': cnt2}

# ---------- T3: 2n ----------
B3 = N // 2
A3 = B3 // 2
cnt3 = verify_disjoint_closed_form(A3, B3, lambda n: 2*n, "T3 (2n)")
results['T3'] = {'transform': '2n', 'B_max': B3, 'A_threshold': A3, 'candidates': cnt3}

# ---------- T4: p_n  (kept IDENTICAL to the v1.0 E1 construction, for true replication purposes) ----------
B4 = total_primes
A4 = B4 // 2
def T4_scalar(n):
    return int(primes[n-1])
cnt4 = verify_disjoint_closed_form(A4, B4, T4_scalar, "T4 (p_n, = v1.0 construction, held fixed for replication)")
results['T4'] = {'transform': 'p_n', 'B_max': B4, 'A_threshold': A4, 'candidates': cnt4,
                  'note': 'identical index construction to v1.0 E1; serves computational-reproduction check only, not independent statistical replication'}

# ---------- T5: p_{p_n} (small domain, safe to binary-search with arrays) ----------
mask = primes <= total_primes
n_max_T5 = int(mask.sum())
def T5_func(n_arr):
    pn = primes[n_arr - 1]
    return primes[pn - 1]

lo, hi = 1, n_max_T5
best_A = n_max_T5 - 1
while lo <= hi:
    mid = (lo + hi) // 2
    n_test = np.arange(mid + 1, n_max_T5 + 1)
    if len(n_test) == 0:
        hi = mid - 1; continue
    tv = T5_func(n_test)
    if tv.min() > n_max_T5:
        best_A = mid; hi = mid - 1
    else:
        lo = mid + 1
A5 = best_A
B5 = n_max_T5
n_range5 = np.arange(A5+1, B5+1)
t5_vals = T5_func(n_range5)
overlap5 = np.intersect1d(n_range5, t5_vals)
assert len(overlap5) == 0
assert len(np.unique(t5_vals)) == len(t5_vals)
cnt5 = len(n_range5)
log(f"[T5 (p_p_n)] A={A5}, B={B5}, candidates={cnt5}, min(T)={t5_vals.min()}, overlap={len(overlap5)} (must be 0)")
results['T5'] = {'transform': 'p_{p_n}', 'B_max': B5, 'A_threshold': A5, 'candidates': cnt5}

with open('v2_T1_T5_design.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved v2_T1_T5_design.json")
print("V2_STEP1 OK", flush=True)
