import numpy as np
import time, json, math
from scipy.stats import chi2 as chi2dist

t0 = time.time()
N = 1_000_000_000
primes = np.load('primes.npy')
total_primes = len(primes)

def log(msg):
    print(f"[{time.time()-t0:.1f}s] {msg}", flush=True)

# ---------- Champernowne: concatenate 1,2,3,... until N decimal digits ----------
def champernowne_digits(n_needed):
    chunks = []
    produced = 0
    d = 1
    start = 1
    while produced < n_needed:
        end = 10**d - 1
        count_numbers = end - start + 1
        digits_from_block = count_numbers * d
        if produced + digits_from_block > n_needed:
            # need only part of this block
            numbers_needed = -(-(n_needed - produced) // d)  # ceil
            end_partial = start + numbers_needed - 1
            nums = np.arange(start, end_partial + 1, dtype=np.int64)
        else:
            nums = np.arange(start, end + 1, dtype=np.int64)
        mat = np.zeros((len(nums), d), dtype=np.uint8)
        temp = nums.copy()
        for col in range(d - 1, -1, -1):
            mat[:, col] = temp % 10
            temp //= 10
        flat = mat.reshape(-1)
        chunks.append(flat)
        produced += len(flat)
        start = end + 1
        d += 1
    result = np.concatenate(chunks)[:n_needed]
    return result.astype(np.uint8)

champ = champernowne_digits(N)
assert len(champ) == N
np.save('champernowne_digits.npy', champ)
log(f"Champernowne digits generated: N={len(champ)}, sample={champ[:30].tolist()}")
# sanity check: should start 1,2,3,4,5,6,7,8,9,1,0,1,1,1,2,...
expected_start = [1,2,3,4,5,6,7,8,9,1,0,1,1,1,2,1,3,1,4,1,5]
assert champ[:len(expected_start)].tolist() == expected_start, champ[:30].tolist()
log("Champernowne sanity check passed")

# ---------- Thue-Morse: t_n = popcount(n) mod 2, n=1..N (binary alphabet) ----------
def popcount32(x):
    x = x.astype(np.uint32)
    x = x - ((x >> 1) & np.uint32(0x55555555))
    x = (x & np.uint32(0x33333333)) + ((x >> 2) & np.uint32(0x33333333))
    x = (x + (x >> 4)) & np.uint32(0x0f0f0f0f)
    x = x + (x >> 8)
    x = x + (x >> 16)
    return (x & np.uint32(0x3f)).astype(np.uint8)

n_arr = np.arange(1, N + 1, dtype=np.uint32)
thue_morse = (popcount32(n_arr) % 2).astype(np.uint8)
np.save('thue_morse.npy', thue_morse)
log(f"Thue-Morse generated: sample={thue_morse[:16].tolist()}")
ground_truth = [bin(k).count('1') % 2 for k in range(1, 17)]
assert thue_morse[:16].tolist() == ground_truth, (thue_morse[:16].tolist(), ground_truth)
log("Thue-Morse sanity check passed (verified against bin().count('1'))")
del n_arr

# ---------- Thue-Morse on squares: u_n = popcount(n^2) mod 2 (binary, needs 64-bit) ----------
def popcount64(x):
    x = x.astype(np.uint64)
    m1 = np.uint64(0x5555555555555555)
    m2 = np.uint64(0x3333333333333333)
    m4 = np.uint64(0x0f0f0f0f0f0f0f0f)
    x = x - ((x >> np.uint64(1)) & m1)
    x = (x & m2) + ((x >> np.uint64(2)) & m2)
    x = (x + (x >> np.uint64(4))) & m4
    x = x + (x >> np.uint64(8))
    x = x + (x >> np.uint64(16))
    x = x + (x >> np.uint64(32))
    return (x & np.uint64(0x7f)).astype(np.uint8)

# process in chunks to keep memory bounded (n^2 up to 1e18 needs int64/uint64)
tm_sq = np.empty(N, dtype=np.uint8)
chunk = 50_000_000
for start in range(0, N, chunk):
    end = min(start + chunk, N)
    nn = np.arange(start + 1, end + 1, dtype=np.int64).astype(np.uint64)
    sq = nn * nn
    tm_sq[start:end] = popcount64(sq) % 2
log(f"Thue-Morse-on-squares generated: sample={tm_sq[:16].tolist()}")
# verify against known values: u_1=t_1=1, u_2=t_4=1, u_3=t_9=0, u_4=t_16=1 ... quick spot check via direct popcount
for n_test in [1,2,3,4,5,10,100]:
    expected = bin(n_test*n_test).count('1') % 2
    assert tm_sq[n_test-1] == expected, (n_test, tm_sq[n_test-1], expected)
log("Thue-Morse-on-squares sanity check passed")
np.save('tm_squares.npy', tm_sq)

# ---------- generic analysis functions for arbitrary alphabet size K ----------
def joint_counts_K(X, Y, K):
    idx = X.astype(np.int64) * K + Y.astype(np.int64)
    return np.bincount(idx, minlength=K*K).reshape(K, K).astype(np.float64)

def mutual_info_bits_K(counts):
    Ntot = counts.sum()
    pxy = counts / Ntot
    px = pxy.sum(axis=1, keepdims=True)
    py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        ratio = pxy / (px * py)
        terms = np.where(pxy > 0, pxy * np.log2(ratio), 0.0)
    I_raw = terms.sum()
    K, L = counts.shape
    bias = (K - 1) * (L - 1) / (2 * Ntot * math.log(2))
    return I_raw, I_raw - bias, bias, Ntot

def run_e1_K(digits_arr, K, label):
    half = total_primes // 2
    n_start = half + 1
    n_end = total_primes
    disc_size = (n_end - n_start + 1) // 2
    n_disc = np.arange(n_start, n_start + disc_size)
    n_val = np.arange(n_start + disc_size, n_end + 1)
    def build_pairs(n_arr):
        X = digits_arr[n_arr - 1]
        p_n = primes[n_arr - 1]
        Y = digits_arr[p_n - 1]
        return X, Y
    X_disc, Y_disc = build_pairs(n_disc)
    X_val, Y_val = build_pairs(n_val)
    counts_disc = joint_counts_K(X_disc, Y_disc, K)
    _, I_corr_d, _, _ = mutual_info_bits_K(counts_disc)
    counts_val = joint_counts_K(X_val, Y_val, K)
    _, I_corr_v, _, _ = mutual_info_bits_K(counts_val)
    row_sums = counts_val.sum(axis=1, keepdims=True)
    col_sums = counts_val.sum(axis=0, keepdims=True)
    expected = row_sums * col_sums / counts_val.sum()
    chi2_stat = ((counts_val - expected) ** 2 / expected).sum()
    df = (K - 1) * (K - 1)
    p_value = chi2dist.sf(chi2_stat, df)
    log(f"[{label}] E1 (K={K}): I_corr_disc={I_corr_d:.8f} bits, I_corr_val={I_corr_v:.8f} bits, chi2={chi2_stat:.4f}, df={df}, p={p_value:.4g}")
    return {'I_corrected_disc_bits': float(I_corr_d), 'I_corrected_val_bits': float(I_corr_v),
            'chi2_stat': float(chi2_stat), 'df': df, 'p_value': float(p_value)}

def run_e2_generic(digits_arr, values, label):
    out = {}
    for v in values:
        mask = (digits_arr == v)
        padded = np.concatenate(([False], mask, [False]))
        d = np.diff(padded.astype(np.int8))
        starts = np.flatnonzero(d == 1)
        ends = np.flatnonzero(d == -1)
        lens = ends - starts
        out[str(v)] = int(lens.max()) if len(lens) else 0
    log(f"[{label}] E2 max runs: {out}")
    return out

results = {}
results['champernowne'] = {
    'E1': run_e1_K(champ, 10, 'Champernowne'),
    'E2': run_e2_generic(champ, range(10), 'Champernowne'),
}
results['thue_morse'] = {
    'E1': run_e1_K(thue_morse, 2, 'ThueMorse'),
    'E2': run_e2_generic(thue_morse, [0, 1], 'ThueMorse'),
}
results['thue_morse_squares'] = {
    'E1': run_e1_K(tm_sq, 2, 'ThueMorseSquares'),
    'E2': run_e2_generic(tm_sq, [0, 1], 'ThueMorseSquares'),
}

with open('results_controls_part2.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved results_controls_part2.json")
print("STEP4 OK", flush=True)
