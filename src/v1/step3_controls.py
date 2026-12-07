import numpy as np
import time, json, math, hashlib
from scipy.stats import chi2 as chi2dist
from cryptography.hazmat.primitives.ciphers import Cipher, algorithms

t0 = time.time()
N = 1_000_000_000
primes = np.load('primes.npy')
total_primes = len(primes)

def log(msg):
    print(f"[{time.time()-t0:.1f}s] {msg}", flush=True)

# ---------- generate ChaCha20 digit stream (documented seed, rejection sampling) ----------
seed_label = b"pi-experiment-control-v1"
key = hashlib.sha256(seed_label + b"-key").digest()          # 32 bytes
nonce = hashlib.sha256(seed_label + b"-nonce").digest()[:16]  # 16 bytes
log(f"ChaCha20 key(sha256 hex)={key.hex()} nonce(hex)={nonce.hex()}")

def chacha20_digits(n_needed, key, nonce):
    out = np.empty(0, dtype=np.uint8)
    block = 0
    bytes_per_round = int(n_needed * 1.05) + 4096
    enc = Cipher(algorithms.ChaCha20(key, nonce), mode=None).encryptor()
    ks = enc.update(b"\x00" * bytes_per_round)
    arr = np.frombuffer(ks, dtype=np.uint8)
    arr = arr[arr < 250]          # rejection sampling, unbiased mod 10
    digits = (arr % 10).astype(np.uint8)
    while len(digits) < n_needed:
        extra = enc.update(b"\x00" * bytes_per_round)
        arr2 = np.frombuffer(extra, dtype=np.uint8)
        arr2 = arr2[arr2 < 250]
        digits = np.concatenate([digits, (arr2 % 10).astype(np.uint8)])
    return digits[:n_needed]

chacha_digits = chacha20_digits(N, key, nonce)
np.save('chacha_digits.npy', chacha_digits)
log(f"ChaCha20 digits generated: N={len(chacha_digits)}, sample={chacha_digits[:20].tolist()}")

# ---------- positive control: inject d_{p_n} = d_n at every prime position ----------
positive_digits = chacha_digits.copy()
n_all = np.arange(1, total_primes + 1)
p_all = primes  # p_all[i] = (i+1)-th prime value, i.e. primes[n-1] = p_n
positive_digits[p_all - 1] = positive_digits[n_all - 1]
np.save('positive_digits.npy', positive_digits)
log(f"positive control constructed: injected d_pn=d_n at {total_primes} prime positions")

# ---------- analysis helpers (shared with step2 logic) ----------
def joint_counts(X, Y):
    idx = X.astype(np.int64) * 10 + Y.astype(np.int64)
    return np.bincount(idx, minlength=100).reshape(10, 10).astype(np.float64)

def mutual_info_bits(counts):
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

def run_e1(digits_arr, label):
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
    counts_disc = joint_counts(X_disc, Y_disc)
    I_raw_d, I_corr_d, bias_d, n_d = mutual_info_bits(counts_disc)
    counts_val = joint_counts(X_val, Y_val)
    I_raw_v, I_corr_v, bias_v, n_v = mutual_info_bits(counts_val)
    row_sums = counts_val.sum(axis=1, keepdims=True)
    col_sums = counts_val.sum(axis=0, keepdims=True)
    expected = row_sums * col_sums / counts_val.sum()
    chi2_stat = ((counts_val - expected) ** 2 / expected).sum()
    p_value = chi2dist.sf(chi2_stat, 81)
    log(f"[{label}] E1: I_corr_disc={I_corr_d:.8f} bits, I_corr_val={I_corr_v:.8f} bits, chi2={chi2_stat:.2f}, p={p_value:.4g}")
    return {
        'I_corrected_disc_bits': float(I_corr_d), 'I_corrected_val_bits': float(I_corr_v),
        'chi2_stat': float(chi2_stat), 'df': 81, 'p_value': float(p_value),
    }

def run_e2(digits_arr, label):
    def runs_of_value(arr, value):
        mask = (arr == value)
        padded = np.concatenate(([False], mask, [False]))
        d = np.diff(padded.astype(np.int8))
        starts = np.flatnonzero(d == 1)
        ends = np.flatnonzero(d == -1)
        return ends - starts
    len0 = runs_of_value(digits_arr, 0)
    len9 = runs_of_value(digits_arr, 9)
    R_max = max(len0.max(), len9.max())
    log(f"[{label}] E2: max_run_0={len0.max()}, max_run_9={len9.max()}, R_max={R_max}")
    return {'max_run_0': int(len0.max()), 'max_run_9': int(len9.max()), 'R_max': int(R_max)}

results = {}
results['chacha20_control'] = {'E1': run_e1(chacha_digits, 'ChaCha20'), 'E2': run_e2(chacha_digits, 'ChaCha20')}
results['positive_control'] = {'E1': run_e1(positive_digits, 'PositiveControl'), 'E2': run_e2(positive_digits, 'PositiveControl')}

with open('results_controls_part1.json', 'w') as f:
    json.dump(results, f, indent=2)
log("results saved to results_controls_part1.json")
print("STEP3 OK", flush=True)
