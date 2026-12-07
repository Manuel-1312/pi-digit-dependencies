"""
Audit response (A-05/A-06, round 2): full replacement for the reproduction
PATH of v2_step2_T6_design_and_calibration.py. The original frozen script
(byte-identical, hash recorded in manifests/MANIFEST_V2_PREREG.json) is kept
untouched for historical fidelity -- it is NOT edited, NOT deleted, and NOT
called by reproduce.py's default path anymore, because its disjointness
check builds three Python sets of ~111,111,111 ints each (tens of GB of
RAM). This script reproduces every one of its outputs (same JSON schema,
v2_T6_design.json) using the O(1)-memory algebraic disjointness check from
v2_step2b_T6_disjointness_O1_memory.py instead, and keeps the same
synthetic MI controls and log-linear df check unchanged.
"""
import numpy as np, time, json, math

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

N_DIGITS = 1_000_000_000
results = {}

# =========================================================
# T6 index design: X=d_n, Y=d_2n, Z=d_3n, pairwise index-disjoint
# O(1)-memory algebraic check (no giant sets) -- see v2_step2b.
# =========================================================
B6 = N_DIGITS // 3
A_a = math.ceil(B6 / 2 - 1)
A_b = math.ceil((2 * B6) / 3 - 1)
A6 = max(A_a, A_b)
while not (2 * (A6 + 1) > B6 and 3 * (A6 + 1) > 2 * B6):
    A6 += 1
cnt6 = B6 - A6

# algebraic disjointness proof (strictly monotone-range argument, O(1) memory):
# n-range = [A+1,B], 2n-range = [2A+2,2B], 3n-range = [3A+3,3B].
# n-range vs 2n-range disjoint  <=>  B < 2A+2   <=>  2*(A+1) > B
# 2n-range vs 3n-range disjoint <=>  2B < 3A+3  <=>  3*(A+1) > 2*B
# n-range vs 3n-range disjoint follows since 3n-range lies entirely above 2n-range's upper bound here
cond_a = 2 * (A6 + 1) > B6
cond_b = 3 * (A6 + 1) > 2 * B6
cond_c = 3 * B6 <= N_DIGITS
assert cond_a and cond_b and cond_c, "disjointness/bounds condition failed"
log(f"T6 design: B={B6}, A={A6}, candidates={cnt6} (O(1)-memory algebraic check, no sets built)")
results['T6_design'] = {'B_max': B6, 'A_threshold': A6, 'candidates': cnt6,
                         'disjointness_verified': True,
                         'method': 'O(1)-memory algebraic conditions (A-05 fix), not Python set construction'}

# =========================================================
# T6 synthetic validation: Z=(X+Y) mod 10, X,Y iid uniform(10)
# verify I(X;Y)=I(X;Z)=I(Y;Z)=0 and I(Z;X,Y)=log2(10)
# (unchanged from the original frozen script)
# =========================================================
rng = np.random.default_rng(20261207)
M = 5_000_000
X = rng.integers(0, 10, M)
Y = rng.integers(0, 10, M)
Z = (X + Y) % 10

def mi_bits(A, B, K=10):
    idx = A.astype(np.int64) * K + B.astype(np.int64)
    counts = np.bincount(idx, minlength=K * K).reshape(K, K).astype(np.float64)
    Ntot = counts.sum()
    pxy = counts / Ntot
    px = pxy.sum(axis=1, keepdims=True); py = pxy.sum(axis=0, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        terms = np.where(pxy > 0, pxy * np.log2(pxy / (px * py)), 0.0)
    I_raw = terms.sum()
    bias = (K - 1) ** 2 / (2 * Ntot * math.log(2))
    return I_raw - bias

I_XY = mi_bits(X, Y)
I_XZ = mi_bits(X, Z)
I_YZ = mi_bits(Y, Z)
log(f"Synthetic Z=(X+Y)%10 control: I(X;Y)={I_XY:.8f}, I(X;Z)={I_XZ:.8f}, I(Y;Z)={I_YZ:.8f} bits (all should be ~0)")

idxXY = X.astype(np.int64) * 10 + Y.astype(np.int64)
jointXYZ = np.bincount(idxXY * 10 + Z.astype(np.int64), minlength=1000).reshape(10, 10, 10).astype(np.float64)
pXYZ = jointXYZ / jointXYZ.sum()
pXY = pXYZ.sum(axis=2)
pZ = pXYZ.sum(axis=(0, 1))
H_Z = -np.sum(np.where(pZ > 0, pZ * np.log2(pZ), 0))
H_Z_given_XY = 0.0
for i in range(10):
    for j in range(10):
        cell = pXYZ[i, j, :]
        s = cell.sum()
        if s > 0:
            p = cell / s
            with np.errstate(divide='ignore', invalid='ignore'):
                terms = np.where(p > 0, p * np.log2(p), 0.0)
            H_Z_given_XY += s * (-np.sum(terms))
I_Z_XY = H_Z - H_Z_given_XY
log(f"H(Z)={H_Z:.6f} bits, H(Z|X,Y)={H_Z_given_XY:.8f} bits (should be ~0), I(Z;X,Y)={I_Z_XY:.6f} bits (should be ~log2(10)={math.log2(10):.6f})")

results['T6_synthetic_control'] = {
    'M_samples': M, 'I_XY_bits': float(I_XY), 'I_XZ_bits': float(I_XZ), 'I_YZ_bits': float(I_YZ),
    'H_Z_bits': float(H_Z), 'H_Z_given_XY_bits': float(H_Z_given_XY), 'I_Z_given_XY_bits': float(I_Z_XY),
}

# =========================================================
# log-linear model df check (unchanged)
# =========================================================
K = 10
df_saturated = K**3 - 1
df_3way_term = (K - 1)**3
log(f"K={K}: df_saturated={df_saturated}, 3-way interaction contrast df=(K-1)^3={df_3way_term}")
assert df_3way_term == 729
results['loglinear_df'] = {'K': K, 'df_saturated': df_saturated, 'df_3way_interaction_contrast': df_3way_term}

with open('v2_T6_design.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved v2_T6_design.json (identical schema/values to the original script's output)")
print("V2_STEP2_OPTIMIZED OK", flush=True)
