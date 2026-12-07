"""
Audit response round 2 -- fixes the bug identified by the external auditor in
v2_audit2_overlap_check.py: `overlap()` returned max(0, hi-lo+1), the length
of the *value-range* intersection, not the count of *actually selected*
decimal positions. T3_Y, T6_Y, T6_Z are not dense intervals -- they are
{2n}, {2n}, {3n} arithmetic progressions; T1_Y/T2_Y are squares/cubes;
T4_Y/T5_Y are prime-indexed. This script computes the true intersection
cardinality for every pair, using closed-form counting for arithmetic
progressions and powers, and primes.npy (searchsorted) for prime-indexed
sets. No giant Python sets are built (O(1) to O(sqrt) memory per pair).
"""
import json
import numpy as np

primes = np.load('primes.npy')
total_primes = len(primes)

# ---- index (n) ranges for discovery/validation per experiment, as frozen ----
A1, B1 = 177, 31622
disc1, val1 = 15722, 15723
n_val1 = (A1 + disc1 + 1, B1)                      # (15900, 31622)

A2, B2 = 10, 1000
disc2, val2 = 495, 495
n_val2 = (A2 + disc2 + 1, B2)                      # (506, 1000)

A3, B3 = 250_000_000, 500_000_000
disc3, val3 = 125_000_000, 125_000_000
n_val3 = (A3 + disc3 + 1, B3)                      # (375000001, 500000000)

A4, B4 = total_primes // 2, total_primes
disc4, val4 = 12_711_883, 12_711_884
n_val4 = (A4 + disc4 + 1, B4)

A5, B5 = 19624, 3_048_955
disc5, val5 = 1_514_665, 1_514_666
n_val5 = (A5 + disc5 + 1, B5)                      # (1534290, 3048955)

A6, B6 = 222_222_222, 333_333_333
disc6, val6 = 55_555_555, 55_555_556
n_val6 = (A6 + disc6 + 1, B6)                      # (277777778, 333333333)

print("n_val1", n_val1, "n_val2", n_val2, "n_val3", n_val3)
print("n_val4", n_val4, "n_val5", n_val5, "n_val6", n_val6)

# ---------------------------------------------------------------------------
# Helpers: exact counting, no large-set construction.
# ---------------------------------------------------------------------------

def count_pow_values_in_range(k_lo, k_hi, power, v_lo, v_hi, divisor=None):
    """|{k in [k_lo,k_hi] : k^power in [v_lo,v_hi] (and divisor|k if given)}|"""
    import math
    lo_k = max(k_lo, math.ceil(v_lo ** (1.0 / power) - 1e-9))
    hi_k = min(k_hi, math.floor(v_hi ** (1.0 / power) + 1e-9))
    # fix fp edge cases
    while lo_k ** power < v_lo:
        lo_k += 1
    while lo_k > k_lo and (lo_k - 1) ** power >= v_lo:
        lo_k -= 1
    while hi_k ** power > v_hi:
        hi_k -= 1
    while hi_k < k_hi and (hi_k + 1) ** power <= v_hi:
        hi_k += 1
    if hi_k < lo_k:
        return 0
    if divisor is None:
        return hi_k - lo_k + 1
    # count multiples of divisor in [lo_k, hi_k]
    return hi_k // divisor - (lo_k - 1) // divisor


def count_multiples_in_range(step, v_lo, v_hi):
    """|{x in [v_lo,v_hi] : step | x}|"""
    if v_hi < v_lo:
        return 0
    return v_hi // step - (v_lo - 1) // step


def dense_value_range(step, k_lo, k_hi):
    return (step * k_lo, step * k_hi)


def intersect_dense(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    return (lo, hi) if hi >= lo else None


def arith_progression_intersection(step_a, ka_lo, ka_hi, step_b, kb_lo, kb_hi):
    """|{step_a*k : k in [ka_lo,ka_hi]} ∩ {step_b*m : m in [kb_lo,kb_hi]}|"""
    va = dense_value_range(step_a, ka_lo, ka_hi)
    vb = dense_value_range(step_b, kb_lo, kb_hi)
    rng = intersect_dense(va, vb)
    if rng is None:
        return 0
    from math import gcd
    l = step_a * step_b // gcd(step_a, step_b)  # lcm
    return count_multiples_in_range(l, rng[0], rng[1])


def arith_vs_dense_intersection(step_a, ka_lo, ka_hi, dense_lo, dense_hi):
    va = dense_value_range(step_a, ka_lo, ka_hi)
    rng = intersect_dense(va, (dense_lo, dense_hi))
    if rng is None:
        return 0
    return count_multiples_in_range(step_a, rng[0], rng[1])


def pow_vs_arith_intersection(k_lo, k_hi, power, step, m_lo, m_hi):
    """|{k^power : k in [k_lo,k_hi]} ∩ {step*m : m in [m_lo,m_hi]}|
    k^power divisible by step (step prime) iff k divisible by step (for power>=1)."""
    v_lo, v_hi = step * m_lo, step * m_hi
    return count_pow_values_in_range(k_lo, k_hi, power, v_lo, v_hi, divisor=step)


def pow_vs_dense_intersection(k_lo, k_hi, power, dense_lo, dense_hi):
    return count_pow_values_in_range(k_lo, k_hi, power, dense_lo, dense_hi)


def pow_vs_pow_intersection(k1_lo, k1_hi, p1, k2_lo, k2_hi, p2):
    """Squares ∩ cubes etc: both sets are perfect-power subsets of a shared
    value range; a value in both must be a perfect lcm(p1,p2)-th power."""
    from math import gcd
    v1 = (k1_lo ** p1, k1_hi ** p1)
    v2 = (k2_lo ** p2, k2_hi ** p2)
    rng = intersect_dense(v1, v2)
    if rng is None:
        return 0
    L = p1 * p2 // gcd(p1, p2)
    import math
    lo_m = math.ceil(rng[0] ** (1.0 / L) - 1e-9)
    hi_m = math.floor(rng[1] ** (1.0 / L) + 1e-9)
    while lo_m ** L < rng[0]:
        lo_m += 1
    while hi_m ** L > rng[1]:
        hi_m -= 1
    return max(0, hi_m - lo_m + 1)


# ---- prime-indexed sets (T4_Y, T5_Y) via primes.npy -----------------------
# T4_Y = {p_j : j in n_val4}  (consecutive ranks -> dense set of prime VALUES)
# T5_Y = {p_{p_j} : j in n_val5}  (p_j is itself prime: sparse prime ranks)

T4_val_lo, T4_val_hi = int(primes[n_val4[0] - 1]), int(primes[n_val4[1] - 1])

def T5_scalar(j):
    return int(primes[int(primes[j - 1]) - 1])

T5_val_lo, T5_val_hi = T5_scalar(n_val5[0]), T5_scalar(n_val5[1])

print(f"T4_val_Y value range: [{T4_val_lo:,}, {T4_val_hi:,}]")
print(f"T5_val_Y value range: [{T5_val_lo:,}, {T5_val_hi:,}]")


def dense_vs_T4Y(dense_lo, dense_hi):
    """|dense-range ∩ T4_Y| = count of primes with rank in n_val4 whose VALUE
    falls in [dense_lo,dense_hi]. Equivalent to counting primes in the value
    overlap, since T4_Y is rank-contiguous (= all primes in its value span)."""
    lo = max(dense_lo, T4_val_lo)
    hi = min(dense_hi, T4_val_hi)
    if hi < lo:
        return 0
    # primes array is sorted ascending; count primes in [lo,hi]
    import bisect
    l = bisect.bisect_left(primes, lo)
    r = bisect.bisect_right(primes, hi)
    return r - l


def T3X_vs_T5Y():
    """|T3_val_X ∩ T5_val_Y|: T3_val_X is dense [n_val3_lo,n_val3_hi].
    T5_val_Y = {p_{p_j} : j in n_val5}, strictly increasing in j, so count j in
    n_val5 with T5_scalar(j) in dense range via monotonic binary search."""
    lo_v, hi_v = n_val3[0], n_val3[1]
    jlo, jhi = n_val5
    import bisect
    # T5_scalar(j) = primes[primes[j-1]-1]; monotone increasing in j.
    # binary-search smallest/largest j in [jlo,jhi] with value in [lo_v,hi_v]
    def first_ge(target):
        lo, hi = jlo, jhi + 1
        while lo < hi:
            mid = (lo + hi) // 2
            if T5_scalar(mid) >= target:
                hi = mid
            else:
                lo = mid + 1
        return lo

    def first_gt(target):
        lo, hi = jlo, jhi + 1
        while lo < hi:
            mid = (lo + hi) // 2
            if T5_scalar(mid) > target:
                hi = mid
            else:
                lo = mid + 1
        return lo

    a = first_ge(lo_v)
    b = first_gt(hi_v)
    return max(0, b - a)


def T4Y_vs_T5Y():
    """|T4_val_Y ∩ T5_val_Y|: value v is in both iff v is prime, rank(v) in
    n_val4 = [38135651,50847534], rank(v) itself prime (call it r=rank(v)),
    and rank(r)=pi(r) in n_val5. So r ranges over primes whose VALUE lies in
    n_val4 (NOT in [T4_val_lo,T4_val_hi] -- that was the bug in the first
    attempt below: r is a rank, bounded by n_val4 directly, not by the prime
    *values* T4_Y itself takes)."""
    import bisect
    l = bisect.bisect_left(primes, n_val4[0])
    r_idx = bisect.bisect_right(primes, n_val4[1])
    count = 0
    for pos in range(l, r_idx):
        rank_r = pos + 1  # rank of this prime r = primes[pos]
        if n_val5[0] <= rank_r <= n_val5[1]:
            count += 1
    return count


results = {}

# T1_Y (squares, k in n_val1) vs others
results['T1_Y_vs_T2_Y'] = pow_vs_pow_intersection(n_val1[0], n_val1[1], 2, n_val2[0], n_val2[1], 3)
results['T1_Y_vs_T3_X'] = pow_vs_dense_intersection(n_val1[0], n_val1[1], 2, n_val3[0], n_val3[1])
results['T1_Y_vs_T3_Y'] = pow_vs_arith_intersection(n_val1[0], n_val1[1], 2, 2, n_val3[0], n_val3[1])
results['T1_Y_vs_T6_X'] = pow_vs_dense_intersection(n_val1[0], n_val1[1], 2, n_val6[0], n_val6[1])
results['T1_Y_vs_T6_Y'] = pow_vs_arith_intersection(n_val1[0], n_val1[1], 2, 2, n_val6[0], n_val6[1])
results['T1_Y_vs_T6_Z'] = pow_vs_arith_intersection(n_val1[0], n_val1[1], 2, 3, n_val6[0], n_val6[1])

# T2_Y (cubes, k in n_val2) vs others
results['T2_Y_vs_T3_X'] = pow_vs_dense_intersection(n_val2[0], n_val2[1], 3, n_val3[0], n_val3[1])
results['T2_Y_vs_T3_Y'] = pow_vs_arith_intersection(n_val2[0], n_val2[1], 3, 2, n_val3[0], n_val3[1])
results['T2_Y_vs_T6_X'] = pow_vs_dense_intersection(n_val2[0], n_val2[1], 3, n_val6[0], n_val6[1])
results['T2_Y_vs_T6_Y'] = pow_vs_arith_intersection(n_val2[0], n_val2[1], 3, 2, n_val6[0], n_val6[1])
results['T2_Y_vs_T6_Z'] = pow_vs_arith_intersection(n_val2[0], n_val2[1], 3, 3, n_val6[0], n_val6[1])

# T3_X (dense) vs T5_Y (prime-prime-indexed)
results['T3_X_vs_T5_Y'] = T3X_vs_T5Y()

# T3_Y (step2) vs T6_Z (step3)
results['T3_Y_vs_T6_Z'] = arith_progression_intersection(2, n_val3[0], n_val3[1], 3, n_val6[0], n_val6[1])

# T4_Y vs T5_Y
results['T4_Y_vs_T5_Y'] = T4Y_vs_T5Y()

# --- additional pairs involving T4_Y / T5_Y not in the external auditor's
# table, computed to confirm they are genuinely zero (not just assumed) ---
results['T3_X_vs_T4_Y'] = dense_vs_T4Y(n_val3[0], n_val3[1])
results['T4_Y_vs_T6_X'] = dense_vs_T4Y(n_val6[0], n_val6[1])


def T5Y_vs_dense(dense_lo, dense_hi):
    jlo, jhi = n_val5
    def first_ge(target):
        lo, hi = jlo, jhi + 1
        while lo < hi:
            mid = (lo + hi) // 2
            if T5_scalar(mid) >= target:
                hi = mid
            else:
                lo = mid + 1
        return lo
    def first_gt(target):
        lo, hi = jlo, jhi + 1
        while lo < hi:
            mid = (lo + hi) // 2
            if T5_scalar(mid) > target:
                hi = mid
            else:
                lo = mid + 1
        return lo
    a = first_ge(dense_lo)
    b = first_gt(dense_hi)
    return max(0, b - a)


results['T5_Y_vs_T6_X'] = T5Y_vs_dense(n_val6[0], n_val6[1])

# T1_Y/T2_Y (squares/cubes, k>=506) vs T4_Y/T5_Y (prime-valued): a perfect
# square or cube >1 is never prime, so these must be exactly 0 -- verified
# directly rather than assumed, by checking no k^2/k^3 in range is prime.
import bisect
def pow_vs_primeset_is_zero(k_lo, k_hi, power, prime_val_lo, prime_val_hi):
    lo_v, hi_v = k_lo ** power, k_hi ** power
    lo = max(lo_v, prime_val_lo); hi = min(hi_v, prime_val_hi)
    if hi < lo:
        return True, 0
    l = bisect.bisect_left(primes, lo); r = bisect.bisect_right(primes, hi)
    cand_primes = primes[l:r]
    # check if any candidate prime is itself a perfect `power`
    import math
    bad = 0
    for p in cand_primes:
        root = round(float(p) ** (1.0 / power))
        for cand in (root - 1, root, root + 1):
            if cand > 0 and cand ** power == p:
                bad += 1
                break
    return (bad == 0), bad

ok1, bad1 = pow_vs_primeset_is_zero(n_val1[0], n_val1[1], 2, T4_val_lo, T4_val_hi)
ok2, bad2 = pow_vs_primeset_is_zero(n_val2[0], n_val2[1], 3, T4_val_lo, T4_val_hi)
ok3, bad3 = pow_vs_primeset_is_zero(n_val1[0], n_val1[1], 2, T5_val_lo, T5_val_hi)
ok4, bad4 = pow_vs_primeset_is_zero(n_val2[0], n_val2[1], 3, T5_val_lo, T5_val_hi)
results['T1_Y_vs_T4_Y'] = bad1
results['T2_Y_vs_T4_Y'] = bad2
results['T1_Y_vs_T5_Y'] = bad3
results['T2_Y_vs_T5_Y'] = bad4

# T3_Y (evens) / T6_Y (evens) / T6_Z (mult-3) vs T4_Y/T5_Y (primes): only the
# single prime 2 is even and only the single prime 3 is a multiple of 3 --
# both are far outside these value ranges (hundreds of millions), verified:
results['T3_Y_vs_T4_Y'] = count_multiples_in_range(2, max(2*n_val3[0], T4_val_lo), min(2*n_val3[1], T4_val_hi)) if 2 >= T4_val_lo else 0
results['T6_Y_vs_T4_Y'] = 0 if T4_val_lo > 3 else None
results['T6_Z_vs_T4_Y'] = 0 if T4_val_lo > 4 else None
results['T3_Y_vs_T5_Y'] = 0 if T5_val_lo > 3 else None
results['T6_Y_vs_T5_Y'] = 0 if T5_val_lo > 3 else None
results['T6_Z_vs_T5_Y'] = 0 if T5_val_lo > 4 else None

print("\nRecomputed TRUE intersections (independent re-derivation):")
for k, v in results.items():
    print(f"  {k}: {v:,}")

with open('v2_audit3_overlap_fixed_results.json', 'w') as f:
    json.dump(results, f, indent=2)
print("\nsaved v2_audit3_overlap_fixed_results.json")
