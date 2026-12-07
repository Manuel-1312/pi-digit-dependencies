import json

# Exact index ranges reconstructed from the frozen design (no large arrays needed)
ranges = {}

# T1: n^2
A1, B1 = 177, 31622
disc1, val1 = 15722, 15723
n_disc1 = (A1 + 1, A1 + disc1)
n_val1 = (A1 + disc1 + 1, B1)
ranges['T1_disc_X'] = n_disc1
ranges['T1_disc_Y'] = (n_disc1[0] ** 2, n_disc1[1] ** 2)
ranges['T1_val_X'] = n_val1
ranges['T1_val_Y'] = (n_val1[0] ** 2, n_val1[1] ** 2)

# T2: n^3
A2, B2 = 10, 1000
disc2, val2 = 495, 495
n_disc2 = (A2 + 1, A2 + disc2)
n_val2 = (A2 + disc2 + 1, B2)
ranges['T2_disc_X'] = n_disc2
ranges['T2_disc_Y'] = (n_disc2[0] ** 3, n_disc2[1] ** 3)
ranges['T2_val_X'] = n_val2
ranges['T2_val_Y'] = (n_val2[0] ** 3, n_val2[1] ** 3)

# T3: 2n
A3, B3 = 250_000_000, 500_000_000
disc3, val3 = 125_000_000, 125_000_000
n_disc3 = (A3 + 1, A3 + disc3)
n_val3 = (A3 + disc3 + 1, B3)
ranges['T3_disc_X'] = n_disc3
ranges['T3_disc_Y'] = (2 * n_disc3[0], 2 * n_disc3[1])
ranges['T3_val_X'] = n_val3
ranges['T3_val_Y'] = (2 * n_val3[0], 2 * n_val3[1])

# T4: p_n -- needs primes.npy for exact Y range (target is prime-valued, not a simple formula)
import numpy as np
primes = np.load('primes.npy')
total_primes = len(primes)
A4, B4 = total_primes // 2, total_primes
disc4, val4 = 12_711_883, 12_711_884
n_disc4 = (A4 + 1, A4 + disc4)
n_val4 = (A4 + disc4 + 1, B4)
ranges['T4_disc_X'] = n_disc4
ranges['T4_disc_Y'] = (int(primes[n_disc4[0] - 1]), int(primes[n_disc4[1] - 1]))
ranges['T4_val_X'] = n_val4
ranges['T4_val_Y'] = (int(primes[n_val4[0] - 1]), int(primes[n_val4[1] - 1]))

# T5: p_{p_n}
A5, B5 = 19624, 3_048_955
disc5, val5 = 1_514_665, 1_514_666
n_disc5 = (A5 + 1, A5 + disc5)
n_val5 = (A5 + disc5 + 1, B5)
def T5_scalar(n):
    return int(primes[int(primes[n - 1]) - 1])
ranges['T5_disc_X'] = n_disc5
ranges['T5_disc_Y'] = (T5_scalar(n_disc5[0]), T5_scalar(n_disc5[1]))
ranges['T5_val_X'] = n_val5
ranges['T5_val_Y'] = (T5_scalar(n_val5[0]), T5_scalar(n_val5[1]))

# T6: n, 2n, 3n
A6, B6 = 222_222_222, 333_333_333
disc6, val6 = 55_555_555, 55_555_556
n_disc6 = (A6 + 1, A6 + disc6)
n_val6 = (A6 + disc6 + 1, B6)
ranges['T6_disc_X'] = n_disc6
ranges['T6_disc_Y'] = (2 * n_disc6[0], 2 * n_disc6[1])
ranges['T6_disc_Z'] = (3 * n_disc6[0], 3 * n_disc6[1])
ranges['T6_val_X'] = n_val6
ranges['T6_val_Y'] = (2 * n_val6[0], 2 * n_val6[1])
ranges['T6_val_Z'] = (3 * n_val6[0], 3 * n_val6[1])

print("All position ranges used (decimal position intervals, inclusive, 1-indexed):")
for k, v in ranges.items():
    print(f"  {k}: [{v[0]:,}, {v[1]:,}]  (size={v[1]-v[0]+1:,})")

def overlap(r1, r2):
    lo = max(r1[0], r2[0])
    hi = min(r1[1], r2[1])
    return max(0, hi - lo + 1), (lo, hi) if hi >= lo else None

# All pairwise overlaps between validation sets only (confirmatory family T1,T2,T3,T5,T6)
val_keys = [k for k in ranges if '_val_' in k]
print("\nPairwise overlaps among VALIDATION position sets (T1,T2,T3,T4,T5,T6):")
found_overlaps = []
for i in range(len(val_keys)):
    for j in range(i + 1, len(val_keys)):
        k1, k2 = val_keys[i], val_keys[j]
        exp1 = k1.split('_')[0]
        exp2 = k2.split('_')[0]
        if exp1 == exp2:
            continue  # same experiment's own X/Y/Z don't count (already guaranteed disjoint by design)
        sz, bounds = overlap(ranges[k1], ranges[k2])
        if sz > 0:
            found_overlaps.append((k1, k2, sz, bounds))
            print(f"  OVERLAP: {k1} vs {k2}: {sz:,} positions, bounds={bounds}")

if not found_overlaps:
    print("  (none found among validation sets)")

with open('v2_audit2_overlap_results.json', 'w') as f:
    json.dump({
        'ranges': {k: list(v) for k, v in ranges.items()},
        'validation_overlaps': [{'a': a, 'b': b, 'size': s, 'bounds': list(bd)} for a, b, s, bd in found_overlaps],
    }, f, indent=2)
print("\nsaved v2_audit2_overlap_results.json")
