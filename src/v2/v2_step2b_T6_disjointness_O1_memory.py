"""Addendum (post-audit, A-05): re-verifies T6 index disjointness without
materializing three Python sets of 111,111,111 integers each (which the
original v2_step2_T6_design_and_calibration.py does, and which can consume
tens of GB of RAM on CPython due to per-object overhead -- a real barrier
to reproduction on ordinary hardware, correctly flagged by external audit).

This does NOT change A6, B6 or the candidate count -- it only replaces the
*method* of verifying disjointness with an O(1)-memory algebraic argument,
valid because n -> n, n -> 2n and n -> 3n are strictly increasing
(injective) on positive integers:

  - range_n  = [A+1, B]
  - range_2n = [2(A+1), 2B]
  - range_3n = [3(A+1), 3B]

Since each map is strictly increasing, range_n and range_2n are disjoint
iff 2(A+1) > B (the smallest element of range_2n exceeds the largest of
range_n), and range_2n/range_3n disjoint iff 3(A+1) > 2B (same argument on
the next pair). Injectivity of n->kn on positive integers for fixed k>=1
guarantees no internal collisions within each range. No materialized set
is needed for n up to 10^9 -- the three conditions below are checked in
O(1) time and memory.
"""
import json

N_DIGITS = 1_000_000_000
B6 = N_DIGITS // 3
A6 = 222_222_222  # frozen value from v2_step2_T6_design_and_calibration.py

cond_n_vs_2n = 2 * (A6 + 1) > B6
cond_2n_vs_3n = 3 * (A6 + 1) > 2 * B6
cond_3n_in_range = 3 * B6 <= N_DIGITS

print(f"B6={B6}, A6={A6}, candidates={B6 - A6}")
print(f"2*(A6+1) > B6  : {2*(A6+1)} > {B6}  -> {cond_n_vs_2n}")
print(f"3*(A6+1) > 2*B6: {3*(A6+1)} > {2*B6} -> {cond_2n_vs_3n}")
print(f"3*B6 <= N_DIGITS: {3*B6} <= {N_DIGITS} -> {cond_3n_in_range}")

assert cond_n_vs_2n and cond_2n_vs_3n and cond_3n_in_range
print("Disjointness of {n}, {2n}, {3n} confirmed algebraically, O(1) memory.")

with open('v2_T6_disjointness_O1_memory.json', 'w') as f:
    json.dump({
        'B6': B6, 'A6': A6, 'candidates': B6 - A6,
        'cond_n_vs_2n': cond_n_vs_2n, 'cond_2n_vs_3n': cond_2n_vs_3n,
        'cond_3n_in_range': cond_3n_in_range, 'all_passed': True,
        'note': 'supersedes the set-based verification in v2_step2_T6_design_and_calibration.py for reproducibility on constrained hardware (audit A-05); does not change A6/B6/candidates',
    }, f, indent=2)
print("saved v2_T6_disjointness_O1_memory.json")
