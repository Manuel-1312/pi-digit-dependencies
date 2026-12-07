import json

with open('v2_step08_09_bivariate_results.json') as f:
    biv = json.load(f)
with open('v2_step08_09_T6_results.json') as f:
    t6 = json.load(f)

alpha = 0.01
pvals = {
    'T1': biv['T1']['p_value'],
    'T2': biv['T2']['permutation_test']['p_value_permutation'],
    'T3': biv['T3']['p_value'],
    'T5': biv['T5']['p_value'],
    'T6': t6['validation']['p_value'],
}

# Holm-Bonferroni step-down
ordered = sorted(pvals.items(), key=lambda kv: kv[1])
m = len(ordered)
decisions = {}
reject_any_further = True
for i, (name, p) in enumerate(ordered):
    thresh = alpha / (m - i)
    rejected = reject_any_further and (p <= thresh)
    if not rejected:
        reject_any_further = False  # Holm step-down stops at first non-rejection
    decisions[name] = {'p_value': p, 'rank': i + 1, 'holm_threshold': thresh, 'rejected_H0': bool(rejected)}

summary = {
    'alpha_FWER': alpha,
    'confirmatory_family': list(pvals.keys()),
    'n_tests': m,
    'ordered_decisions': decisions,
    'any_rejection': any(d['rejected_H0'] for d in decisions.values()),
    'T4_reproduction_check': {
        'p_value': biv['T4']['p_value'],
        'matches_v1_exactly': biv['T4']['matches_v1_exactly'],
        'note': 'excluded from Holm family; computational reproduction of v1.0 only',
    },
}

for name, d in decisions.items():
    print(f"{name}: p={d['p_value']:.6g}, rank={d['rank']}, Holm threshold=alpha/{m-d['rank']+1}={d['holm_threshold']:.6g}, rejected={d['rejected_H0']}")
print(f"\nAny H0 rejected in confirmatory family: {summary['any_rejection']}")
print(f"T4 reproduction matches v1.0 exactly: {summary['T4_reproduction_check']['matches_v1_exactly']}")

with open('v2_FINAL_HOLM_SUMMARY.json', 'w') as f:
    json.dump(summary, f, indent=2)
print("saved v2_FINAL_HOLM_SUMMARY.json")
