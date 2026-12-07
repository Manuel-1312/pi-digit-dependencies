import json

with open('v2_step08_09_bivariate_results.json') as f:
    biv = json.load(f)
with open('v2_step08_09_T6_results.json') as f:
    t6 = json.load(f)
with open('v2_FINAL_HOLM_SUMMARY.json') as f:
    holm = json.load(f)

rows = {
    'T1': {'transform': 'n^2', 'N_val': biv['T1']['n_val'], 'statistic': 'chi2',
           'value': biv['T1']['chi2_stat'], 'df': biv['T1']['df'], 'p_original': biv['T1']['p_value'],
           'I_corr_val_bits': biv['T1']['I_corrected_val_bits']},
    'T2': {'transform': 'n^3', 'N_val': biv['T2']['n_val'], 'statistic': 'permutation (chi2_obs)',
           'value': biv['T2']['permutation_test']['obs_chi2'], 'df': None,
           'p_original': biv['T2']['permutation_test']['p_value_permutation'],
           'I_corr_val_bits': biv['T2']['I_corrected_val_bits'],
           'asymptotic_chi2_p_informational': biv['T2']['p_value']},
    'T3': {'transform': '2n', 'N_val': biv['T3']['n_val'], 'statistic': 'chi2',
           'value': biv['T3']['chi2_stat'], 'df': biv['T3']['df'], 'p_original': biv['T3']['p_value'],
           'I_corr_val_bits': biv['T3']['I_corrected_val_bits']},
    'T5': {'transform': 'p_{p_n}', 'N_val': biv['T5']['n_val'], 'statistic': 'chi2',
           'value': biv['T5']['chi2_stat'], 'df': biv['T5']['df'], 'p_original': biv['T5']['p_value'],
           'I_corr_val_bits': biv['T5']['I_corrected_val_bits']},
    'T6': {'transform': '(d_n,d_2n,d_3n)', 'N_val': t6['validation']['n'], 'statistic': 'G2 (log-linear, IPF)',
           'value': t6['validation']['G2_stat'], 'df': t6['validation']['df'], 'p_original': t6['validation']['p_value'],
           'I_corr_val_bits': None},
}

decisions = holm['ordered_decisions']
m = holm['n_tests']
ordered_names = sorted(decisions.keys(), key=lambda k: decisions[k]['rank'])

# Holm-adjusted p-values (standard monotone definition)
running_max = 0.0
holm_adj = {}
for name in ordered_names:
    i = decisions[name]['rank']
    p = decisions[name]['p_value']
    candidate = min(1.0, (m - i + 1) * p)
    running_max = max(running_max, candidate)
    holm_adj[name] = running_max

for name, row in rows.items():
    row['holm_rank'] = decisions[name]['rank']
    row['holm_threshold'] = decisions[name]['holm_threshold']
    row['holm_adjusted_p'] = holm_adj[name]
    row['rejected_H0'] = decisions[name]['rejected_H0']

# T4 (reproduction, outside Holm family)
rows['T4_reproduction'] = {
    'transform': 'p_n (= v1.0 E1)', 'N_val': biv['T4']['n_val'], 'statistic': 'chi2',
    'value': biv['T4']['chi2_stat'], 'df': biv['T4']['df'], 'p_original': biv['T4']['p_value'],
    'I_corr_val_bits': biv['T4']['I_corrected_val_bits'],
    'matches_v1_exactly': biv['T4']['matches_v1_exactly'],
    'holm_rank': None, 'holm_threshold': None, 'holm_adjusted_p': None,
    'rejected_H0': False, 'note': 'excluded from confirmatory family (reproduction only)',
}

with open('v2_MASTER_TABLE.json', 'w') as f:
    json.dump(rows, f, indent=2)

print(f"{'Exp':6}{'N_val':>14}{'stat':>8}{'df':>6}{'p_orig':>12}{'p_holm_adj':>12}{'reject':>8}")
for name in ['T1', 'T2', 'T3', 'T5', 'T6']:
    r = rows[name]
    print(f"{name:6}{r['N_val']:>14}{r['value']:>8.2f}{str(r['df']):>6}{r['p_original']:>12.6f}{r['holm_adjusted_p']:>12.6f}{str(r['rejected_H0']):>8}")
r4 = rows['T4_reproduction']
print(f"T4*   {r4['N_val']:>14}{r4['value']:>8.2f}{str(r4['df']):>6}{r4['p_original']:>12.6f}{'(fuera familia)':>12}{'n/a':>8}")
print("\n* T4: reproduccion computacional de v1.0, excluida de la familia confirmatoria.")
print("saved v2_MASTER_TABLE.json")
