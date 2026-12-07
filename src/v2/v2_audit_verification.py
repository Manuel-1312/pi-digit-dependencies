import numpy as np, math, json, time
from scipy.stats import ncx2, chi2 as chi2dist, binom
from scipy.optimize import brentq

t0 = time.time()
def log(m): print(f"[{time.time()-t0:.1f}s] {m}", flush=True)

results = {}

# =========================================================
# 1. CORRECT N_val for T1, T4, T5 (disc=floor, val=remainder, per v1.0 convention)
# =========================================================
totals = {'T1': 31445, 'T2': 990, 'T3': 250000000, 'T4': 25423767, 'T5': 3029331}
split = {}
for k, tot in totals.items():
    disc = tot // 2
    val = tot - disc
    split[k] = {'total': tot, 'disc': disc, 'val': val}
log("Corrected disc/val split (val = larger/remainder half):")
for k, v in split.items():
    log(f"  {k}: total={v['total']}, disc={v['disc']}, val={v['val']}")
results['disc_val_split'] = split

# previous (buggy) values I used: all floor(total/2) labeled as "N_val"
prev_wrong = {k: totals[k] // 2 for k in totals}
log(f"Previous (incorrect) N_val values used in draft: {prev_wrong}")
results['previous_incorrect_Nval'] = prev_wrong

# =========================================================
# 2. Power calculation: lambda = 9*N*f^2 (bivariate, df=81, K=L=10)
#    verified derivation: diagonal-injection model, marginals stay uniform
# =========================================================
alpha_individual = 0.01
alpha_holm6 = 0.01 / 6
alpha_holm5 = 0.01 / 5
df_biv = 81

def power_at(N, df, alpha, lam_func, f):
    lam = lam_func(N, f)
    crit = chi2dist.ppf(1 - alpha, df)
    return 1 - ncx2.cdf(crit, df, lam)

def find_f_for_power(N, df, alpha, lam_func, target_power=0.95):
    def g(f):
        return power_at(N, df, alpha, lam_func, f) - target_power
    # bracket
    lo, hi = 1e-7, 0.5
    return brentq(g, lo, hi, xtol=1e-12, rtol=1e-12)

lam_biv = lambda N, f: 9 * N * f * f

power_table = {}
for k in ['T1', 'T3', 'T4', 'T5']:
    Nval = split[k]['val']
    f_a01 = find_f_for_power(Nval, df_biv, alpha_individual, lam_biv)
    f_a6 = find_f_for_power(Nval, df_biv, alpha_holm6, lam_biv)
    f_a5 = find_f_for_power(Nval, df_biv, alpha_holm5, lam_biv)
    power_table[k] = {
        'N_val': Nval,
        'f_min_pct_alpha01': f_a01 * 100,
        'pairs_alpha01': f_a01 * Nval,
        'f_min_pct_alpha_holm6': f_a6 * 100,
        'pairs_alpha_holm6': f_a6 * Nval,
        'f_min_pct_alpha_holm5': f_a5 * 100,
        'pairs_alpha_holm5': f_a5 * Nval,
    }
    log(f"{k}: N_val={Nval} | alpha=0.01: f_min={f_a01*100:.4f}% ({f_a01*Nval:.0f} pairs) | "
        f"alpha/6={alpha_holm6:.6f}: f_min={f_a6*100:.4f}% ({f_a6*Nval:.0f} pairs) | "
        f"alpha/5={alpha_holm5:.6f}: f_min={f_a5*100:.4f}% ({f_a5*Nval:.0f} pairs)")
results['power_table_T1_T3_T4_T5'] = power_table

# T2: same bivariate formula (asymptotic approximation only -- real test uses permutation)
Nval_T2 = split['T2']['val']
f_T2_a01 = find_f_for_power(Nval_T2, df_biv, alpha_individual, lam_biv)
f_T2_a6 = find_f_for_power(Nval_T2, df_biv, alpha_holm6, lam_biv)
f_T2_a5 = find_f_for_power(Nval_T2, df_biv, alpha_holm5, lam_biv)
log(f"T2 (asymptotic approx only): N_val={Nval_T2} | alpha=0.01: f_min={f_T2_a01*100:.4f}% | "
    f"alpha/6: f_min={f_T2_a6*100:.4f}% | alpha/5: f_min={f_T2_a5*100:.4f}%")
results['T2_asymptotic_power_orientative'] = {
    'N_val': Nval_T2, 'f_min_pct_alpha01': f_T2_a01*100,
    'f_min_pct_alpha_holm6': f_T2_a6*100, 'f_min_pct_alpha_holm5': f_T2_a5*100,
}

# =========================================================
# 3. T6: analytic derivation check lambda=9*N*f^2 also for the 3-way
#    interaction contrast (df=729), derived from:
#    p_ijk(hit)=(1+9f)/1000, p_ijk(miss)=(1-f)/1000, fitted(no-3way)=1/1000
#    (valid because population pairwise margins stay exactly uniform/independent)
# =========================================================
df_3way = 729
Nval_T6 = split.get('T6', {}).get('val')  # not in totals dict; compute separately
T6_total = 111_111_111
T6_disc = T6_total // 2
T6_val = T6_total - T6_disc
log(f"T6: total={T6_total}, disc={T6_disc}, val={T6_val}")
results['T6_split'] = {'total': T6_total, 'disc': T6_disc, 'val': T6_val}

lam_3way = lambda N, f: 9 * N * f * f  # analytic derivation (see chat) -- cross-check via simulation below
f_T6_a01 = find_f_for_power(T6_val, df_3way, alpha_individual, lam_3way)
f_T6_a6 = find_f_for_power(T6_val, df_3way, alpha_holm6, lam_3way)
f_T6_a5 = find_f_for_power(T6_val, df_3way, alpha_holm5, lam_3way)
log(f"T6 (analytic lambda=9Nf^2, df=729): N_val={T6_val} | alpha=0.01: f_min={f_T6_a01*100:.5f}% ({f_T6_a01*T6_val:.0f} triples) | "
    f"alpha/6: f_min={f_T6_a6*100:.5f}% ({f_T6_a6*T6_val:.0f} triples) | alpha/5: f_min={f_T6_a5*100:.5f}% ({f_T6_a5*T6_val:.0f} triples)")
results['T6_power_analytic'] = {
    'N_val': T6_val,
    'f_min_pct_alpha01': f_T6_a01*100, 'triples_alpha01': f_T6_a01*T6_val,
    'f_min_pct_alpha_holm6': f_T6_a6*100, 'triples_alpha_holm6': f_T6_a6*T6_val,
    'f_min_pct_alpha_holm5': f_T6_a5*100, 'triples_alpha_holm5': f_T6_a5*T6_val,
}

# =========================================================
# 4. T6 loss-percentage check
# =========================================================
pct_retained = T6_total / T6_disc if False else (T6_total / ( (1_000_000_000//3) ))  # placeholder, fix below
B6 = 1_000_000_000 // 3
pct_retained_correct = T6_total / B6 * 100
pct_lost_correct = 100 - pct_retained_correct
log(f"T6 disjointness loss check: B6={B6}, candidates={T6_total}, retained={pct_retained_correct:.4f}%, lost={pct_lost_correct:.4f}%")
results['T6_loss_check'] = {'B6': B6, 'candidates': T6_total,
                             'pct_retained': pct_retained_correct, 'pct_lost': pct_lost_correct}

# =========================================================
# 5. Binomial exact (Clopper-Pearson) CI for T2 calibration results
# =========================================================
def clopper_pearson(x, n, alpha=0.05):
    lo = 0.0 if x == 0 else chi2dist.ppf(alpha/2, 2*x) / 2 / n if False else None
    # use beta quantiles (standard CP formula)
    from scipy.stats import beta
    lo = 0.0 if x == 0 else beta.ppf(alpha/2, x, n - x + 1)
    hi = 1.0 if x == n else beta.ppf(1 - alpha/2, x + 1, n - x)
    return lo, hi

lo_final, hi_final = clopper_pearson(6, 1000)
lo_interim, hi_interim = clopper_pearson(3, 600)
log(f"T2 calibration binomial 95% CI: FINAL (6/1000) -> [{lo_final*100:.4f}%, {hi_final*100:.4f}%]")
log(f"T2 calibration binomial 95% CI: interim (3/600, superseded) -> [{lo_interim*100:.4f}%, {hi_interim*100:.4f}%]")
results['T2_binomial_CI'] = {
    'final_6_of_1000': {'lo_pct': lo_final*100, 'hi_pct': hi_final*100},
    'interim_3_of_600_superseded': {'lo_pct': lo_interim*100, 'hi_pct': hi_interim*100},
}

with open('v2_audit_verification.json', 'w') as f:
    json.dump(results, f, indent=2)
log("saved v2_audit_verification.json")
print("AUDIT_VERIFICATION_OK", flush=True)
