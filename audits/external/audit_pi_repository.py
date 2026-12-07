#!/usr/bin/env python3
"""Independent checks of the archived pi study. Usage: python audit_pi_repository.py pi-digit-dependencies.zip
Requires NumPy and SciPy. Does not read pi digits or change the ZIP.
"""
import ast, hashlib, json, math, sys, zipfile
from pathlib import PurePosixPath
import numpy as np
import scipy
from scipy.stats import chi2_contingency, chi2, ncx2, beta
from scipy.optimize import brentq

with zipfile.ZipFile(sys.argv[1]) as z:
    assert z.testzip() is None
    files={n:z.read(n) for n in z.namelist() if not n.endswith('/')}
    read=lambda n:json.loads(files[n])
    m=read('MANIFEST_REPO.json')['files']
    assert set(files)-{'MANIFEST_REPO.json'}==set(m)
    assert all(hashlib.sha256(files[n]).hexdigest()==h for n,h in m.items())
    print('General manifest:',len(m),'of',len(m),'verified')
    by={PurePosixPath(n).name:n for n in files}
    for n in ('MANIFEST_V1_FREEZE.json','MANIFEST_V2_PREREG.json','MANIFEST_V2_FINAL.json'):
        m=read('manifests/'+n); m=m.get('files',m)
        missing=[k for k in m if k not in by]
        assert all(hashlib.sha256(files[by[k]]).hexdigest()==h for k,h in m.items() if k in by)
        print(n,len(m)-len(missing),'/',len(m),'absent',missing)
    r=read('results/v2/v2_step08_09_bivariate_results.json')
    v1=read('results/v1/results_pi.json')['E1']
    t6=read('results/v2/v2_step08_09_T6_results.json')
    print('NumPy',np.__version__,'SciPy',scipy.__version__)
    for k,v in r.items():
        a=np.array(v['joint_counts_validation']); n=a.sum()
        stat,p,df,e=chi2_contingency(a,correction=False)
        mi=(a[a>0]*np.log2(a[a>0]/e[a>0])).sum()/n-81/(2*n*np.log(2))
        assert np.isclose(stat,v['chi2_stat'],rtol=1e-12)
        assert np.isclose(p,v['p_value'],rtol=1e-12)
        assert np.isclose(mi,v['I_corrected_val_bits'],atol=1e-14,rtol=0)
        print(k,'N',int(n),'chi2',stat,'asymptotic p',p,'MI corrected',mi)
    assert all(v1[k]==r['T4'][k] for k in v1.keys()&r['T4'].keys())
    print('T4 equals E1 on all common stored fields')
    print('T2 stored permutation p',r['T2']['permutation_test']['p_value_permutation'],'implied exceedances',round(r['T2']['permutation_test']['p_value_permutation']*20001-1))
    pvals=read('results/v2/v2_T2_calibration_full_pvalues.json')['all_p_values']
    print('T2 calibration rejections',[(a,sum(p<=a for p in pvals)) for a in (.01,.002)])
    print('T2 6/1000 exact CI',beta.ppf(.025,6,995),beta.ppf(.975,7,994))
    print('T6 p recalculated',chi2.sf(t6['validation']['G2_stat'],729))
    pvals={k:r[k]['p_value'] for k in ('T1','T3','T5')}
    pvals.update(T2=r['T2']['permutation_test']['p_value_permutation'],T6=chi2.sf(t6['validation']['G2_stat'],729))
    previous=0
    for i,(k,p) in enumerate(sorted(pvals.items(),key=lambda kv:kv[1])):
        previous=min(1,max(previous,(5-i)*p)); print('Holm',k,previous)
    for df,ns in [(81,[15723,495,125000000,1514666]),(729,[55555556])]:
        crit=chi2.isf(.002,df); lam=brentq(lambda l:ncx2.sf(crit,df,l)-.95,0,1000)
        print('Power thresholds: df',df,'critical',crit,'lambda',lam)
        for n in ns: print('N',n,'f percent',100*np.sqrt(lam/(9*n)))
    B=50847534; s=np.ones(B+1,dtype=bool);s[:2]=False
    for i in range(2,math.isqrt(B)+1):
        if s[i]:s[i*i::i]=False
    pr=np.flatnonzero(s)
    print('T5 count',len(pr),'boundary values',pr[pr[19624-1]-1],pr[pr[19625-1]-1])
    del s,pr
    # Load only the two inspected, pure functions; no archived top-level code executes.
    source=ast.parse(files['src/v2/v2_step08_09_T6_trivariate.py'].decode()); ns={'np':np,'K':10}
    exec(compile(ast.Module(body=[node for node in source.body if isinstance(node,ast.FunctionDef) and node.name in ('ipf_no_3way','g2_stat')],type_ignores=[]),'ipf','exec'),ns)
    rng=np.random.default_rng(20261208); x,y,z=np.indices((10,10,10)); N=55555556
    uniform=np.ones((10,10,10))/1000
    pair=np.exp(1.0*(x==y)+.7*(x==z)+.5*(y==z));pair/=pair.sum()
    f=.0006179646510595373; alt=(1-f)*uniform+f*(z==(x+y)%10)/100; crit=chi2.isf(.002,729)
    for name,probs in [('uniform',uniform),('pair',pair),('modular',alt)]:
        vals=[]; errs=[]; iterations=[]
        for _ in range(1000):
            obs=rng.multinomial(N,probs.ravel()).reshape(10,10,10)
            fit,conv,it,*err=ns['ipf_no_3way'](obs); assert conv
            vals.append(ns['g2_stat'](obs,fit)); errs.append(max(err)); iterations.append(it)
        print('T6 simulation',name,'mean',np.mean(vals),'rejections',np.count_nonzero(np.array(vals)>=crit),'maxerr',max(errs),'maxiter',max(iterations))
