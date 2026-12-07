import pathlib,json,hashlib,ast,sys,numpy as np,scipy
from scipy.stats import chi2,chi2_contingency
root=pathlib.Path(sys.argv[1]);res=root/'results/v2'
print('NumPy',np.__version__,'SciPy',scipy.__version__)
m=json.loads((root/'MANIFEST_REPO.json').read_text())['files'];assert all(hashlib.sha256((root/k).read_bytes()).hexdigest()==v['sha256'] and (root/k).stat().st_size==v['size_bytes'] for k,v in m.items()); print('Manifest:',len(m),'verified')
by={p.name:p for p in root.rglob('*') if p.is_file()}
for p in (root/'manifests').glob('MANIFEST*.json'):
 m=json.loads(p.read_text());m=m.get('files',m); print(p.name,'absent',[k for k in m if k not in by],'mismatch',[k for k in m if k in by and hashlib.sha256(by[k].read_bytes()).hexdigest()!=m[k]])
def funcs(path,names,extra):
 src=ast.parse(path.read_text());exec(compile(ast.Module(body=[n for n in src.body if isinstance(n,ast.FunctionDef) and n.name in names],type_ignores=[]),str(path),'exec'),extra);return extra
v2=json.loads((res/'v2_step08_09_bivariate_results.json').read_text());t6=json.loads((res/'v2_step08_09_T6_results.json').read_text())
stat=funcs(root/'src/v2/v2_audit2_export_raw_data.py',{'chi2_stat_raw'},{'np':np})['chi2_stat_raw'];x=np.load(res/'T2_validation_X.npy');y=np.load(res/'T2_validation_Y.npy');archived=np.load(res/'T2_permutation_stats.npy')
assert np.array_equal(np.bincount(x.astype(int)*10+y,minlength=100).reshape(10,10),v2['T2']['joint_counts_validation'])
obs=stat(x,y);rng=np.random.default_rng(20261207);generated=np.array([stat(x,rng.permutation(y)) for _ in range(20000)]);b=np.count_nonzero(generated>=obs)
print('T2',obs,'b',b,'p',(b+1)/20001,'bitwise match',np.array_equal(generated.view(np.uint64),archived.view(np.uint64)),'max diff',np.max(np.abs(generated-archived)))
ns=funcs(root/'src/v2/v2_step08_09b_T6_ipf_with_convergence_guard.py',{'ipf_no_3way_guarded','g2_stat'},{'np':np,'K':10,'MARGIN_TOL':1e-6});ipf=ns['ipf_no_3way_guarded'];g2=ns['g2_stat']
for split in ('discovery','validation'):
 a=np.load(res/f'T6_observed_{split}.npy');assert a.shape==(10,10,10) and np.all(a>=0);fit,conv,it,*errors=ipf(a);s=g2(a,fit);print('T6',split,'N',a.sum(),'G2',s,'p',chi2.sf(s,729),'diff',s-t6[split]['G2_stat'],'iters',it,'maxerr',max(errors))
try:ipf(a,max_iter=1)
except RuntimeError:print('IPF forced nonconvergence: raises RuntimeError')
else:raise AssertionError('guard failed')
for k,v in v2.items():
 s,p,df,_=chi2_contingency(v['joint_counts_validation'],correction=False); print('bivariate',k,s,p)
