"""Independent exact intersections for frozen validation index sets. No pi digits required."""
import numpy as np, math, itertools,json,sys
print('Sieving primes up to 10^9, odds only',flush=True)
s=np.ones(500_000_000,dtype=bool);s[0]=False
for k in range(3,math.isqrt(10**9)+1,2):
 if s[k//2]:s[k*k//2::k]=False
p=np.empty(50_847_534,dtype=np.int32);p[0]=2;p[1:]=np.flatnonzero(s)*2+1;del s
print('primes',len(p),p[-1],flush=True)
sets={}
for t,a,b,d,transforms in [('T1',177,31622,15722,[1,'square']),('T2',10,1000,495,[1,'cube']),('T3',250000000,500000000,125000000,[1,2]),('T4',25423767,50847534,12711883,[1,'prime']),('T5',19624,3048955,1514665,[1,'primeprime']),('T6',222222222,333333333,55555555,[1,2,3])]:
 lo=a+d+1;hi=b
 for k,tr in zip('XYZ',transforms):
  if isinstance(tr,int):v=(lo*tr,hi*tr,tr)
  elif tr=='prime':v=p[lo-1:hi]
  elif tr=='primeprime':v=p[p[lo-1:hi]-1]
  else:v=np.arange(lo,hi+1,dtype=np.int64)**(2 if tr=='square' else 3)
  sets[f'{t}_val_{k}']=v

def overlap(a,b):
 if isinstance(a,tuple) and isinstance(b,tuple):
  lo=max(a[0],b[0]);hi=min(a[1],b[1]);l=math.lcm(a[2],b[2]);return max(0,hi//l-(lo-1)//l)
 if isinstance(b,tuple):a,b=b,a
 if isinstance(a,tuple):
  lo,hi,step=a;sub=b[np.searchsorted(b,lo):np.searchsorted(b,hi,side='right')];return len(sub) if step==1 else np.count_nonzero(sub%step==0)
 if len(a)>len(b):a,b=b,a
 idx=np.searchsorted(b,a);valid=idx<len(b);return np.count_nonzero(b[idx[valid]]==a[valid])
rows=[]
for (ka,a),(kb,b) in itertools.combinations(sets.items(),2):
 if ka.split('_')[0]==kb.split('_')[0]:continue
 n=int(overlap(a,b));rows.append({'a':ka,'b':kb,'size':n})
 if n:print(ka,kb,n,flush=True)
print('positive intersections',sum(r['size']>0 for r in rows),'of',len(rows))
with open(sys.argv[1] if len(sys.argv)>1 else 'exact_overlaps.json','w') as f:json.dump(rows,f,indent=2)
