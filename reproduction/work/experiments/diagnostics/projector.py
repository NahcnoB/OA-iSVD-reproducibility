import os,csv,json
from pathlib import Path
if __import__('sys').platform=='darwin':
 import ctypes
 assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
import numpy as np
from scipy.linalg import eigvalsh
os.chdir(Path(__file__).resolve().parent)
t=list(csv.DictReader(open('field/paths.csv')))
res=[]
for c in 'PV':
 for n in range(324,513,4):
  get=lambda k:next(r for r in t if r['c']==c and int(r['n'])==n and r['k']==k)
  for k in 'RN':
   f=f'field/raw/{c}{k}{n}'
   G=np.fromfile(f+'G',dtype='<f8').reshape(n,n)
   assert np.array_equal(G,G.T)
   W=np.fromfile(f+'W',dtype='<f8').reshape(n,n).T
   assert np.max(abs(W.T@W-np.eye(n)-G))<5e-15
   e=float(get(k)['eV']); dif=abs(np.linalg.norm(G)-e)
   for code in ('six','rank90','rank99','all'):
    r=6 if code=='six' else n if code=='all' else int(get(k)[code])
    gr=G[:r,:r]
    l=eigvalsh(gr,check_finite=False)
    op=max(abs(l[0]),abs(l[-1]));delta=np.linalg.norm(gr)
    assert abs(delta-np.linalg.norm(l))<1e-24
    res.append(dict(field=c,n=n,k=k,cutoff=code,r=r,op=op,delta=delta,iso=delta/np.sqrt(r),archived=e,diff=dif))
with open('projector.csv','w') as o:
 w=csv.DictWriter(o,fieldnames=res[0]);w.writeheader();w.writerows(res)
print('Max abs and rel difference to R3 full Gram (FP64 DSYRK)',max(r['diff']for r in res),max(r['diff']/r['archived']for r in res))
summ={}
for c in ('PV','P','V'):
 for code in ('six','rank90','rank99','all'):
  part=[d for d in res if d['field']in c and d['cutoff']==code]
  def val(k,key):return np.array([d[key] for d in part if d['k']==k])
  assert np.array_equal(val('N','r'),val('R','r'))
  for key in ('op','delta','iso'):
   R,N=val('R',key),val('N',key)
   v=dict(total=len(R),smaller=int((N<R).sum()),med=float(np.median(N/R)),min=float(np.min(N/R)),max=float(np.max(N/R)),Rmax=float(R.max()),Nmax=float(N.max()),Rmedian=float(np.median(R)),Nmedian=float(np.median(N)))
   summ[c+'_'+code+'_'+key]=v
   if key!='iso':print(c,code,key,*(f'{u:.5g}'for u in v.values()))
Path('projector.json').write_text(json.dumps(summ,indent=2))
