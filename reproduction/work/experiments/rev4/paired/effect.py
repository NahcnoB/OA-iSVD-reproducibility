from pathlib import Path
import numpy as np,csv,os
from numpy.linalg import norm as F
from scipy.linalg import svdvals,solve
os.chdir(Path(__file__).resolve().parent)
def op(a):return svdvals(a)[0]
def ctr(a):return a-a.mean(axis=0)
rows=[]
for label,src in [('structured','../usecase/tmp'),('DGESDD','tmp')]:
 for p in sorted(Path(src).glob('??[RN]_sv.bin')):
  id=p.name[:3];s=np.fromfile(p);n=len(s)
  def mat(key):return np.fromfile(p.parent/(id+'_'+key+'.bin')).reshape(n,n).T
  D,G,V,S,F0,FW=map(mat,['D','G','V','S','GS','GW'])
  H=s[:,None]*D/s;P=H+H.T;g=F(G);q=F(P);d=F(F0)
  assert np.allclose(D,D.T,atol=1e-28,rtol=1e-12)
  wt=s[0]/s
  def resp(A):return op(ctr(V@A)*wt)
  chi=op(ctr(solve(S.T,F0))*wt)
  r=dict(solver=label,id=id,n=n,cond=wt[-1],v=g,c=F(D),p=q,factor=q/F(D),cos=np.sum(G*P)/(q*g),actual=d,output=F(FW),chi=chi)
  for key,pred in dict(full=F(G+P),flat=F(G+2*D),nosign=np.hypot(q,g),pure=g).items():
   r[key]=pred;r[key+'_err']=100*abs(pred/d-1)
  for key,pr in dict(weighted=resp(G+P),unweighted=resp(G+2*D),time=resp(G)).items():
   r[key]=pr;r[key+'_err']=100*abs(pr/chi-1)
  rows.append(r)
 if not Path('tmp/V4R_sv.bin').exists():break
 assert sum(z['solver']==label for z in rows)==16
for label in sorted({z['solver'] for z in rows}):
 for method in 'RN':
  rr=[z for z in rows if z['solver']==label and z['id'][-1]==method]
  print(label,method,len(rr))
  for key in ['cos','factor','full_err','flat_err','nosign_err','weighted_err','unweighted_err','time_err']:
   m=[z[key] for z in rr];print(key,*[f'{v:.6g}'for v in [min(m),np.median(m),max(m)]])
  if method=='R':
   rn=[z for z in rows if z['solver']==label and z['id'][-1]=='N']
   for key in ('actual','output','chi'):
    x=np.array([b[key]/a[key]for a,b in zip(rr,rn)]);print('N/R',key,x.min(),np.median(x),x.max(),sum(x<1))
for a in csv.DictReader(open('../../rev2/analysis/immediate.csv')):
 if a['case'][:1] in ('P','V')and a['case'].endswith('base'):
  r=next(z for z in rows if z['id']==a['case'][:2]+'R'and z['solver']=='structured')
  np.testing.assert_allclose([r['actual'],r['full']],[float(a['d']),float(a['p0'])],atol=0,rtol=1e-11)
with open('effect.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
