"""Predict the scaled worst-case secondary response at conversion. No timing data."""
from pathlib import Path
import csv,os
import numpy as np
from numpy.linalg import norm
from scipy.linalg import svdvals,solve
os.chdir(Path(__file__).resolve().parent)
def op(W):return svdvals(W,check_finite=False)[0]
root=Path('../../rev3/independent/entry320')
def rd(name):
 with open(name)as f:return list(csv.DictReader(f))
def probes(name):return {(r['case'],r['n'],r['kind']):r['probe'] for r in rd(name)}
assert probes('probes.csv')==probes('../../rev2/analysis/polar.csv')
assert len(probes('probes.csv'))==240
entry={r['case']+'320'+r['key']:r for r in rd(root/'entry.csv')}
prev={r['case']:r for r in rd('../../rev2/analysis/immediate.csv')}
def center(a):return a-a.mean(0)
def radius(v,a,j,k,ds,dx):
 b=a*a+(2*a+a*a)*v+2*np.sqrt(1+v)*(1+a)*j+j*j
 ell=v+(1+v)*a+np.sqrt(1+v)*j
 return (k*b+ell*dx)/np.sqrt(1-ds-b)
rows=[]
for l in sorted(Path('tmp').glob('*_sv.bin')):
 f=l.name.split('_')[0]
 key=f[-1]
 s=np.fromfile(l,'<f8');n=len(s)
 w=s[0]/s;k=w[-1]
 def load(v):return np.fromfile(l.parent/(f+'_'+v+'.bin'),'<f8').reshape(n,n).T
 V,G,C=map(load,['V','G','D'])
 # All quantities for a leading-order estimate are available before forming Z.
 # N uses its already rounded corrected C. Z uses ordinary C and no post-state.
 H=s[:,None]*C/s
 if key=='Z':H=-(H@H)
 Hs=H+H.T
 D=G+Hs
 pred=op(center(V@D)*w)
 incoming=op(center(V@G)*w)
 v=op(G);a=op(H);dx=op(D*w);ds=op(D)
 ideal_r=radius(v,a,0,k,ds,dx)
 # Stored factors S, binary64 return W, coordinate error A after scaling, and extra rounding E.
 S,W,GS,GW,A,E=map(load,['S','W','GS','GW','A','E'])
 def exact(Y,B):return op(center(solve(Y.T,B,check_finite=False))*w)
 target=exact(S,GS)
 returned=exact(W,GW)
 target_ideal=exact(V@(np.eye(n)+H),D+H.T@H+G@H+H.T@G+H.T@G@H)
 def measured(Y,B):
  d=op(B)
  return (op((B-D)*w)+op(((G+H.T+H.T@G+Y.T@V)@D)*w))/np.sqrt(1-d)
 j=op(A);jd=op(A+E)
 rs=radius(v,a,j,k,ds,dx)
 rw=radius(v,a,jd,k,ds,dx)
 rf=radius(norm(G),norm(H),norm(A),k,ds,dx)
 ms=measured(A,GS)
 mw=measured(A+E,GW)
 for actual,limit in [(target,rs),(target,rf),(target,ms),(returned,rw),(returned,mw),(target_ideal,ideal_r)]:
  assert abs(actual-pred)<=limit+1e-13*pred,(f,actual,pred,limit)
 def ck(x,y):
  assert np.isclose(x,float(y),atol=0,rtol=1e-11),(x,y)
 if n==320:
  r=entry[f]
  ck(norm(GS),r['d_stored']);ck(norm(GW),r['d_returned'])
  ck(norm(G),r['v']);ck(norm(A),r['j']);ck(norm(E),r['e'])
  prior=None
 else:
  r=prev[f[:-1]+dict(N='refined',R='base')[f[-1]]]
  ck(norm(GS),r['d']);ck(norm(G),r['v']);ck(norm(D),r['p0']);ck(norm(A),r['j']);ck(norm(E),r['e'])
  prior=radius(v,a,float(r['prior']),k,ds,dx)
 rows.append(dict(id=f,n=n,key=key,prediction=pred,baseline=incoming,ideal=target_ideal,stored=target,returned=returned,rel_s=abs(pred/target-1),rel_w=abs(pred/returned-1),rel0_s=abs(incoming/target-1),rel0_w=abs(incoming/returned-1),ideal_bound=ideal_r,prior_bound=prior,stored_bound=rs,returned_bound=rw,frobenius_bound=rf,stored_weighted=ms,returned_weighted=mw,j_op=j,j_f=norm(A)))
 print(f,*(f'{x:.6g}'for x in [pred,target,returned,abs(pred/target-1),abs(pred/returned-1),abs(incoming/target-1),rs/target,rw/returned,ms/target]),flush=True)
assert len(rows)==22
with open('chi_entry.csv','w')as fo:
 wri=csv.DictWriter(fo,fieldnames=rows[0]);wri.writeheader();wri.writerows(rows)
ss={r['id']:r for r in rows}
for pick in ['old','320']:
 tags=[r['id'][:-1]for r in rows if r['key']=='R' and (r['n']==320)==(pick=='320')]
 for t in ['R','N']+(['Z']if pick=='320' else []):
  r=[ss[c+t]for c in tags]
  for y in ['rel_s','rel_w','rel0_s','rel0_w']:
   q=[item[y]for item in r];print(pick,t,y,min(q),np.median(q),max(q))
  if t=='R':continue
  for br in ['prior_bound','stored_bound','returned_bound','frobenius_bound','stored_weighted','returned_weighted']:
   if br=='prior_bound' and pick=='320':continue
   gap=[ss[c+'R']['prediction']-ss[c+'R'][br]-ss[c+t]['prediction']-ss[c+t][br]for c in tags]
   print(pick,t,br,sum(np.array(gap)>0),min(gap),max(gap))
