"""Split the represented and returned Gram defects by the recorded update operations."""
from pathlib import Path
import csv,os,sys,ctypes
os.chdir(Path(__file__).resolve().parent)
if sys.platform=='darwin':assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
import numpy as np
from numpy.linalg import norm
rd=lambda p:list(csv.DictReader(open(p)))
def save(name,data):
 with open(name,'w')as f:
  w=csv.DictWriter(f,fieldnames=data[0].keys());w.writeheader();w.writerows(data)
ref={int(t['n']):t for t in rd('../../rev2/analysis/local.csv') if t['case']=='Craw'}
S=rd('trace.csv');assert len(S)==len(ref)==168
f=open('tmp.bin','rb')
def read(n):return np.fromfile(f,count=n*n).reshape(n,n,order='F')
G=read(32);V=read(32)
comp=dict(V=V,init=G-V,Q=np.zeros_like(G),L=np.zeros_like(G),J=np.zeros_like(G),p=np.zeros_like(G),square=np.zeros_like(G))
rows=[];split=[]
for n,t in enumerate(S,33):
 assert int(t['n'])==n and t['probe']==ref[n]['probe']
 for a,b in zip(['delta','w','r','e'],['delta','omega','r','e']):
  assert abs(float(t[a])/float(ref[n][b])-1)<1e-11,(n,a,t[a],ref[n][b])
 Q,QG,X,L,J,P,G,W=[read(n) for _ in range(8)]
 R=L+J+P
 for k,v in comp.items():
  comp[k]=(Q[:-1,:].T@v)@Q[:-1,:]
 comp['Q']+=QG
 for k,v in zip(['L','J','p'],[L,J,P]):
  A=X.T@v;comp[k]+=A+A.T
 comp['square']+=R.T@R
 closure=norm(sum(comp.values())-G)/norm(G)
 assert closure<5e-11
 assert abs(norm(W)/float(t['delta'])-1)<2e-12
 allC=dict(**comp,output=W-G)
 peak=np.unravel_index(np.argmax(np.triu(abs(W),1)),W.shape)
 nums=dict(n=n,rJ=norm(J),rL=norm(L),rp=norm(P),r=norm(R),rel=closure,dW=norm(W),dS=norm(G),j_resid=norm(W-comp['J'])/norm(W),j_stored=norm(G-comp['J'])/norm(G),i=peak[0]+1,j=peak[1]+1,max_W=W[peak])
 for label,sig in (('j',('J',)),('both',('J','p'))):
  h=norm(sum(allC[k]for k in sig));c=sum(norm(a)for k,a in allC.items()if k not in sig)
  nums[label+'_low']=max(0,h-c);nums[label+'_high']=h+c
  assert h-c <= norm(W) <= h+c
 rows.append(nums)
 for k,v in allC.items():
  split.append(dict(n=n,term=k,norm=norm(v),norm_ratio=norm(v)/norm(W),aligned=np.sum(W*v)/np.sum(W*W),pair=v[peak],pair_ratio=v[peak]/W[peak]))
assert f.read()==b''
assert set((rows[-1]['i'],rows[-1]['j']))=={2,114}
save('sources.csv',split);save('ledger.csv',rows)
print('replays',len(S),'split check',max(float(t['splitcheck'])for t in S))
for desc,arr in [('relative closure',[t['rel']for t in rows]),('insertion J norm over L+p norm sum',[t['rJ']/(t['rL']+t['rp'])for t in rows]),('J residual / returned Gram',[t['j_resid'] for t in rows]),('J residual / represented Gram',[t['j_stored']for t in rows])]:
 print(desc,min(arr),np.median(arr),max(arr),arr[-1])
print('crossing',next(t['n']for t,r in zip(rows,split[4::8])if r['norm']>1e-11))
print('crossing disagreement count',sum((t['dW']>1e-11)!=(r['norm']>1e-11)for t,r in zip(rows,split[4::8])))
print('last',rows[-1])
for x in split[-8:]:print(x['term'],*(f'{a:.7g}' for a in list(x.values())[2:]))
prs=rd('../pressure/pressure.csv')
for k in 'RN':
 z=[t for t in prs if t['method']==k]
 for m in ['actualS','actualW','chiW']:
  h='actualEstimate'if m.startswith('actual') else 'chiEstimate'
  y=[abs(float(t[h])/float(t[m])-1)*100 for t in z]
  print(k,m,'median and max percent',np.median(y),max(y))
for m in ['actualEstimate','actualW','actualS']:
 D={(int(t['n']),t['method']):float(t[m]) for t in prs}
 print(m, [round(D[n,'N']/D[n,'R'],5)for n in range(80,201,20)])
np.savez("last.npz",**allC)

for sig in ['j','both']:
 print(sig,'pass',sum(a[sig+'_high']<=1e-11 for a in rows),'fail',sum(a[sig+'_low']>1e-11 for a in rows),'indeterminate',[a['n']for a in rows if a[sig+'_low']<=1e-11<a[sig+'_high']])
