from pathlib import Path
import csv, json, os
import numpy as np
import scipy.linalg as la
from scipy.fft import fft2,ifft2,fftfreq
os.chdir(Path(__file__).resolve().parent)
norm=np.linalg.norm
def fields(c):return np.fromfile('../../rev3/data/'+c+'.bin','<f8').reshape(512,-1).T
def read(c,k,n):
 f=f'raw/{c}{k}{n}'
 return (np.fromfile(f+'U','<f8').reshape((n if n==512 else 6),-1).T,np.fromfile(f+'S','<f8'),np.fromfile(f+'W','<f8').reshape(n,n).T)
def top(s,t):
 return int(1+np.searchsorted(np.cumsum(s*s)/np.dot(s,s),t))
def curl(X):
 a=X.T.reshape(-1,2,64,64)
 f=fftfreq(64,1/64);f[32]=0.
 return ifft2(1j*(f[None,None,:]*fft2(a[:,1])-f[None,:,None]*fft2(a[:,0]))).real.reshape(len(a),-1).T
def pairbin(a):
 h=np.hanning(len(a))
 psd=abs(np.fft.rfft(h[:,None]*(a-a.mean(0)),axis=0))**2
 return int(np.argmax(psd[1:].sum(axis=1))+1)
t=list(csv.DictReader(open('../../rev3/verification/check.csv')))
ix=lambda r:(r['case'],r['key'],int(r['n']))
stored={ix(r):r for r in t if r['q']=='4' and r['emit']=='1'}
observed={ix(r):r['probe']for r in csv.DictReader(open('probe.csv'))}
assert len(observed)==384 and observed=={a:r['probe']for a,r in stored.items()}
print('384 probes matched.')
trajectory=[];end={};cam={}
for c in 'PV':
 X=fields(c)
 for n in range(324,513,4):
  q={}
  for k in 'HRNZ':
   U,s,W=read(c,k,n)
   a=W[:,:6]*s[:6]
   q[k]=dict(band=pairbin(a[:,1:3]),r90=top(s,.9),r99=top(s,.99),e6=s[:6]@s[:6]/(s@s),f=U[:,:6]@a[-1],G=float(stored[c,k,n]['v']),kappa=s[0]/s[-1])
   assert q[k]['G']<=1e-11
  for k in q:
   v=q[k]
   trajectory.append(dict(c=c,n=n,k=k,band=v['band'],rank90=v['r90'],rank99=v['r99'],e6=v['e6'],diff6=norm(v['f']-q['R']['f'])/norm(X[:,n-1]),eV=v['G'],kappa=v['kappa']))
 U0,s0,Vh=la.svd(X,full_matrices=False,lapack_driver='gesdd')
 var=s0@s0
 print(c,'energy, ranks',s0[:6]@s0[:6]/var,top(s0,.9),top(s0,.99))
 omega=curl(X) if c=='V' else None
 ref={}
 for k in 'BHRNZ':
  if k=='B':U,s,W=U0,s0,Vh.T
  else:U,s,W=read(c,k,512)
  G=np.fromfile('raw/'+c+k+'512G','<f8').reshape(512,512) if k!='B' else W.T@W-np.eye(512)
  assert np.allclose(W.T@W-np.eye(512),G,atol=3e-15,rtol=0)
  y=s*W
  res={}
  e6=s[:6]@s[:6]/(s@s)
  res.update(G=norm(G),energy6=e6,kappa=s[0]/s[-1],Ecov=norm((s[:,None]*G)*s)/norm(s*s),recoverpeak=np.max(norm(X@W/s-U,axis=0)),recoverF=norm(X@W/s-U)/norm(U),amp=norm(s[:,None]*G/s),rec=norm((U*s)@W.T-X)/norm(X))
  if c=='V':
   CU=curl(U)
   ew=np.sum((CU*s)**2,axis=0); es=np.cumsum(ew)/ew.sum()
   res.update(r90curl=int(np.searchsorted(es,.9)+1),r99curl=int(np.searchsorted(es,.99)+1),Cenergy=float(np.sum(((CU*s).T@(CU*s))*G)/ew.sum()))
   assert abs(ew.sum()/np.sum(omega**2)-1)<1e-12
  else:
   a=y[:,1:3]
   res.update(peak=pairbin(a)*3000/512,pair_energy=s[1:3]@s[1:3]/(s@s),p1=s[0]**2/(s@s),p2=s[1]**2/(s@s),p3=s[2]**2/(s@s))
  ranks=[6,top(s0,.9),top(s0,.99)]
  if c=='V':ranks.append(res['r90curl'])
  else:ranks+=[1,3]
  for r in sorted(set(ranks)):
   Xr=U[:,:r]@y[:,:r].T
   if k=='B': ref[r]=Xr
   d=dict(vres=norm(Xr-X)/norm(X),vdisc=norm(Xr-ref[r])/norm(X),vret=s[:r]@s[:r]/var)
   if c=='V':
    wr=CU[:,:r]@y[:,:r].T
    d.update(wres=norm(wr-omega)/norm(omega),wdisc=norm(wr-curl(ref[r]))/norm(omega),wret=es[r-1])
   res[str(r)]=d
  end[c+k]=res
  if k=='R':
   if c=='V':
    cam['Vraw']=omega[:,-1].reshape(64,64)
    cam['Vvel']=X[:,-1].reshape(2,64,64)
    for r in ranks:
     cam['Vw'+str(r)]=(CU[:,:r]@y[-1,:r]).reshape(64,64)
     cam['Vvel'+str(r)]=(U[:,:r]@y[-1,:r]).reshape(2,64,64)
    cam['Venv']=es;cam['Veng']=np.cumsum(s**2)/var
   if c=='P':
    cam['Praw']=X[:,-1].reshape(2,30,71)
    # Contributions of the pair, with sign and pair orientation cancelling.
    for r in [1,3,6,215]:cam['Pvel'+str(r)]=(U[:,:r]@y[-1,:r]).reshape(2,30,71)
    cam['Ppair']=(U[:,1:3]@y[-1,1:3]).reshape(2,30,71)
    cam['Pamp']=a
    cam['PU']=U[:,1:3]
  print(c,k,'gram, cov, peak, e6 vs batch',*[f'{t:.3g}' for t in (res['G'],res['Ecov'],res['recoverpeak'],res['6']['vdisc'])])
 sel=[i for i in trajectory if i['c']==c]
 for f in (['band']if c=='P' else [])+['rank90','rank99']:
  print(c,f,'disagreed',sum(len({i[f]for i in sel if i['n']==n})>1 for n in range(324,513,4)))
 for k in 'HNZ':
  print(c,k,'max diff6 to R',max(i['diff6']for i in sel if i['k']==k))
with open('paths.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=trajectory[0]);w.writeheader();w.writerows(trajectory)
Path('end.json').write_text(json.dumps(end,indent=2))
np.savez_compressed('contour.npz',**cam)
