from pathlib import Path
import os, csv,json
import numpy as np
from numpy.linalg import norm
os.chdir(Path(__file__).resolve().parent)
D=Path('plate_data');D.mkdir(exist_ok=True)
z=np.load('field/contour.npz')
import zipfile
with zipfile.ZipFile(os.environ['PIV']) as z0:
 with z0.open('MESH.dat') as fp: mesh=np.loadtxt(fp,skiprows=1).reshape(30,71,2)
x,y=mesh[0,:,0],mesh[:,0,1]
X=np.fromfile('../rev3/data/P.bin','<f8').reshape(512,2,30,71)[:,1]
# Centered amplitudes of modes 2 and 3. Sign choices are only phase conventions.
A=z['Pamp'].copy();u=z['PU'][2130:,:].copy()
if u[abs(u[:,0]).argmax(),0]<0:u[:,0]*=-1;A[:,0]*=-1
A-=A.mean(0)
if np.sum(A[:-1,0]*A[1:,1]-A[:-1,1]*A[1:,0])<0:u[:,1]*=-1;A[:,1]*=-1
p=A[:,0]/norm(A[:,0])+1j*A[:,1]/norm(A[:,1])
bins=(np.rint(np.angle(p)*4/np.pi).astype(int)%8)
print('phase bin counts',np.bincount(bins))
comb=np.stack([X-X.mean(0),(A@u.T).reshape(X.shape)])
avg=np.stack([comb[:,bins==i].mean(axis=1)for i in range(8)])
f=np.stack((avg[:,0],avg[:,1],avg[:,0]-avg[:,1]),axis=1)
print('PIV minmax pair',f.min(),f.max(),'residual',norm(f[:,2])/norm(f[:,0]))
np.savez(D/'piv.npz',x=x,y=y,vel=f,count=np.bincount(bins))
v={r:z['Vw'+str(r)]for r in (6,260,328)}
print('Enstrophy at k',[(k,z['Veng'][k-1],z['Venv'][k-1],norm(v[k]-z['Vraw'])/norm(z['Vraw']))for k in v])
np.savez(D/'vortex.npz',omega=np.stack([z['Vraw']]+list(v.values())),vel=z['Veng'],ens=z['Venv'])
t=np.load('cfd/wake.npz')
g=t['forced_G'];s=t['forced_s']
v=t['forced_E114'][1]*1e6
pred=(t['forced_component_1']+t['forced_component_2'])[1]*1e6
print('V114',v.min(),v.max(),pred.min(),pred.max(),norm(v-pred)/norm(v))
a=t['forced_fluct_p114']-t['batch_fluct_p114'];b=t['forced_fluct_p114']-t['forced_fluct_pdual114']
print('Cf pressure',a.min(),a.max(),b.min(),b.max(),norm(a-b)/norm(a))
r=list(csv.DictReader(open('cfd/per_mode.csv')))
Y=np.stack([np.array([float(row['back'])for row in r if row['method']==k])for k in ('forced','oa','explicit')])
assert Y.shape==(3,200)
print('range of cross-products',Y.min(),Y.max())
np.savez(D/'wake.npz',x=t['x'],y=t['y'],V=np.stack([v,pred]),P=np.stack([a,b])*1e6,Y=Y,leak=t['forced_leak_per_mode'],forced_dual=np.array([float(rw['dual'])for rw in r if rw['method']=='forced']))
h=list(csv.DictReader(open('../../../publicplots/data/history.csv')))
same=[row for row in h if row['series']=='cross' and row['case'] in ['P4','V4']and int(row['n'])<=92]
print('same path',len(same),sum(row['v_OA']==row['v_R']for row in same),{row['series'] for row in h})
time=list(csv.DictReader(open('../rev3/verification/attempt.csv')))
for c in 'PV':
 for q in ['4','12']:
  a,b=[np.array([float(r['entry'])for r in time if (r['case'],r['q'],r['key'])==(c,q,k)])for k in 'NR']
  print(c,q,'additional entry milliseconds',(a-b).mean()*1000,(a>b).sum())
