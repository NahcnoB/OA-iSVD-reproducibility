import numpy as np, scipy.linalg as la, csv
from pathlib import Path
root=Path(__file__).parent
m=np.load(root/'plate_data/piv.npz')
t=np.fromfile(root/'../rev3/data/P.bin',dtype='<f8').reshape(512,4260)
A=t[:,2130:];Y=A-A.mean(0)
x,y=m['x'],m['y']; bins=None
rows=[]
for k in 'RBHNZ':
 if k=='B':U,s,Q=la.svd(t.T,lapack_driver='gesdd',full_matrices=False);W=Q.T
 else:
  fil=lambda name:np.fromfile(root/f'field/raw/P{k}512{name}',dtype='<f8')
  U=fil('U').reshape(512,-1).T;s=fil('S');W=fil('W').reshape(512,-1).T
 a=W[:,1:3]*s[1:3];b=U[2130:,1:3]
 if b[np.argmax(abs(b[:,0])),0]<0:b[:,0]*=-1;a[:,0]*=-1
 a-=a.mean(0)
 if (a[:-1,0]*a[1:,1]-a[:-1,1]*a[1:,0]).sum()<0:b[:,1]*=-1;a[:,1]*=-1
 i=np.rint(np.arctan2(*(a/np.linalg.norm(a,axis=0))[:,::-1].T)*4/np.pi).astype(int)%8
 if bins is None:bins=i
 print(k,(bins!=i).sum())
 assert np.array_equal(bins,i)
 pair=(a@b.T)
 q=np.stack([pair[i==j].mean(0) for j in range(8)])
 z=np.stack([Y[i==j].mean(0) for j in range(8)])
 assert np.allclose(m['vel'][:,1].reshape(8,-1),q,atol=1e-10,rtol=0)
 print('relative residual full vs phase bins',np.linalg.norm(Y-pair)/np.linalg.norm(Y),np.linalg.norm(z-q)/np.linalg.norm(z))
 for j in range(8):
  for label,f in [('measured',z),('pair',q)]:
   l,h=np.unravel_index(np.argmax(f[j]),(30,71));rows.append(dict(branch=k,label=label,degrees=j*45,count=int((i==j).sum()),x=x[h],y=y[l],peak=f[j].max()))
   if k=='R' and j in [0,2]:print(rows[-1])
with open(root/'phase.csv','w')as file:
 w=csv.DictWriter(file,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
