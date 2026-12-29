"""Probe map errors along the first 200 spatial reference modes. Units are fractions of the spectral norm of the error."""
import numpy as np, csv
u=np.load('ref_tmp.npz');U0=u['U0'];F0=u['F0']
rel={(r['key'],int(r['r'])):float(r['numerator']) for r in csv.DictReader(open('audit_all.csv'))}
rows=[]
for method in ['batch','oa','H']:
 a=np.load(method+'_tmp.npz');dU=a['dU'];dF=a['dF'];F=F0+dF;U=a['U']
 Vd=dU.T@U0;V0=U0.T@U0
 E=np.zeros((len(F),200))
 for i in range(200):
  E+=np.outer(F[:,i],Vd[i])+np.outer(dF[:,i],V0[i])
  r=i+1; denom=rel[method,r]; y=np.linalg.norm(E,axis=0)/denom
  assert 0<=y.max()<=1+5e-13
  outside=y[i+1:]
  rows.append(dict(method=method,r=r,top_direction=y.argmax()+1,top_ratio=y.max(),inside_max=y[:r].max(),outside_max=(outside.max() if len(outside) else 0),next=(y[r] if r<200 else 0),last=y[i],u128=y[127],u129=y[128]))
  if r in [34,42,109,127,128,129,200]:
   print(method,r,'top direction and fraction',y.argmax()+1,y.max(),'next fraction',rows[-1]['next'],'u128,u129',y[127],y[128])
with open('directions_probe.csv','w')as f:
 a=csv.DictWriter(f,fieldnames=rows[0].keys());a.writeheader();a.writerows(rows)
