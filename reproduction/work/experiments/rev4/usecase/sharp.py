"""Pressure-free, time-centered worst-case transfer norms for archived velocity factors."""
from downstream import load,gram,U0,s0,W0,F0,n,norm,P,np,csv
from scipy.linalg import svd
rows=[]
H=np.eye(n)-np.ones((n,n))/n
assert norm(P@H-P)<1e-13*norm(P)
p=norm(P,2)
for name in ['forced','explicit','oa','batch']:
 s,U,W=load(name)
 G=gram(W);d=norm(G,2)
 Y=np.linalg.solve(W.T,G)/s
 A=W@G/s
 for block,J in {'all':slice(None),'head6':slice(0,6),'rest':slice(6,None),'half':slice(100,None)}.items():
  Q,R=np.linalg.qr(U[:,J],mode='reduced')
  L=H@Y[:,J]@R.T; L0=H@A[:,J]@R.T
  u,z,vt=svd(L,full_matrices=False)
  gain=z[0]
  # Worst case pressure P_ext=b u.T, b any centered unit spatial vector.
  # Evaluate directly for a unit velocity x=Q v.
  assert abs(np.mean(u[:,0])) < 1.e-14
  attained=abs(u[:,0]@Y[:,J]@(U[:,J].T@(Q@vt[0])))
  assert abs(attained/gain-1)<1.e-12
  actual=norm(P@L,2)
  assert actual<=(1+1.e-12)*gain*p
  rough=norm((G@G)[:,J]/s[J],2)*norm(R,2)/np.sqrt(1-d)
  assert norm(L-L0,2)<=rough+gain*1e-12
  Z=H@Y[:,J]
  fscale=norm(Z,2)
  rows.append(dict(response_scaled=s[0]*fscale,response_ratio=norm(P@Z,2)/(p*fscale),map_scaled=s[0]*gain,method=name,block=block,time_centered_gain=gain,first_gain=norm(L0,2),remainder=rough,attained=attained,arbitrary_gain=norm(Y[:,J]@R.T,2),pressure_norm=p,actual_norm=actual,actual_to_limit=actual/(gain*p)))
  print(name,block,*('%.6g'%x for x in list(rows[-1].values())[5:]))
with open('sharp.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
