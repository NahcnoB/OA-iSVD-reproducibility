"""Basis-invariant velocity-to-pressure operator comparisons. See downstream.py."""
from downstream import load,gram,U0,s0,W0,F0,n,norm,P,np,csv
def norms(A,B):
 # ||A B'|| from thin QR, without allocating pressure x velocity products.
 C=np.linalg.qr(A,mode='r')@np.linalg.qr(B,mode='r').T
 return np.array([norm(C),norm(C,2)])
def gap(F,U,F0,U0):
 return norms(np.column_stack((F-F0,F)),np.column_stack((U0,U-U0)))
rows=[]
for m in ('forced','explicit','oa','batch'):
 s,U,W=load(m)
 sg=np.sign((U*U0).sum(0));W*=sg;U*=sg
 G=gram(W)
 F=P@W/s
 Fd=P@np.linalg.solve(W.T,np.eye(n))/s
 D=P@np.linalg.solve(W.T,G)/s
 A=(P@W)@G/s
 gu=norm(U.T@U-np.eye(n),2);gw=norm(G,2)
 for name,j in {'all':slice(0,n),'head6':slice(0,6),'rest':slice(6,n),'half':slice(100,n)}.items():
  n0=norms(F0[:,j],U0[:,j]); nf=norms(F[:,j],U[:,j])
  delta=gap(F[:,j],U[:,j],F0[:,j],U0[:,j])
  ddual=gap(Fd[:,j],U[:,j],F0[:,j],U0[:,j])
  est=norms(A[:,j],U[:,j])
  exact=norms(D[:,j],U[:,j])
  # difference to batch after taking out the predicted effect
  rem=gap((F-A)[:,j],U[:,j],F0[:,j],U0[:,j])
  scale=norm(P,2)*np.sqrt((1+gu)/(1-gw))
  rhs=scale*np.array([norm((G@G)[:,j]/s[j],k) for k in ('fro',2)])
  assert np.all(abs(est-exact)<=rhs+2e-12*exact)
  for p,label in enumerate(('F','op')):
   d=dict(method=m,block=name,norm=label,batch_norm=n0[p],discrepancy=delta[p]/n0[p],dual=ddual[p]/n0[p],indicator=est[p]/nf[p],exact_shift=exact[p]/nf[p],bound=rhs[p]/nf[p],after_first=rem[p]/n0[p])
   rows.append(d);print(m,name,label,*('%.6g'%x for x in list(d.values())[3:]))
with open('map.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
