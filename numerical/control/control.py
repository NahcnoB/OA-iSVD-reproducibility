"""Offline sensitivity audit on the original 200 columns. See README.md."""
import ctypes as ct,csv,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.linalg import qr as scipy_qr, svdvals
base=Path(sys.argv[1])
ref=Path(sys.argv[2]) if len(sys.argv)>2 else Path('../data')
hi=np.load(ref/'high.npz')
U0=hi['U'];W0=hi['W'];s0=hi['s'];Ulo=hi['Ulo'];n=200
K0=np.array([[int(k) for k in r.split()] for r in (ref/'coefficients.txt').read_text().splitlines()],dtype=object)

w=np.load(base/'wake.npz');X=w['raw'].reshape(n,-1).T;P=w['p_fluct'].reshape(n,-1).T
assert hashlib.sha256(X.T.tobytes()).hexdigest()=='9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179'
lib=ct.CDLL('./apple.dylib')
ptr=lambda x:ct.c_void_p(x.ctypes.data)
def svd(X,k=0):
 x=np.array(X,dtype='d',order='F',copy=True);u=np.empty_like(x);s=np.empty(n);v=np.empty((n,n),order='F')
 assert lib.run_svd(ptr(x),len(x),n,ptr(u),ptr(s),ptr(v),k)==0
 return u,s,v.T
def orth(X,func):
 q=np.array(X,dtype='d',order='F',copy=True);r=np.zeros((n,n),order='F')
 assert func(ptr(q),len(q),n,ptr(r))==0
 return q,r
def stored(name,base=base):
 f=base/(name+'.bin');v=np.fromfile(f,'<f8')
 return v[200:-40000].reshape(200,5700).T,v[:200],v[-40000:].reshape(200,200).T
def coeff(w,s):
 a,b=w.as_integer_ratio();c,d=s.as_integer_ratio();u,v=divmod(a*d*(1<<180),b*c)
 return u+int(2*v>b*c or (2*v==b*c and u%2))
norm=np.linalg.norm
def tri(x):return scipy_qr(x,mode='r',check_finite=False)[0][:x.shape[1]]
def op(a,b):return float(svdvals(tri(a)@tri(b).T,check_finite=False)[0])
ranks=[20,127,128,129,200]
F0=np.load(ref/'F0.npy')
den={r:op(F0[:,:r],U0[:,:r]) for r in ranks}
rows=[]
def compare(name,f,transfer=None,outfile='controls.csv'):
 u,s,w=f
 if name in ('CGS2_DGESDD','DGESVD'):
  with open(name+'.bin','wb') as out:
   for field in (s,u.T,w.T):np.asarray(field,dtype='<f8').tofile(out)
 p=np.sign((u*U0).sum(0));assert p.all()
 u=u*p;w=w*p
 K=np.frompyfunc(coeff,2,1)(w,s[None,:])
 dK=np.ldexp((K-K0).astype(float),-180)
 df=P@dK; f=F0+df; du=(u-U0)-Ulo
 row=dict(name=name,rec=norm((u*s)@w.T-X)/norm(X),smax=np.max(abs((s-s0)/s0)),u128=norm(du[:,127]),w128=norm(w[:,127]-W0[:,127]),rot=U0[:,128]@du[:,127],wrot=W0[:,128]@(w[:,127]-W0[:,127]),W_gram=norm(w.T@w-np.eye(n)),U_gram=norm(u.T@u-np.eye(n)))
 if transfer is not None:row.update(transfer)
 else:row.update(q_err=0,qgram=0)
 for r in ranks:
  t=norm(du[:,:r])/np.sqrt(r)
  a=np.column_stack((df[:,:r],f[:,:r]*t));b=np.column_stack((U0[:,:r],du[:,:r]/t))
  row['e'+str(r)]=op(a,b)/den[r]
 assert row['rec']<1e-12
 rows.append(row)
 print(name, ' '.join('%.5g'%row[k] for k in ['rec','rot','e20','e127','e128','e129','e200']),flush=True)
 with open(outfile,'w') as g:
  a=csv.DictWriter(g,fieldnames=rows[0]);a.writeheader();a.writerows(rows)
 print('',end='')
if __name__=='__main__':
 print('method rec rotation e20 e127 e128 e129 e200')
 batch=svd(X)
 assert all(x.tobytes()==y.tobytes() for x,y in zip(batch,stored('batch')))
 print('batch original exactly reproduced')
 compare('batch',batch)
 compare('OA',stored('oa')); compare('H',stored('explicit'))
 compare('DGESVD',svd(X,1))
 for key,func in [('HH',lib.run_qr),('CGS2',lib.cgs2)]:
  q,r=orth(X,func);transfer={'q_err':norm(q@r-X)/norm(X),'qgram':norm(q.T@q-np.eye(n))}
  for k in range(2):
   z,s,w=svd(r,k);compare(key+('_DGESVD' if k else '_DGESDD'),(q@z,s,w),transfer)
   if key=='HH' and k==0:
    print('same temporal factor',np.array_equal(batch[2],w),'same singular values',np.array_equal(batch[1],s))
 idx=np.arange(len(X));tdx=np.arange(n)
 def order(key,i,j):
  u,s,w=svd(X[i,:][:,j]);compare(key,(u[np.argsort(i)],s,w[np.argsort(j)]))
 order('reverse_rows',idx[::-1],tdx);order('reverse_columns',idx,tdx[::-1])
 for k in range(8):order('random_rows_'+str(k),np.random.default_rng(1226+k).permutation(len(X)),tdx)
 for k in range(8):order('random_cols_'+str(k),idx,np.random.default_rng(1226+k).permutation(n))
