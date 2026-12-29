"""All consecutive right singular projections using signed exact Gram residuals."""
from pathlib import Path
import csv
from projection import *
import projection
pairs=list(zip(range(1,200),range(2,201)))
records=[]
for key,fn in [('HH',lib.run_qr),('CGS2',lib.cgs2)]:
 q,z=orth(X,fn)
 t,s,w=svd(z)
 records.extend(projection.audit(z,s,w,key,pairs))
for key,k,alias in [('OA',68,'oa'),('H',32,'explicit')]:
 R=np.fromfile(key+'_coordinates.bin',dtype='<f8').reshape(n,n).T
 u,s,w=stored(alias)
 assert Path(key+'_check.bin').read_bytes()==(base/(alias+'.bin')).read_bytes()
 ss=np.fromfile(key+'_ss.bin',dtype='<f8')
 vv=np.fromfile(key+'_vv.bin',dtype='<f8').reshape(k,k).T
 assert np.array_equal(ss[:,None]*vv.T,R[:k,:k])
 Z=integers(R)<<B
 Z[:k,:k]=integers(ss)[:,None]*integers(vv).T
 a=chunks(Z,266)
 RH=integer_gemm([v.T for v in a],a)
 projection.B=2*B;projection.G=G<<(2*B)
 records.extend(projection.audit(RH,s,w,key,pairs))
 projection.B=B;projection.G=G
with open('adjacent.csv','w') as g:
 a=csv.DictWriter(g,fieldnames=records[0]);a.writeheader();a.writerows(records)
for key in ('HH','OA','H','CGS2'):
 t=np.array([[r[k] for k in ['projection','from_R','from_spectral']] for r in records if r['key']==key])
 print(key,'formation exceeds spectral in',sum(abs(t[:,1])>abs(t[:,2])),'median abs terms',np.median(abs(t),axis=0))
 if key=='HH':ref0=t
 else:print(key,'lower in',np.sum(abs(t)<abs(ref0),axis=0))
