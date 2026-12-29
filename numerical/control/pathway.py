"""Offline factor attribution on the actual OA and H outputs."""
from pathlib import Path
import sys
from projection import *
import projection
records=[]
for key,k,stored_name in [('OA',68,'oa'),('H',32,'explicit')]:
 Q=np.fromfile(key+'_basis.bin',dtype='<f8').reshape(n,-1).T
 R=np.fromfile(key+'_coordinates.bin',dtype='<f8').reshape(n,n).T
 u,s,w=stored(stored_name)
 assert Path(key+'_check.bin').read_bytes()==(base/(stored_name+'.bin')).read_bytes()
 records.extend(audit(R,s,w,key+'_formed'))
 transfer={'q_err':norm(Q@R-X)/norm(X),'qgram':norm(Q.T@Q-np.eye(n))}
 z,sq,wq=svd(R)
 compare(key+'_formed_DGESDD',(Q@z,sq,wq),transfer,outfile="reduced.csv")
 records.extend(audit(R,sq,wq,key+'_formed_DGESDD'))
 ss=np.fromfile(key+'_ss.bin',dtype='<f8')
 vv=np.fromfile(key+'_vv.bin',dtype='<f8').reshape(k,k).T
 assert np.array_equal(ss[:,None]*vv.T,R[:k,:k])
 Z=integers(R)<<B
 Z[:k,:k]=integers(ss)[:,None]*integers(vv).T
 a=chunks(Z,266)
 RH=integer_gemm([v.T for v in a],a)
 old=G.copy();G=G<<(2*B)
 # recompute G and R with 220 fraction bits, and use the same scale for the output vectors.
 projection.B=2*B;projection.G=G
 records.extend(audit(RH,s,w,key+'_exactprefix'))
 G=old;projection.B=B;projection.G=old
with open('pathway.csv','w') as g:
 a=csv.DictWriter(g,fieldnames=records[0]);a.writeheader();a.writerows(records)
