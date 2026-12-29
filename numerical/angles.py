"""Sines of largest principal angles, with accurate subtraction of the reference."""
import numpy as np, csv,sys
from pathlib import Path
from scipy.linalg import qr,solve_triangular,svdvals,subspace_angles
d=Path(sys.argv[1] if len(sys.argv)>1 else 'data')
ref=np.load(d/'high.npz')
rows=[]
for key in ['batch','oa','H','CGS2_DGESDD','OA_redone','H_redone']:
 z=np.load(d/(key+'.npz'))
 for left,right in [(128,128),(129,129),(128,129),(127,129),(1,127),(1,128),(1,129)]:
  row={'method':key,'first':left,'last':right}
  for m in ['U','W']:
   k=np.s_[:,left-1:right]
   N=ref[m][k];A=z[m][k];D=z['d'+m][k]
   Q=qr(N,mode='economic')[0]; R=qr(A,mode='economic')[1]
   T=solve_triangular(R.T,D.T,lower=True).T
   L=T-Q@(Q.T@T)
   s=svdvals(L)[0]
   row['sin_max_'+m]=s
   if left>1:
    safe=np.sin(subspace_angles(N,A)[0])
    assert abs(s-safe)<1e-14
  rows.append(row)
with open('angles.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
