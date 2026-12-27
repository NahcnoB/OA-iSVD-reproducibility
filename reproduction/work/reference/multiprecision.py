"""Independent 70-decimal-digit symmetric eigensolution of exact integer Gram matrix."""
from pathlib import Path
import csv,sys
import mpmath as mp
mp.mp.dps=70
with open('gram.txt') as f:
 exponent,M=map(int,f.readline().split())
 rows=[[int(v)for v in f.readline().split()]for _ in range(M)]
assert all(len(r)==j+1 for j,r in enumerate(rows))
scale=mp.mpf(2)**exponent
items=[int(s)for s in sys.argv[1:]] or [128,200]
with open('multiprecision.csv','w',newline='') as g:
 out=csv.writer(g)
 out.writerow(['n','i','mpmath_sigma','rel_to_dd64','mismatch_binary64'])
 for n in items:
  matrix=mp.matrix(n,n)
  for i in range(n):
   for j in range(i+1):matrix[i,j]=matrix[j,i]=scale*rows[i][j]
  vals=mp.eigsy(matrix,eigvals_only=True)
  with open('checkpoint.csv') as f:
   ref={int(r['i']):float(r['sigma'])for r in csv.DictReader(f)if int(r['n'])==n}
  assert len(ref)==n
  for i in range(1,n+1):
   exact=mp.sqrt(vals[n-i]); d=abs(mp.mpf(ref[i])-exact)/exact
   out.writerow([n,i,mp.nstr(exact,55),mp.nstr(d,15),int(float(exact)!=ref[i])])
  g.flush();print('mpmath checked',n,flush=True)
