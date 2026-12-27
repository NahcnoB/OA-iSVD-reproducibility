import os,subprocess,csv,io
from pathlib import Path
for k in 'VECLIB_MAXIMUM_THREADS OMP_NUM_THREADS OMP_THREAD_LIMIT OPENBLAS_NUM_THREADS'.split():os.environ[k]='1'
os.chdir(Path(__file__).resolve().parent)
r=list(csv.DictReader(open('verification/cross_audit.csv')))
with open('verification/demo.txt','w')as f:
 for g,m in [('P',4260),('V',8192),('C',5700)]:
  for i,s in enumerate(['12432314','23143421','34214132','41321243'],1):
   case=g+str(i);n=200 if g=='C'else 512
   qs=([q for q in s[:4]for _ in range(36)]+['3']*24 if n==200 else [q for q in s for _ in range(60)])
   a=subprocess.check_output(['./oa','../cross/inputs/'+g+'.bin',str(m),str(n),'OA',','.join(qs)],text=True)
   x=list(csv.DictReader(io.StringIO(a)))
   y=[b for b in r if b['case']==case and b['key']=='plain']
   assert len(x)==len(y)and all(u['n']==w['n'] and u['state']==w['path']and u['probe']==w['probe'] and float(u['gram'])==float(w['v'])for u,w in zip(x,y)),case
   print(case,len(x),'matched state, index, right defect and output probe',file=f,flush=True)
