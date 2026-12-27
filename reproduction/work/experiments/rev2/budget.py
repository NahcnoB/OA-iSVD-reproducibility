import math,statistics,csv
from pathlib import Path
base=Path(__file__).resolve().parent/'analysis'
read=lambda p:list(csv.DictReader(open(p)))
r=read(base/'local.csv')
orig=read(base/'../../paper/verification/replay.csv')
def phi(x):return x/(1+math.sqrt(1+x))
def inv(x):return x*(2+x)
out=[];prev=''
assert len(r)==len(orig)==528
for x,y in zip(r,orig):
 assert (x['case'],x['n'],x['probe'])==(y['case'],y['n'],y['probe'])
 c=x['case']; g=lambda k:float(x[k])
 if prev!=c:
  lo=max(0,phi(g('start'))-g('conv'));hi=phi(g('start'))+g('conv');prev=c
  assert inv(lo)<=g('base')<=inv(hi)
 om=g('omega')
 eta=om/(1+math.sqrt(1-om))
 lo=max(0,lo-(1+lo)*eta-g('r'))
 hi+=(1+hi)*eta+g('r')
 assert inv(lo)<=g('d')<=inv(hi)
 l=inv(max(0,lo-g('e')));u=inv(hi+g('e'))
 assert l<=g('delta')<=u and abs(g('delta')/float(y['delta'])-1)<1e-12
 out.append({**x,'lower':l,'upper':u,'statehi':inv(hi),'ratio':u/g('delta'),'B1':float(y['bound']),'B1_over_new':float(y['bound'])/u,'state_ratio':inv(hi)/g('d')})
with open(base/'interval.csv','w') as f:
 w=csv.DictWriter(f,out[0].keys());w.writeheader();w.writerows(out)
for c in ['ctrl','Craw','P1','V1','P3','P4','V3','V4']:
 t=[x for x in out if x['case']==c or (c=='ctrl' and x['case']!='Craw')]
 print(c,len(t),'npass upper, d, B1, lower',*[sum(float(x[key])<=1e-11 for x in t) for key in ('upper','delta','B1','lower')], 'upper max %.5g'%max(x['upper'] for x in t),'medians upper/delta,B1/upper,Ustate/d',*['%.5g'%statistics.median(x[k] for x in t)for k in ('ratio','B1_over_new','state_ratio')], 'max omega %.5g'%max(float(x['omega']) for x in t),'tighter',sum(x['B1']>=x['upper'] for x in t))
