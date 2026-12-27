from pathlib import Path
import numpy as np,csv,math,json
from decimal import Decimal as D,localcontext
p=Path(__file__).resolve().parent/'verification'
def rd(f):return list(csv.DictReader(open(p/(f+'.csv'))))
e=rd('extension');a=rd('replay');t=rd('matched')
def ar(g,k):return np.array([float(x[k])for x in g])
assert len(e)==129 and e[0]['probe']==next(x['probe']for x in a if x['case']=='P1'and x['n']=='512')
assert all(r['route']==('H'if int(r['n'])>=541 else 'R')and (int(r['n'])>=541)==bool(int(r['locked']))for r in e)
assert sum(ar(e,'repairs'))==1 and next(int(x['n'])for x in e if float(x['hbefore'])>2e-12)==541
ext=dict(entries=len(e)-1,trigger=e[29],previous=e[28],last=e[-1])
for prefix in ['raw','policy']:
 emitted=[x for x in e[1:]if int(x['emit'])]
 assert len(emitted)==32
 ext[prefix]={k:max(ar(emitted,prefix+'_'+k)) for k in ['x','sigma','left','delta','top']}
 ext[prefix]['peak_all']=max(ar(e[1:],prefix+'_delta'))
for k in ('trigger','previous','last'):ext[k]={j:x for j,x in ext[k].items()if x!='nan'}
ext['matched']=dict(small=sum(ar(t,'ratio')<.5),large=sum(ar(t,'ratio')>2),maxdiff=max(ar(t,'rel_k')),minratio=min(ar(t,'ratio')),maxratio=max(ar(t,'ratio')))
out=[]
for x in a:
 h=float(x['h']);den=float(x['den']);delta=float(x['delta'])
 b=lambda y:h*y*(1+h*y/4)
 signed=b((float(x.get('carrynorm',x['F']))+float(x['E']))/den)
 directional=b(float(x['scaled_diff']))
 assert delta<=directional<=signed<=float(x['bound'])
 out.append(dict(case=x['case'],n=x['n'],h=h,delta=delta,triangle=x['bound'],signed=signed,directional=directional))
with (p/'bounds.csv').open('w')as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
for tag,m in [('accepted',False),('forced',True)]:
 z=[r for r in out if (r['case']=='Craw')==m]
 ext[tag]={k:dict(count=sum(ar(z,k)<=1e-11),maximum=max(ar(z,k)),slack=np.median(ar(z,k)/ar(z,'delta')))for k in ['triangle','signed','directional','delta']}
if 'entryorth'in a[0]:
 ext['carry']={k:max(ar(a,k))for k in ('entryorth','carryerr','Orth','Porth','Qorth')}
 ext['carry']['diff']=max(abs(ar(a,'identity')-ar(a,'delta')))
 assert max(ext['carry'].values())<1e-24
with localcontext()as ctx:
 ctx.prec=60
 # 64 disjoint two-mode blocks. Here the largest singular value is one
 # and the smallest is (65/128)/64. Each entry is computed before rounding.
 t=3*D(2)**-47
 a=(t/64)**2
 b=(D(1)/64-64)*t
 c=(64*t)**2
 val=(64*(a*a+2*b*b+c*c)).sqrt()
 h=D(2)**-52*D(128).sqrt()*128*64/65
 ext['counterexample']=dict(h=float(h),delta=float(val),max_column=float((b*b+c*c).sqrt()))
 assert h<D('2e-12') and val>D('1e-11') and (b*b+c*c).sqrt()<D('2.5e-12')
(p/'extra.json').write_text(json.dumps(ext,indent=2,default=lambda a:a.item(),allow_nan=False))
print((p/'extra.json').read_text())
