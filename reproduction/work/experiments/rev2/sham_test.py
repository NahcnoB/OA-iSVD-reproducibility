from pathlib import Path
import csv,numpy as np,json
v=Path(__file__).resolve().parent/'analysis'
r=lambda f:list(csv.DictReader(open(v/(f+'.csv'))))
a=lambda t,k:np.array([float(x[k]) for x in t])
def summary(u):return [float(x)for x in (np.min(u),np.median(u),np.max(u))]
b=r('polar')[::2];c=r('polar')[1::2];w=r('sham')
j=r('immediate')
print('counts',len(w),len(j))
assert len(w)==len(b)==120 and len(j)==24 and all(i['n']==t['n'] and i['case']==t['case'] for i,t in zip(b,w))
assert all(z['kind']=='sham' for z in w)
assert all(x['d']==y['d'] and x['p0']==y['p0'] for x,y in zip(r('switch')[:8],j[::3]))
assert np.all(abs(a(j,'p0')-a(j,'d'))<=a(j,'rad'))
o={}
for i,key in enumerate(['base','refined','sham']):
 t=j[i::3];assert all(x['case'][2:]==key for x in t)
 ratio=a(t,'d')/a(j[::3],'d')
 o[key]=dict(entry_ratio=summary(ratio),pi_rel=summary(abs(a(t,'p0')/a(t,'d')-1)),prior=summary(a(t,'prior')),over=summary(a(t,'prior')/a(t,'j')),dv_rel=summary(abs(a(t,'v')/a(t,'d')-1)),p_rel=summary(abs(a(t,'p')/a(t,'d')-1)))
 print(key,o[key])
u=a(w,'v')/a(b,'v')
o['control']=dict(ratio=summary(u),size=summary(a(w,'ratio')),lower=int(sum(u<1)),better=int(sum(a(c,'v')<a(w,'v'))),maxima=[float(max(a(w,k))) for k in ['x','u','v','s','top']])
print(o['control']);assert (np.array(o['control']['maxima'])<=np.array([1e-12,1e-11,1e-11,1e-10,1e-11])).all()
(v/'control.json').write_text(json.dumps(o,indent=2))
