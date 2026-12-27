from pathlib import Path
import csv,json,math,hashlib,shutil
import numpy as np
d=Path(__file__).resolve().parent; v=d/'verification'
def rd(s):return list(csv.DictReader(open(s)))
def save(f,r):
 with (v/f).open('w',newline='') as a:
  w=csv.DictWriter(a,fieldnames=r[0].keys());w.writeheader();w.writerows(r)
q={}
def write(f,x):
 (v/f).write_text(json.dumps(x,ensure_ascii=False,indent=2,default=lambda a:a.item(),allow_nan=False)+'\n')
def read(k):return rd(v/(k+'.csv'))
bs=np.random.default_rng(2612262119).integers(20,size=(20000,20))
def arr(r,key):return np.array([float(x[key])for x in r])
def mean(x):return np.mean(x)
def stats(ser,cases,ref):
 def get(c,k):
  ys=[x for x in read(ser+'_times')if x['case']==c and x.get('key',x.get('method'))==k and x.get('ok','1')=='1']
  if not ys:return []
  ys.sort(key=lambda x:int(x['rep']))
  assert [int(x['rep'])for x in ys]==list(range(1,21))
  return arr(ys,dict(cross='wall_s',ab='wall_ms',seg='wall')[ser])/(1000 if ser=='ab'else 1)
 ft=0;bt=0;plain=0;w=[]
 for c in cases:
  f={k:get(c,k) for k in ref};f={k:x for k,x in f.items() if len(x)}
  k=min(f,key=lambda t:mean(f[t]));w.append(k)
  ft+=f[k];bt+=np.min([a[bs].mean(1)for a in f.values()],axis=0)
  plain+=get(c,'plain')
 lo,hi=np.percentile(100*(1-plain[bs].mean(1)/bt),[2.5,97.5])
 return dict(base=mean(ft),method=mean(plain),saving=100*(1-mean(plain)/mean(ft)),low=lo,high=hi,pairs=sum(plain<ft),winner=''.join(w))
AB='PA PB TA TB VA VB'.split()
for s,seq in [('ab',AB),('cross',[g+str(i)for g in 'PV'for i in range(1,5)])]:
 for g in ['P','V','PV','C']:
  cs=[x for x in seq if x[0]in ('PT'if g=='P'else 'PTV'if g=='PV'else g)]if g!='C'else (['CA']if s=='ab'else ['C'+str(i) for i in range(1,5)])
  for ref in ['D','H','HR']+(['R'] if g!='C'else []):q[s+g+ref]=stats(s,cs,ref)
 for c in seq:q[s+c]=stats(s,[c],'HR')
for k in ['brand','hss']:q[k]=stats('seg',AB,[k])
for m in ('brand','hss','plain'):
 y=[x for x in read('seg_audit')if x['case']in AB and x['method']==m]
 assert len(y)==6 and sum(arr(y,'violations'))==0
 q['seg'+m]={k:max(arr(y,k+'_max'))for k in ['v','u','s','x','top']}
z=[];risk=[]
for s in ['ab','cross']:
 e=read(s+'_audit')
 for k in ['plain','D','H','R']:
  t=[x for x in e if x.get('key',x.get('method'))==k]
  q[s+'Aud'+k]=dict(outputs=len(t),**{a:max(arr(t,a))for a in ['v','u','s','x','top']})
  assert all(max(arr(t,a))<=lim for a,lim in zip(['v','u','s','x','top'],[1e-11,1e-11,1e-10,1e-12,1e-11]))
  if k=='plain':
   for x in t:
    state=x.get('path',x.get('state'))
    if state not in ['R','L']:continue
    h=2**-52*np.sqrt(int(x['n']))*float(x['kappa'])
    risk.append(dict(suite=s,case=x['case'],n=x['n'],h=h,v=float(x['v']),ratio=float(x['v'])/h))
for tag in ['ab','cross','all']:
 t=[x for x in risk if x['suite']==tag or tag=='all'];a=arr(t,'ratio')
 assert max(arr(t,'h'))<=2e-12
 q['gate'+tag]=dict(outputs=len(t),above1=sum(a>1),above5=sum(a>5),maxratio=max(a),minh=min(arr(t,'h')),maxh=max(arr(t,'h')),peak=max(arr(t,'v')))
save('emitted.csv',risk)
e=[x for x in read('risk') if x['dataset']=='forced_CFD'];q['forced']=dict(count=len(e),viol=sum(arr(e,'v')>1e-11),first=min(int(x['n'])for x in e if float(x['v'])>1e-11),peak=max(arr(e,'v')),peakx=max(arr(e,'x')))
rows=read('mixed');w=[]
for s in 'PV':
 for b in range(1,9):
  t=[x for x in rows if x['case'][0]==s and int(x['block'])==b]
  r=dict(source=s,block=b,n=int(t[0]['last']))
  for x in t:
   y={m:float(x[m+'_ms'])for m in 'DHR'}
   r['q'+x['q']]=100*(1-y['D']/min(y['H'],y['R']))
   r['w'+x['q']]=min(y,key=y.get)
  assert len(r)==11
  w.append(r)
save('boundary.csv',w)
for i in range(1,5):
 t=[x['w'+str(i)]for x in w]
 q['q'+str(i)]={k:t.count(k)for k in 'DHR'}
write('summary.json',q)
for k in ['crossPVHR','abPVHR','abCHR','crossCHR','brand','hss','gateall','gateab','gatecross','forced','q1','q2','q3','q4']: print(k,q[k])
r=read('replay')
assert len(r)==528
a={(x['case'],x['n']):x for x in read('cross_audit')if x['key']=='plain'}
match=[(x,a[x['case'],x['n']])for x in r if (x['case'],x['n'])in a]
assert len(match)==90 and all(x['probe']==y['probe']and float(x['fp64'])==float(y['v'])for x,y in match)
forced={x['n']:x for x in e}
q['check']=dict(count=len(r),points=len(match),raw_diff=max(abs(float(x['fp64'])-float(forced[x['n']]['v'])) for x in r if x['case']=='Craw'),max_orth=max(max(arr(r,k))for k in ['Orth','Porth','Qorth']),maxres=max(arr(r,'res')),identity=max(abs(arr(r,'identity')-arr(r,'delta'))))
for c in ('P4','V4','P3','V3','P1','V1','Craw'):
 t=[x for x in r if x['case']==c]
 g=lambda k:arr(t,k)
 assert len(t)==(168 if c=='Craw' else 60)
 assert np.max(abs(g('bound')/(g('theta')*g('h')*(1+g('theta')*g('h')/4))-1))<1e-14
 assert np.all(g('delta')<g('bound'))
 assert np.allclose(g('budget'),g('start')+np.cumsum(g('L')+g('A')),rtol=1e-13,atol=1e-29)
 assert np.max(abs(g('delta')-g('linear'))-(g('scaled_diff')*g('h')/2)**2)<2e-24
 assert np.min(g('theta')-g('scaled_diff'))>0
 z.append(dict(case=c,first=t[0]['n'],last=t[-1]['n'],count=len(t),maxh=max(g('h')),maxdelta=max(g('delta')),maxbound=max(g('bound')),below=sum(g('bound')<1e-11),exceed=sum(g('delta')>1e-11),slack=np.median(g('bound')/g('delta')),ratio=np.median(g('sumG')/g('F')),peaktheta=max(g('theta'))))
save('transport.csv',z);save('example.csv',[x for x in r if x['n']in ['43','512','200','152','92']and (x['n']==str(int(x['begin'])+60)or x['case']=='Craw')])
q['verified']=dict(count=sum(x['count']for x in z[:-1]),covered=sum(x['below']for x in z[:-1]),peak=max(x['maxdelta']for x in z[:-1]))
print(q['check'],q['verified']);write('summary.json',q)
