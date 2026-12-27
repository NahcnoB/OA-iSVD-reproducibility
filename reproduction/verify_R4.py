"""Offline consistency checks for the archive. Run on a clean extraction."""
from pathlib import Path
import subprocess,sys,os,csv,json
import numpy as np
from numpy.linalg import norm
if not __debug__:raise SystemExit("Enable Python assertions.")
origin=Path(__file__).resolve().parent
os.chdir(origin)
c=Path('work/experiments')
r=c/'rev4'
d=c/'diagnostics'
u=r/'usecase'
def read(p):
    with p.open(newline='')as fp:return list(csv.DictReader(fp))
for pg in ('verify.py',r/'post/verify_public.py','check_extra.py'):
    subprocess.run([sys.executable,'-B',str(pg)],check=True)
def probes(p):
    return {(s['case'],s['n'],s['kind']):s['probe']for s in read(p)}
p=probes(u/'probes.csv')
assert len(p)==240 and p==probes(c/'rev2/analysis/polar.csv')
entries=read(u/'chi_entry.csv')
a={s['id']:{k:float(v)for k,v in s.items()if k not in ('id','key')and v} for s in entries}
assert len(a)==22
for item in a.values():
    for key in ('stored','returned','ideal'):
        assert abs(item[key]-item['prediction'])<=item[key+'_bound']+1e-13*item['prediction']
    for suff,k in [('s','stored'),('w','returned')]:
        for pref,var in [('rel_','prediction'),('rel0_','baseline')]:
            np.testing.assert_allclose(item[pref+suff],abs(item[var]/item[k]-1),rtol=1e-10,atol=1e-15)
old=[k[:-1]for k,v in a.items()if k.endswith('R')and v['n']!=320]
assert len(old)==8
for bound,target in [('prior_bound',0),('stored_bound',5)]:
    assert sum(a[k+'R']['prediction']-a[k+'R'][bound]>a[k+'N']['prediction']+a[k+'N'][bound]for k in old)==target
print('Checked conversion estimates and measurement bounds.')
combinations=[(f,str(n))for f in 'PV'for n in range(324,513,4)]
paths={(s['c'],s['n'],s['k']):s for s in read(d/'field/paths.csv')}
assert len(paths)==384
for f,n in combinations:
    for key in ['rank90','rank99']+(['band']if f=='P'else[]):
        assert len({paths[f,n,k][key] for k in 'HRNZ'})==1
prefix={(s['case'],s['n'],s['k']):float(s['all']) for s in read(u/'prefix.csv')}
ratio=[prefix[f,n,'N']/prefix[f,n,'R']for f,n in combinations]
assert len(prefix)==192 and max(ratio)<1 and abs(np.median(ratio)-.602)<.0005
proj={(s['field'],s['n'],s['k'],s['cutoff']):float(s['op'])for s in read(d/'projector.csv')}
res=json.loads((d/'projector.json').read_text())
assert len(proj)==768
for cutoff in ['six','rank90','rank99','all']:
    ratio=[proj[f,n,'N',cutoff]/proj[f,n,'R',cutoff]for f,n in combinations]
    q=res['PV_'+cutoff+'_op']
    np.testing.assert_allclose([min(ratio),np.median(ratio),max(ratio)],[q[i]for i in ('min','med','max')],rtol=1e-13)
    assert sum(x<1 for x in ratio)==q['smaller']
print('Checked 96 distinct output requests and temporal sensitivity ratios.')
m={(s['method'],s['block']):s for s in read(u/'map.csv')if s['norm']=='op'}
t={(s['method'],s['block']):s for s in read(u/'sharp.csv')}
assert len(t)==len(m)==16
for s in t.values():
    np.testing.assert_allclose(float(s['attained']),float(s['time_centered_gain']),rtol=1e-10,atol=0)
assert max(float(m[k,'head6']['discrepancy'])for k in ('forced','explicit','oa'))<3.66e-14
for key,col,v in [('discrepancy',m,9.27220438e-6),('dual',m,1.17291395e-9),('response_scaled',t,.00262125875),('response_ratio',t,.709708259)]:
    np.testing.assert_allclose(float(col['forced','all'][key]),v,rtol=5e-8,atol=0)
for f in ('piv','wake','vortex'):
    with np.load(r/'plots'/(f+'.npz'))as a,np.load(d/'plate_data'/(f+'.npz'))as b:
        assert a.files==b.files and all(np.array_equal(a[k],b[k])for k in a.files)
modes=read(d/'cfd/per_mode.csv')
with np.load(r/'plots/wake.npz')as wake:
    y=wake['Y']
    for i,k in enumerate(('forced','oa','explicit')):
        assert np.array_equal(y[i],[float(s['back'])for s in modes if s['method']==k])
    assert y.shape==(3,200)and y[0].argmax()==113 and 4.32e-4<y[0,113]<4.34e-4 and max(y[0,:6])<1.04e-13
    for k,target in [('V',.160),('P',6.09e-5)]:
        a,b=wake[k]
        np.testing.assert_allclose(norm(a-b)/norm(a),target,rtol=.0035)
print('Checked wake response, modal consistency and contour residuals.')
with np.load(r/'plots/vortex.npz')as z:
    for k,x in [('vel',260),('ens',328)]:
        assert np.flatnonzero(z[k]>=.9)[0]+1==x
    np.testing.assert_allclose(z['ens'][[259,326,327]],[.81698409,.89978709,.90104462],rtol=1e-7)
m=read(r/'margin.csv')
assert len(m)==8 and max(float(s['fraction']) for s in m)<8.5e-11
assert {(s['method'],s['measure'])for s in m}=={(k,i)for k in 'RHNZ'for i in ['velocity','vorticity']}
for s in m:
    rank=260 if s['measure']=='velocity'else 328
    assert int(s['rank'])==rank and int(s['limiting'])==rank-1
    np.testing.assert_allclose(float(s['radius']),.037246395104 if rank==260 else .021451347961,rtol=1e-9)
f=np.load(r/'plots/two.npy')
assert f.shape==(6,64,64)
val=[1-(norm(f[j]-f[i])/norm(f[j]))**2 for j in (0,3)for i in (j+1,j+2)]
np.testing.assert_allclose(val,[.7859,.8821,.5454,.7039],rtol=0,atol=.00005)
print('Checked energy, enstrophy and rank decisions.')
p=read(d/'phase.csv')
assert len(p)==80
with np.load(r/'plots/piv.npz')as z:
    x=z['vel']
    assert x.shape==(8,3,30,71)and np.array_equal(x[:,0]-x[:,1],x[:,2])
    assert z['count'].sum()==512 and list(z['count'])==[61,70,64,63,63,59,66,66]
    for k in 'RBHNZ':
        for lbl in ['measured','pair']:
            assert np.array_equal([int(s['count'])for s in p if s['branch']==k and s['label']==lbl],z['count'])
    np.testing.assert_allclose(norm(x[:,2])/norm(x[:,0]),.13399067,rtol=1e-7)
print('Checked PIV averages and counts. All R4 archive checks passed.')
