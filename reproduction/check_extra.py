"""Offline consistency checks for the additional conversion, spectrum and QR tests."""
from pathlib import Path
from collections import Counter
import csv,gzip,os,math,subprocess,sys
import numpy as np
if not __debug__:raise SystemExit("Enable Python assertions.")
os.chdir(Path(__file__).resolve().parent/'work/experiments/rev4')
def read(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))
def eq(x,y):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),rtol=2e-11,atol=0)
subprocess.run([sys.executable,'-B','monitor/verify.py'],check=True,stdout=subprocess.DEVNULL)
print('Checked all set II and CA stored spectra and 90% ranks.')
effect={(s['solver'],s['id']):s for s in read('paired/effect.csv')}
prediction={s['id']:s for s in read('usecase/chi_entry.csv')if s['n']!='320'}
assert len(effect)==32 and len(prediction)==16
for solver in ['DGESDD','structured']:
    for k,v in prediction.items():
        r=effect[solver,k]
        assert r['n']==v['n']
        if solver=='structured':
            eq([r['chi'],r['weighted'],r['time']],[v['stored'],v['prediction'],v['baseline']])
        for field in ['full','flat','nosign','pure','weighted','unweighted','time']:
            truth='actual'if field in ['full','flat','nosign','pure']else 'chi'
            eq(r[field+'_err'],abs(float(r[field])/float(r[truth])-1)*100)
        a,b,z=map(float,(r['v'],r['p'],r['cos']))
        eq([r['full'],r['nosign']],[np.sqrt(a*a+b*b+2*a*b*z),np.hypot(a,b)])
print('Checked the structured and dense core-solver ablations.')
states={(int(s['n']),s['method']):s for s in read('pressure/states.csv')}
response={(int(s['n']),s['method']):s for s in read('pressure/pressure.csv')}
independent={(int(s['n']),s['method']):s for s in read('pressure/independent.csv')}
assert len(states)==28 and len(response)==len(independent)==21
limits=dict(x=1e-12,u=1e-11,v=1e-11,s=1e-10,top=1e-11)
grid=range(80,201,20)
for n in grid:
    for m in 'HRN':
        k=(n,m)
        s,t,w=states[k],response[k],independent[k]
        assert all(0<=float(s[name])<=h for name,h in limits.items())
        assert all(0<=float(w[name])<5e-13 for name in ['gram_rel','output_rounding_rel','chi_rel','pressure_rel'])
        eq(t['fraction'],float(t['actualW'])/float(t['chiW']))
        assert 0<=float(t['fraction'])<=1+1e-12
        eq([s[x]for x in ['dS','dW','round','j','pi']],[t[x]for x in ['dS','dW','rounding','formation','pi']])
summary=read('pressure/summary.csv')
assert len(summary)==36
for row in summary:
    def values(m):return np.array([float(response[n,m][row['metric']])for n in grid])
    vals=values(row['method'])
    ratio=vals/values('R')
    eq([row[k]for k in ('minimum','median','maximum','min_ratio','median_ratio','max_ratio')],
       [min(vals),np.median(vals),max(vals),min(ratio),np.median(ratio),max(ratio)])
    assert int(row['wins_vs_R'])==int(sum(ratio<1))
print('Checked all seven pressure-response diagnostics and independent arithmetic checks.')
qr=Path('qr')
audit=read(qr/'audit.csv')
orders=read(qr/'orders.csv')
assert len(audit)==2880 and len(orders)==48
orderset=Counter(tuple(s[k]for k in ('q','first','second','third'))for s in orders)
assert len(orderset)==12 and set(orderset.values())=={4}
assert all(set(k[1:])=={'plain','monitor','qr'}for k in orderset)
def signature(rows):return [tuple(s[k]for k in ['j','n','q','emit','path','probe'])for s in rows]
signatures={}
for q in [4,60]:
    for k in ('plain','monitor','qr'):
        rows=[s for s in audit if int(s['q'])==q and s['key']==k]
        signatures[str(q),k]=signature(rows)
        assert len(rows)==480
        for j,s in enumerate(rows,1):
            assert j==int(s['j'])and 32+j==int(s['n'])and int(s['emit'])==int(j%q==0)
            if j%q==0:
                assert all(0<=float(s[name])<=h for name,h in limits.items())
            elif k!='qr':assert 0<=float(s['s'])<=limits['s']
            else:assert int(s['probe'])==0
print('Checked the PIV QR accuracy audit at periods 4 and 60.')
if (qr/'times.csv').exists():
    trials=read(qr/'attempts.csv')
    accepted=read(qr/'times.csv')
    assert [s for s in trials if s['mode']=='time'and s['rc']=='0']==accepted
    plan=[(s['q'],s['i'],str(i),s[name])for s in orders for i,name in enumerate(['first','second','third'],1)]
    assert len(accepted)==144 and plan==[(s['q'],s['rep'],s['position'],s['key'])for s in accepted]
    assert set((qr/'raw').glob('*.csv.gz'))=={qr/'raw'/(s['label']+'.csv.gz')for s in trials}
    for s in trials:
        passed=all(s[k]==s[k+'_P']for k in ['user','system','instructions','cycles'])
        assert passed==bool(int(s['pcore']))
        if s['mode']!='audit':assert s['rc']==('0'if passed else '76')
        with gzip.open(qr/'raw'/(s['label']+'.csv.gz'),'rt')as f:rows=list(csv.DictReader(f))
        assert len(rows)==(80 if s['mode']=='warm'else 480)
        assert signature(rows)==signatures[s['q'],s['key']][:len(rows)]
        assert all(r['wall']==s['wall'] and r['pcore']==s['pcore'] and r['cpu']==s['cpu'] and r['key']==s['key'] for r in rows)
        assert abs(float(s['wall'])-math.fsum(float(r['step'])for r in rows))<1e-9
    import tempfile,shutil
    with tempfile.TemporaryDirectory()as temp:
        for f in ('orders.csv','attempts.csv','times.csv','analyze.py'):shutil.copy2(qr/f,temp)
        subprocess.run([sys.executable,'-B',str(Path(temp)/'analyze.py')],stdout=subprocess.DEVNULL,check=True)
        other=read(Path(temp)/'report.csv')
        archived=read(qr/'report.csv')
        assert len(other)==len(archived)==6
        for x,y in zip(other,archived):
            assert x['method']==y['method']and x.keys()==y.keys()
            for k in x:
                if k!='method':eq(x[k],y[k])
    print('Checked all QR attempts against their raw records and the 144 accepted timings.')
else:print('No additional QR timing series in this extraction.')

ref={int(s['n']):s for s in read('../rev2/analysis/local.csv')if s['case']=='Craw'}
trace=read('ledger/trace.csv')
ledger=read('ledger/ledger.csv')
sources=read('ledger/sources.csv')
assert len(ledger)==len(trace)==len(ref)==168 and len(sources)==168*8
for i,(s,t)in enumerate(zip(trace,ledger)):
    n=i+33
    part={z['term']:z for z in sources[i*8:(i+1)*8]}
    assert int(s['n'])==int(t['n'])==n and s['probe']==ref[n]['probe']
    assert set(part)=={'V','init','Q','J','L','p','square','output'}and {int(row['n'])for row in part.values()}=={n}
    assert 0<=float(t['rel'])<5e-11 and 0<=float(s['splitcheck'])<1e-22
    eq([s[l]for l in ['delta','w','r','e']],[ref[n][l]for l in ['delta','omega','r','e']])
    eq([s[l]for l in ['delta','rl','rj','rp','r']],[t[l]for l in ['dW','rL','rJ','rp','r']])
    for name in ['aligned','pair_ratio']:
        eq(sum(float(x[name])for x in part.values()),1)
    for x in part.values():
        eq(float(x['norm'])/float(t['dW']),x['norm_ratio'])
        eq(float(x['pair'])/float(t['max_W']),x['pair_ratio'])
    assert (float(t['dW'])>1e-11)==(float(part['J']['norm'])>1e-11)
assert next(int(t['n'])for t in ledger if float(t['dW'])>1e-11)==43
assert (int(ledger[-1]['i']),int(ledger[-1]['j']))==(2,114)
print('Checked all 168 forced-recovery updates and their eight signed contributions.')

with np.load('plots/terms.npz')as z,np.load('plots/wake.npz')as old:
    for coord in ['x','y']:assert np.array_equal(z[coord],old[coord])
    for key,target,limit in [('V',.001129758315,6),('P',.001267879248,2)]:
        assert z[key].shape==(3,50,57)and np.isfinite(z[key]).all()
        full,j,res=z[key]
        assert np.array_equal(full,old[key][0])
        np.testing.assert_allclose(full-j,res,rtol=1e-9,atol=2e-15)
        assert max(abs(full).max(),abs(j).max(),500*abs(res).max())<limit
        np.testing.assert_allclose(np.linalg.norm(res)/np.linalg.norm(full),target,rtol=1e-7)
print('Checked accumulated J contributions, contour residuals and display ranges.')

for prefix,undecided in [('j',[41,42,43,44]),('both',[41,42])]:
    low,high=(prefix+'_low',prefix+'_high')
    assert all(float(t[low])<=float(t['dW'])<=float(t[high])for t in ledger)
    assert [int(t['n'])for t in ledger if float(t[low])<=1e-11<float(t[high])]==undecided
    assert sum(float(t[high])<=1e-11 for t in ledger)==8
print('Checked the recorded retrospective Gram intervals.')
