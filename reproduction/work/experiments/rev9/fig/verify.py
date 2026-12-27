"""Check the Figure 15 data, color masks and original vector lines."""
from pathlib import Path
import os,sys,argparse,hashlib,json,csv,re,zlib
for k in ['OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np
from scipy.io import loadmat
from PIL import Image
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home/'engine'))
from validate import verify
p=argparse.ArgumentParser()
p.add_argument('--study',type=Path,default=home/'../../rev7/study')
study=p.parse_args().study.resolve()
os.chdir(home)
verify(Path('Figure15.check.json'))
info=json.loads(Path('metrics.json').read_text())
D=loadmat(study/'Hl_pPIV.mat')
x,z=D['x'].ravel(),D['y'].ravel()
ok=np.logical_and.reduce([np.isfinite(D[k][:,:,:576]).all(2) for k in ['u','w']])
assert np.array_equal(np.loadtxt('mask.dat'),ok.T)
def column(k):
  v=D[k][ok]
  return v[:,256:438]-v[:,:256].mean(axis=1)[:,None]
M=np.vstack([column('u'),column('w')])
A=np.load('replay/fields.npz')
assert np.allclose(M,A['X'],rtol=0,atol=7e-14)
U,S,T=np.linalg.svd(M,full_matrices=False)
assert np.allclose(S,A['s'],rtol=1e-13)
assert (np.cumsum(S*S)/np.sum(S*S)>=.99).argmax()+1==120
def field(k):return (U[:,:k]*S[:k])@T[:k]
def eq(a,b,tol=2e-10):np.testing.assert_allclose(a,b,atol=tol,rtol=0)
prefix={}
for k in (117,120):
    r=info[str(k)]
    H=field(k)
    eq(H,A['Y'+str(k)])
    D=M-H
    pct=lambda a,b:100*np.linalg.norm(a)/np.linalg.norm(b)
    eq(r['prefix_pct'],pct(D,M))
    eq(r['column_pct'],pct(D[:,-1],M[:,-1]))
    e=D[:2024,-1]
    prefix[k]=e
    eq(r['u_abs_max'],abs(e).max())
    eq(r['u_pct'],pct(e,M[:2024,-1]))
    eq(r['energy'],100*sum(S[:k]**2)/sum(S**2))
    i,j=np.argwhere(ok)[np.argmax(abs(e))]
    eq(r['peak_cm'],[x[i],z[j]])
assert np.count_nonzero(abs(prefix[120])>abs(prefix[117]))==info['abs_u_error_grew']
fields=[M[:2024,-1],M[:2024,-1]-prefix[120],prefix[117],prefix[120]]
def axes(vals,nn):
    a=vals.min()+np.ptp(vals)*(np.arange(nn)+.5)/nn
    return np.searchsorted(vals,a)-1
for i,title in enumerate(['input','reconstruction','err117','err120']):
    loc='layers/Figure15_'+title
    g=np.loadtxt(loc+'.dat',skiprows=2).reshape((len(z),len(x),3))
    assert np.array_equal(g[:,:,0],np.broadcast_to(x,(52,40)))
    assert np.array_equal(g[:,:,1].T,np.broadcast_to(z,(40,52)))
    eq(g[:,:,2].T[ok],fields[i])
    rgb=np.asarray(Image.open(loc+'.png'))
    a=axes(x,rgb.shape[1]);b=axes(z,rgb.shape[0])[::-1]
    cells=ok[:-1,:-1]&ok[1:,:-1]&ok[:-1,1:]&ok[1:,1:]
    valid=cells[a[None,:],b[:,None]]
    assert np.array_equal((rgb==205).all(axis=-1),~valid)
    print(title,'all valid sites checked, gray cells match data mask')
ref=list(csv.DictReader((study/'ref.csv').open()))
n=np.array([int(r['n']) for r in ref]);r=np.array([int(a['r99'])for a in ref])
R=list(csv.DictReader(open('ranks.csv')))
assert len(R)==288 and n.tolist()==list(range(33,321))
n0=None; inter=[];mid=[]
for a,j,v in zip(R,n,r):
    assert int(a['n'])==j and int(a['rank99'])==v
    q=(4,2,6,3)[(j-33)//72];emit=not (j-32)%q
    assert emit==bool(int(a['output']))
    if emit:n0=v
    if n0 is None: assert a['deficit']==''
    else:
        assert int(a['latest_reported_rank'])==n0 and int(a['deficit'])==v-n0
        if not emit:
            inter.append(v>n0)
            if q==6:mid.append(v>n0)
assert [len(inter),sum(inter),len(mid),sum(mid)]==[info[k] for k in ['unrequested_after_first','deficit_after_first','q6_between','q6_deficit']]
for key,sel in [('rank',np.ones(n.size,bool)),('detail',(n>=176)&(n<=182))]:
    zones=[]
    for t in Path('layers/Figure15_'+key+'.dat').read_text().splitlines()[1:]:
        if t.startswith('ZONE'):zones.append([])
        else:zones[-1].append([float(a)for a in t.split()])
    eq(zones[0],np.c_[np.repeat(n[sel],2)[1:],np.repeat(r[sel],2)[:-1]],0)
    eq(zones[-1],[[176,117],[182,120]],0)
    if key=='detail':eq(zones[1],np.c_[n[sel][1:-1],r[sel][1:-1]],0)
content=Path('Figure15.pdf').read_bytes();hits=0;factor=None
for m in re.finditer(rb'\bstream\r?\n',content):
    try:stream=zlib.decompress(content[m.end():])
    except zlib.error:continue
    if b'/DeviceRGB CS' in stream and b'0.75 w' in stream:hits+=1
    if b'0.55998 w' in stream:
        s0=re.search(rb'\n(1\.\d+) 0 0 \1 0 0 cm',stream)
        if s0:factor=float(s0[1])
assert hits==2 and .75<=factor*.75<=.80,(hits,factor)
print('Verified all time steps and symbols. Final nominal line width in bp',factor*.75)
print('Batch cross-check and mask tests passed.')
