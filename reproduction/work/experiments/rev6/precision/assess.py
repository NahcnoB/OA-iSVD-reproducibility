"""Read-only comparison with the archived supporting trajectories."""
import csv, ctypes, json, sys, hashlib
from pathlib import Path
import numpy as np
from numpy.linalg import norm, solve, qr

if sys.platform=='darwin':
    assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
k = Path('../../rev4/kernels')
d = Path('../../diagnostics/cfd')
def rows(p):
    with open(p) as f: return list(csv.DictReader(f))
def read(p, shapes):
    v=np.fromfile(p,'<f8')
    a=[]
    for shp in shapes:
        size=np.prod(shp)
        a.append(v[:size].reshape(shp,order='F'))
        v=v[size:]
    assert len(v)==0
    return a
def norm_prod(A,B):
    return norm(qr(A,mode='r') @ qr(B,mode='r').T,2)
def norm_diff(A,B,C,D):
    # A B.T - C D.T = (A-C) D.T + A (B-D).T
    return norm_prod(np.column_stack([A-C,A]),np.column_stack([D,B-D]))
ref=rows(k/'dense_trace.csv')
base=rows('base_trace.csv')
assert len(base)==len(ref)==168 and all(r[v]==a[v] for r,a in zip(ref,base) for v in ('n','probe','delta'))
assert Path('build/base.bin').read_bytes().startswith((k/'dense_state.bin').read_bytes())
archive=next(r for r in rows(k/'maps.csv') if r['solver']=='dense')
f = np.load(d/'wake.npz')
shapes=[(200,),(5700,200),(200,200)]
s0,U0,W0=read(d/'batch.bin',shapes)
P=f['p_fluct'].reshape(200,-1).T
X=f['raw'].reshape(200,-1).T
assert np.array_equal(np.fromfile('../../cross/inputs/C.bin','<f8'),X.T.ravel())
assert np.array_equal(s0,f['batch_s'])
H=P@W0/s0
bn=norm_prod(H,U0)
summary={'baseline_168_probes_and_gram_exact':True,'baseline_final_state_bytewise':True,'same_raw_as_wake_npz':True,
         'modes':{},'timing':{},'inputs_sha256':{}}
for p in [d/'batch.bin',d/'wake.npz',k/'dense_trace.csv',k/'dense_state.bin',k/'maps.csv',Path('../../cross/inputs/C.bin')]:
    summary['inputs_sha256'][str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
for name in ('base','carry','round'):
    trace=rows(name+'_trace.csv')
    assert len(trace)==168 and all(t['n']==r['n'] for t,r in zip(trace,ref))
    g=np.array([float(t['delta']) for t in trace])
    assert np.isfinite(g).all()
    s,U,W,B,C,Z=read('build/'+name+'.bin',shapes+[(5700,200),(200,200),(200,200)])
    if name=='base': B0,Z0=B,Z
    assert np.array_equal(B,B0) and np.array_equal(Z,Z0)
    signs=np.sign((U*U0).sum(axis=0))
    U=U*signs; W=W*signs
    F=P@W/s
    D=solve(W,P.T).T/s
    G=solve(Z.T,P.T).T
    a={'first_changed_probe':next((int(v['n']) for t,v in zip(trace,ref) if t['probe']!=v['probe']),None),
       'B_Z_unchanged':True,
       'gram_final':g[-1],'gram_failures':int((g>1e-11).sum()),'gram_max':g.max(),
       'direct_map_rel':norm_diff(F,U,H,U0)/bn,'dual_map_rel':norm_diff(D,U,H,U0)/bn,
       'Z_map_rel':norm_diff(G,B,H,U0)/bn,
       'dual_vs_Z_over_batch':norm_diff(D,U,G,B)/bn,
       'dual_vs_Z_over_batch_alt':norm_prod(np.column_stack([D,-G]),np.column_stack([U,B]))/bn,
       'pressure_recon_rel_F':norm(P@W@W.T-P)/norm(P),
       'recon_rel_F':norm((U*s)@W.T-X)/norm(X),'left_gram':norm(U.T@U-np.eye(200)),
       'basis_gram':norm(B.T@B-np.eye(200)), 'BZ_recon_rel_F':norm(B@Z-X)/norm(X),
       'leading_six_direct_rel':norm_diff(F[:,:6],U[:,:6],H[:,:6],U0[:,:6])/norm_prod(H[:,:6],U0[:,:6])}
    assert abs(a['dual_vs_Z_over_batch']-a['dual_vs_Z_over_batch_alt'])<1e-13
    summary['modes'][name]=a
assert np.isclose(summary['modes']['base']['direct_map_rel'],float(archive['map_rel']),atol=0,rtol=1e-10)
for key in ('gram_final','direct_map_rel','pressure_recon_rel_F','recon_rel_F'):
    summary[key+'_carry_over_base']=summary['modes']['carry'][key]/summary['modes']['base'][key]
summary['archived_frozen_J_residual']=float(archive['map_residual'])
times=rows('times.csv')
for sub in ('all','P_only_pairs'):
    z=[]
    for i in range(len(times)//2):
        pair={t['mode']:t for t in times if int(t['pair'])==i}
        if sub=='all' or all(x['p_only']=='1' for x in pair.values()):
            z.append([float(pair[m]['wall_s']) for m in ('base','carry')])
    if z:
        xx,yy=np.array(z).T
        summary['timing'][sub]=dict(pairs=len(z),base_mean_s=xx.mean(),carry_mean_s=yy.mean(),
           base_s=xx.tolist(),carry_s=yy.tolist(),ratio_of_means=yy.mean()/xx.mean(),paired_ratios=(yy/xx).tolist())
Path('results.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
print(Path('results.json').read_text())
