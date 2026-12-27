from pathlib import Path
import numpy as np,csv,json
d=np.load('wake.npz')
norm=np.linalg.norm
metrics=json.loads(Path('metrics.json').read_text())
x=d['raw'].reshape(200,-1).T
j=113
a,b=(np.fromfile(m+'.bin',dtype='<f8') for m in ('explicit','forced'))
assert np.array_equal(a[:200+5700*200],b[:200+5700*200])
print('Fixed H vs forced R. Exact equality of U and sigma for all 5700x200 + 200 elements.')
for m in ['oa','forced','batch','explicit']:
 w,s,g=(d[m+'_'+k] for k in ('W','s','G'))
 assert np.allclose(g,w.T@w-np.eye(200),rtol=0,atol=2e-15)
 assert np.allclose(d[m+'_E114'], d[m+'_back114']-d[m+'_U114'],rtol=0,atol=1e-15)
 assert np.isclose(norm(d[m+'_E114']),metrics[m]['e_back_114'],rtol=1e-13,atol=0)
 assert np.isclose(norm(d[m+'_dualE114']),metrics[m]['e_dual_114'],rtol=1e-13,atol=0)
 U=np.fromfile(m+'.bin',dtype='<f8')[200:200+5700*200].reshape(200,5700).T
 U0=np.fromfile('batch.bin',dtype='<f8')[200:200+5700*200].reshape(200,5700).T
 U=U*np.sign(np.sum(U0*U,0))
 e=d[m+'_error_per_mode']
 sg=s*g[:,j]/s[j]
 assert np.isclose(norm(U@sg),metrics[m]['e_leak_114'],rtol=1e-13,atol=0)
 pn=norm(d[m+'_fluct_p114']-d['batch_fluct_p114'])/norm(d['batch_fluct_p114'])
 assert np.isclose(pn,metrics[m]['fluct_p_114_rel'],rtol=1e-13,atol=0)
 Pc=d['p_fluct'].reshape(200,-1).T
 l=Pc@np.linalg.solve(w.T,g[:,j])/s[j]
 err=(d[m+'_fluct_p114']-d['batch_fluct_p114']).ravel()
 print(m,'cond(W)',np.linalg.cond(w),'peak',np.max(e),'median',np.median(e),'head6',np.max(e[:6]))
 if m=='forced':
  print('Difference vs exact dual transfer term normalized by observed difference',norm(err-l)/norm(err))
  print('Cosine between pressure error and dual transfer term',err@l/norm(err)/norm(l))
  print('Squared coefficients for modes 1 and 2 in the normalized spatial-mode leakage',sum(sg[:2]**2)/sum(sg**2))
  assert np.argmax(e)==113
  assert norm(err-l)/norm(err)<1e-4
print('All checks passed.')
