from pathlib import Path
import csv, numpy as np, json
p=Path(__file__).resolve().parent.parent
read=lambda x:list(csv.DictReader((p/x).open()))
z=read('rev7/study/attempts.csv')
assert len(z)==340
out={}
rng=np.random.default_rng(561708)
ps={}
for case in 'AB':
 d={}
 for a in z:
  if a['case']==case and a['accept']=='1':
   d.setdefault(int(a['block']),{})[a["method"]]=float(a['wall'])
 assert len(d)==20 and all(len(v)==5 for v in d.values())
 x=np.array([[v[m]for m in 'OTNHR']for v in d.values()])
 y=x.mean(0); b=x[rng.integers(20,size=(50000,20))].mean(1)
 def summarize(r):return np.round(np.percentile(r,[2.5,97.5]),5).tolist()
 s={'mean_ms_OTNHR':(y*1000).tolist()}
 for j,key in enumerate("TNHR",1):
  s[key]=[float(100*(1-y[0]/y[j])),summarize(100*(1-b[:,0]/b[:,j])),int((x[:,0]<x[:,j]).sum())]
 s['fixed']=summarize(100*(1-b[:,0]/np.min(b[:,3:],axis=1)))
 s['median_paired_delta_ms_vs_R']=np.median(x[:,0]-x[:,4])*1e3
 s['R_minus_O_ms']=float((y[-1]-y[0])*1000)
 ps[case]=y
 out[case]=s
out['A_minus_B_ms']={k:float(v) for k,v in zip("OTNHR",(ps['A']-ps['B'])*1000)}
rank=read('rev6/ranktest/rank_curve.csv')
for method in ['OA','H','forced_R']:
 vals=[x for x in rank if x['method']==method]
 assert len(vals)==200
 ms=np.array([[float(x[k])for k in ['res_direct','map_direct','map_dual','map_direct_dual']] for x in vals])
 d,e,u,g=ms.T
 out[method]={'ranks':[int(np.where(d<=10.**(-h))[0][0]+1)for h in range(1,5)],'levels':{int(i):ms[i-1].tolist() for i in [20,32,128,200]},'max_direct_over_all_r':float(e.max()),'argmax_direct':int(e.argmax()+1),'direct_gt_dual_count':int((e>u).sum()),'direct_dual_fraction_at_direct_peak':float(g[e.argmax()]/e.max()),'direct_to_dual_at_peak':float(e.max()/u[e.argmax()])}
x=json.load(open(p/'rev7/map/map_review.json'))['results']
out['intervention']={m:[100*x[m]['mismatch_'+k+'_over_observed_change']for k in 'JLG'] for m in ['carry','round']}
out['ratio200']=x['base']['map_error']/x['carry']['map_error']
out['ratio20']=x['base']['selected_rank_map_error']['20']/x['carry']['selected_rank_map_error']['20']
v=read('diagnostics/cfd/per_mode.csv')
sig=np.array([float(r['sigma'])for r in v if r['method']=='batch'])
g=1-sig[1:]/sig[:-1]
out['gap']={'min_split_r':int(np.argmin(g)+1),'min':float(g.min()),'median':float(np.median(g)),'rank128_order_of_199':int((g<=g[127]).sum()),'window':{}}
for r in range(126,131):
 out['gap']['window'][r]=[g[r-1]]+[float(next(y['map_direct'] for y in rank if y['method']==k and int(y['r'])==r))for k in ['OA','H']]
out['pressure_at_reconstruction_targets']={k:[x[m]['selected_rank_map_error'][k] for m in ['base','round','carry']]for k in ['5','9','15','20','200']}
print(json.dumps(out,indent=2))
