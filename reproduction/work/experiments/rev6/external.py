import numpy as np
import csv,json,math
from pathlib import Path
def external(a):
    def load(k):
        with open(a/k) as f:return list(csv.DictReader(f))
    ref=json.load(open(a/'summary.json'))
    cases=['PA','PB','TA','TB','VA','VB']
    data=load('seg_times.csv')
    acc=load('seg_audit.csv')
    agg={}
    for m in ['brand','hss','plain']:
        p=[t for t in acc if t['method']==m and t['case'] in cases]
        assert len(p)==6 and all(t['violations']=='0' for t in p)
        assert all(max(float(t[k+'_max']) for t in p)==ref['seg'+m][k] for k in ('u','v','x','s','top'))
        agg[m]=np.empty(20)
        for i in range(20):
            s=[t for t in data if t['case'] in cases and t['method']==m and int(t['rep'])==i+1]
            assert len(s)==6 and set(t['case'] for t in s)==set(cases)
            agg[m][i]=math.fsum(float(t['wall']) for t in s)
    ix=np.random.default_rng(2612262119).integers(20,size=(20000,20))
    out={'extOA':agg['plain'].mean().item(),'extX':ref['segplain']['x']*1.e14,'extV':ref['segplain']['v']*1.e13}
    for m in ['brand','hss']:
        t=agg[m]; u=agg['plain']
        ci=np.quantile(100*(1-u[ix].mean(axis=1)/t[ix].mean(axis=1)),[.025,.975])
        assert np.allclose([t.mean(),u.mean(),100*(1-u.mean()/t.mean()),*ci],[ref[m][k]for k in ('base','method','saving','low','high')],rtol=0,atol=1e-12)
        assert (t>u).all()
        for j,x in zip(['time','ratio','lo','hi'],[t.mean(),t.mean()/u.mean(),*ci]):out[m+j]=x.item()
    assert [int(q['violations']) for q in acc if q['method']=='brand' and q['case']=='CA']==[32]
    out.update(savA=ref['abPVHR']['saving'],savB=ref['crossPVHR']['saving'])
    return out
