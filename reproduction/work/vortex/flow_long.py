import flow as ns
import numpy as np
from pathlib import Path
import json
ns.NS=1536
ns.K0=11.
ns.KC=24
ns.SEED=261222
ns.KOUT=30
ns.NU=.005
ns.H=ns.DT=.001875
ns.U0=2*np.pi*35/(ns.H*ns.NS)
ns.V0=2*np.pi*22/(ns.H*ns.NS)

def diagnostic(x):
    a=x.reshape(ns.NS,-1).T
    e=np.linalg.eigvalsh(a.T@a)[::-1]
    sv=np.sqrt(np.maximum(e,0.))
    cum=e.cumsum()/e.sum()
    ns.write_csv('flow_long_gram.csv',[dict(i=i+1,sigma_gram=v,energy_fraction=cum[i]) for i,v in enumerate(sv)])
    diag=dict(U0=ns.U0,V0=ns.V0,N=a.shape[0],m=a.shape[1],kappa_gram=sv[0]/sv[-1],sigma1=sv[0],sigma_last=sv[-1],
            rank99=int(np.searchsorted(cum,.99)+1),gap6=(sv[5]-sv[6])/sv[5],min_rel_gap=float(np.min(-np.diff(sv)/sv[:-1])))
    print(diag,flush=True)
    Path("flow_long_info.json").write_text(json.dumps(diag,indent=2)+"\n")

if __name__=='__main__':
    X=ns.solve(128,ns.DT,'flow_long')
    diagnostic(X)
