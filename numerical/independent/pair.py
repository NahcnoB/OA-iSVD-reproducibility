"""Rank 128 only. Check the component of the map error on the first discarded spatial mode."""
import csv, numpy as np
u=np.load('ref_tmp.npz');U0=u['U0'];F0=u['F0']
rel={(r['key'],int(r['r'])):float(r['numerator']) for r in csv.DictReader(open('audit_all.csv'))}
rows=[]
for m in ['batch','oa','H']:
 a=np.load(m+'_tmp.npz');dU=a['dU'];dF=a['dF'];F=F0+dF;U=a['U']
 q=U0[:,128];t=F[:,:128]@(dU[:,:128].T@q)+dF[:,:128]@(U0[:,:128].T@q)
 c=dU[:,127]@q
 v=F[:,127]*c
 norm=np.linalg.norm
 rows.append(dict(method=m,mixing=c,error=rel[m,128],gain=norm(t),gain_ratio=norm(t)/rel[m,128],response128=norm(F[:,127]),pair_gain=norm(v),single_term_residual=norm(t-v)/norm(t),full_rank_one_residual=0.0))
 Y=np.column_stack([F[:,:128],dF[:,:128]])
 Z=np.column_stack([dU[:,:128],U0[:,:128]])
 Z[:,127]-=q*c
 A=np.linalg.qr(Y,mode='r')@np.linalg.qr(Z,mode='r').T
 rows[-1]['full_rank_one_residual']=np.linalg.norm(A,ord=2)/rel[m,128]
 print(rows[-1])
with open('pair.csv','w') as f:
 a=csv.DictWriter(f,fieldnames=rows[0].keys());a.writeheader();a.writerows(rows)
