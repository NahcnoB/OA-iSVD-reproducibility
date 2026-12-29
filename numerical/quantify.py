from pathlib import Path as P
import numpy as np,csv,json,sys
read=lambda p:np.genfromtxt(p,delimiter=',',names=True,encoding='utf-8')
def rows(f):return list(csv.DictReader(open(f)))
def save(f,z):
 with open(f,'w') as g:
  t=csv.DictWriter(g,fieldnames=z[0].keys());t.writeheader();t.writerows(z)
a=read('data/all_ranks.csv');b=read('data/extra.csv')
assert len(a)==len(b)==200 and np.array_equal(a['rank'],np.arange(1,201))
assert np.array_equal(a['denominator'],b['denominator'])
A=rows('independent/audit_all.csv')
sp=rows('independent/spatial_split.csv')
hi=np.load('data/high.npz');F0=np.load('data/F0.npy')
s=hi['s'];T={};D={};R={};Q={}
keys=['batch','oa','H']
M=np.array([a[k]for k in keys])
for l,k in enumerate(keys):
 z=np.load('data/'+k+'.npz');F=F0+z['dF'];U=z['U'];u=z['dU']
 q=read('data/'+k+'_terms.csv')
 err=a[k]
 x=np.array([float(r['refined'])for r in A if r['key']==k])
 Q[k]={'maximum_relative_audit_difference':float(abs(err/x-1).max()),'worst_rank':int(err.argmax()+1),'best_count':int(np.sum(M.argmin(axis=0)==l)),'median':np.median(err),'mean':np.mean(err),'worst':np.max(err),'max_shift_from_rounding':float(max(abs(q['roundU']/err-1)))}
 assert np.max(abs(err/x-1))<5e-13
 print(k,Q[k])
 y=np.array([[float(r[h]) for h in ['discarded','kept','external','in_span','full']]for r in sp if r['method']==k])
 assert np.max(abs(y[:,4]/err-1))<5e-13
 D[k]=y
 # Replace only the singular values in each stored map by the independent reference.
 # Delta-sigma = F_hat diag((s_hat-s0)/s0) Uhat^T.
 from scipy.linalg import svdvals
 U1=np.linalg.qr(U,mode='r'); F1=np.linalg.qr(F*(z['ds']/s),mode='r')
 R[k]=np.array([svdvals(F1[:r,:r]@U1[:r,:r].T,check_finite=False)[0]for r in range(1,201)])/a['denominator']
 T[k]=q
 print('median ratio of actual singular-value substitution norm to original discrepancy',np.median(R[k]/err))
for k,j in [('batch','oa'),('batch','H'),('H','oa')]:
 ratio=a[k]/a[j]; wins=ratio>1
 definite=((a[k]-R[k])>(a[j]+R[j]))
 print(k,'/',j,'wins second, median, maximum, argmax, min, argmin, confirmed insensitive to spectrum substitution',int(wins.sum()),np.median(ratio),np.max(ratio),ratio.argmax()+1,ratio.min(),ratio.argmin()+1,int(definite.sum()))
 if k=='batch' and j=='oa':print('not separated at',np.where(wins&~definite)[0]+1)
 if k=='batch':
  for i in [0,1,2,3]:
   d=D[k][:199,i]/D[j][:199,i]
   print('component',i,'smaller',sum(d>1),'median',np.median(d))
 for iv in (slice(0,20),slice(0,41),slice(41,200)):
  print(iv,sum(wins[iv]),np.median(ratio[iv]))
print('term ratios (absolute, not signed): larger batch',[(q,sum(T['batch'][q]>T['oa'][q]))for q in ('U_direction','W_direction','sv_reldiff','sigma_term','W_term','U_term')])
for c in ('CGS2_DGESDD','DGESVD'):
 print(c,'median relative discrepancy',np.median(b[c]),'median rel to batch',np.median(b[c]/a['batch']),'rank 128',b[c][127], 'rank 200',b[c][-1])
 print('OA, H or batch lower than this alternative, respectively', sum(a['oa']<b[c]),sum(a['H']<b[c]),sum(a['batch']<b[c]))
Z=[]
for i in range(200):
 row={'r':i+1,**{k:v[i]for k,v in zip(keys,M)},'batch_over_oa':a['batch_over_oa'][i],'batch_over_H':a['batch_over_H'][i],'H_over_oa':a['H_over_oa'][i],'minimum':keys[np.argmin(M[:,i])],'CGS2_DGESDD':b['CGS2_DGESDD'][i],'DGESVD':b['DGESVD'][i],'CGS2_batch_over_oa':b['CGS2_DGESDD'][i]/a['oa'][i],'sigma':s[i],'next_relative_gap':a['next_gap'][i] if i<199 else '','reference_norm':a['denominator'][i]}
 for k in keys:
  row[k+'_sigma_swap_norm']=R[k][i]
  row[k+'_discarded']=D[k][i,0] if i<199 else ''
 row['oa_better_if_both_spectra_exact_guaranteed_by_triangle']=int(a['oa'][i]+R['oa'][i]<a['batch'][i]-R['batch'][i])
 Z.append(row)
save('Comparison_200.csv',Z)
P('summary.json').write_text(json.dumps(Q,indent=2))
