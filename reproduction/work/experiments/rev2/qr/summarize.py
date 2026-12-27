"""Independent read-back from the local per-attempt CSVs. Does not rerun a timed solver."""
from pathlib import Path
import csv, gzip, hashlib, json, math, os
import numpy as np
os.chdir(Path(__file__).resolve().parent)
def get(path):
    op=gzip.open if str(path).endswith('.gz') else open
    with op(path,'rt') as f:return list(csv.DictReader(f))
def write(file,r):
    with open(file,'w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=r[0].keys());w.writeheader();w.writerows(r)
def raw(a):return get('raw/'+a['label']+'.csv.gz')
methods=('plain','qr')
periods=[1,2,4,3,2,3,1,4]
prefix=[n for n in range(33,513) if ((n-33)%60+1)%periods[(n-33)//60]==0]
a=get('attempts.csv'); t=get('times.csv'); plan=get('orders.csv'); check=get('accuracy.csv')
assert len(check)==500 and len(t)==40 and len(plan)==20
assert [x for x in a if x['mode']=='time' and x['rc']=='0']==t
assert all(t[j*2]['key']==p['first'] and t[j*2+1]['key']==p['second'] for j,p in enumerate(plan))
assert sum(x['first']=='plain' for x in plan)==10
A={};T={};accuracy=[]; blocks=[]
limits={'x':1e-12,'u':1e-11,'v':1e-11,'s':1e-10,'top':1e-11}
for k in methods:
    A[k]=raw(next(r for r in a if r['key']==k and r['mode']=='audit'))
    assert len(A[k])==480
    accuracy_rows=[r for r in A[k]if r['emit']=='1']
    assert [int(r['n'])for r in accuracy_rows]==prefix
    assert all(0<=float(r[col])<=limit for r in accuracy_rows for col,limit in limits.items())
    assert [{col:r[col]for col in check[0]} for r in accuracy_rows]==[r for r in check if r['key']==k]
    for col,limit in limits.items():
        peak=max(accuracy_rows,key=lambda x:float(x[col]))
        accuracy.append(dict(key=k,metric=col,limit=limit,maximum=peak[col],n=peak['n'],outputs=len(prefix)))
    T[k]=[x for x in t if x['key']==k]; assert [int(x['rep'])for x in T[k]]==list(range(1,21))
    assert all(x['pcore']=='1' for x in T[k])
for r in a:
    pc=all(r[s]==r[s+'_P'] for s in ('user','system','instructions','cycles'))
    assert pc==(r['pcore']=='1')
    if r['mode']!='audit':assert pc==(r['rc']=='0')
    rows=raw(r);k=r['key']
    assert len(rows)==(80 if r['mode']=='warm' else 480)
    assert all(all(x[s]==y[s]for s in ('key','j','n','q','emit','path','probe'))for x,y in zip(rows,A[k]))
    assert all(x['wall']==r['wall'] and x['cpu']==r['cpu'] and x['pcore']==r['pcore'] for x in rows)
    assert abs(math.fsum(float(x['step']) for x in rows)-float(r['wall']))<1e-10
    if r['mode']=='time' and pc:
        for b,q in enumerate(periods):
            block=rows[b*60:(b+1)*60]
            blocks.append(dict(rep=r['rep'],key=k,block=b+1,q=q,first=block[0]['n'],last=block[-1]['n'],requests=sum(int(z['emit'])for z in block),seconds=sum(float(z['step'])for z in block)))
write('maxima.csv',accuracy)
write('blocks.csv',blocks)
vec=lambda k,m:np.array([float(r[m])for r in T[k]])
x,y=vec('plain','wall'),vec('qr','wall')
rs=np.random.default_rng(2612262334).integers(0,20,(20_000,20))
ratio=y.mean()/x.mean()
boot=y[rs].mean(1)/x[rs].mean(1)
def bounds(v):return list(map(float,np.percentile(v,[2.5,97.5])))
summary=dict(pairs=20,plain_wins=int((x<y).sum()),QR_over_plain=ratio,ratio_interval=bounds(boot),saving_plain_pct=100*(1-1/ratio),saving_interval_pct=bounds(100*(1-1/boot)),median_paired_ratio=np.median(y/x),min_paired_ratio=min(y/x),max_paired_ratio=max(y/x))
for k in methods:
    z=vec(k,'wall'); att=[r for r in a if r['key']==k and r['mode']=='time']
    summary[k]=dict(mean_s=z.mean(),median_s=np.median(z),sd_s=z.std(ddof=1),min_s=z.min(),max_s=z.max(),cpu_s=vec(k,'cpu').mean(),attempts=len(att),rejected=len(att)-20,mean_first_attempt_s=np.mean([float(r['wall'])for r in att if r['trial']=='1']),accepted_first_mean_s=np.mean([float(r['wall'])for r in T[k] if r['position']=='1']),accepted_second_mean_s=np.mean([float(r['wall'])for r in T[k] if r['position']=='2']))
write('pairs.csv',[dict(rep=i+1,first=plan[i]['first'],plain_s=x[i],qr_s=y[i],ratio=y[i]/x[i],saving_pct=100*(1-x[i]/y[i])) for i in range(20)])
summary['per_interval_s']={q:{k:sum(r['seconds']for r in blocks if r['key']==k and r['q']==q)/20 for k in methods}for q in sorted(set(periods))}
Path('results.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary,indent=2))
print(Path('maxima.csv').read_text())
