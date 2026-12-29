"""Exploratory associations across the 199 nonfinal cuts of each fixed order."""
import csv
from pathlib import Path
from statistics import correlation, median
from sys import argv
base=Path(__file__).resolve().parent
def read(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))
def ranks(a):
    assert len(set(a)) == len(a)
    order=sorted(range(len(a)),key=a.__getitem__)
    v=[0]*len(a)
    for k,i in enumerate(order):
        v[i]=k+1
    return v
def rho(a,b):
    x,y=ranks(a),ranks(b)
    c=correlation(x,y)
    n=len(a)
    assert abs(c-(1-6*sum((i-j)**2 for i,j in zip(x,y))/(n*(n*n-1))))<1e-14
    return c
wake=read(base.parent/'wake_records'/'curves.csv')
reord=read(base.parent.parent/'data'/'reorder.csv')
shear=read(base/'curves.csv')
out=[]
for flow in ('wake','shear'):
    for method in ('oa','batch','H'):
        group=[]
        for i in range(-1,8):
            seed='original' if i<0 else str(1226+i)
            rows=([v for v in shear if v['seed']==seed] if flow=='shear'
                  else (wake if i<0 else reord))
            key=method
            if flow=='wake' and i>=0:
                key=str(i)+'_'+('OA' if method=='oa' else method)
            assert [int(v['rank']) for v in rows]==list(range(1,201))
            g=[float(v['next_gap']) for v in rows[:-1]]
            e=[float(v[key]) for v in rows]
            g5=sorted(range(199),key=g.__getitem__)[:5]
            row=dict(flow=flow,method=method,order=seed,
                 rho_all=rho(g,e[:-1]),rho_tail=rho(g[100:],e[100:-1]),
                 max5_over_global=max(e[j] for j in g5)/max(e))
            out.append(row)
            if i>=0:
                group.append(row)
        for col in ['rho_all','rho_tail','max5_over_global']:
            v=[x[col] for x in group]
            print(flow,method,col,min(v),median(v),max(v))
if len(argv)==2:
    with open(argv[1],'x',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)
