from pathlib import Path
import csv, json, numpy as np
p=Path(__file__).resolve().parent.parent/"paper/verification"
raw=list(csv.DictReader((p/'cross_times.csv').open()))
rows=[a for a in csv.DictReader((p/'mixed.csv').open()) if a['case'][0] in 'PV']
best={}
for z in sorted(set(r['case'] for r in rows)):
 ms={k:np.mean([float(r['wall_s']) for r in raw if r['case']==z and r['key']==k and r['ok']=='1']) for k in 'HR'}
 best[z]=min(ms,key=ms.get)
def row(r):
 return np.array([float(r[m+'_ms']) for m in (best[r['case']],'D','plain')])
assert len(rows)==64
q1=[r for r in rows if r['q']=='1']
assert len(q1)==16
out={'fixed':best,'q1_fixed_D_OA_ms':sum(map(row,q1)).tolist(),'q1_OA_faster_than_D':sum(int(row(r)[1]>row(r)[2]) for r in q1),'all_fixed_D_OA_ms':sum(map(row,rows)).tolist()}
print(json.dumps(out,indent=2))
