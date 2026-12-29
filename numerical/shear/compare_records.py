"""Scalar checks of the two sets of direct and dual responses, standard library only."""
from pathlib import Path
import csv
base=Path(__file__).resolve().parent
def table(file):
 with file.open() as f:return list(csv.DictReader(f))
for name in ('wake_records','records'):
 data=table(base/name/'curves.csv')
 assert len(data)==200 and [int(r['rank']) for r in data]==list(range(1,201))
 order=sorted(range(199),key=lambda j:float(data[j]['next_gap']))
 print(name,'five smallest relative gap ranks',[j+1 for j in order[:5]])
 print('method  k  order  peak  dual/direct  reduction  three conditions')
 for row in table(base/name/'summary.csv'):
  key=row['method']
  e=[float(r[key]) for r in data]
  j=e.index(max(e))
  assert j<199
  d=float(data[j][key+'_dual'])/e[j];r=e[j]/e[j+1]
  values=(j+1,1+order.index(j),e[j],d,r)
  for k,value in zip(['peak','gap_order','maximum','dual_ratio','reduction'],values):assert value==float(row[k])
  ok=j in order[:5] and d>=.90 and r>=3.
  assert str(ok)==row['passed']
  print(key,*values,ok)
 print('Reconstruction ranks',table(base/name/'targets.csv')[0])
