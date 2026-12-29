import csv,sys
from pathlib import Path
dataset=Path(sys.argv[1]) if len(sys.argv)>1 else Path('../data')
for k in ['reorder','extra','all_ranks']:
 z=list(csv.DictReader((dataset/(k+'.csv')).open()))
 assert len(z)==200
 inputs=list(csv.DictReader(open('permutations.csv' if k=='reorder' else 'controls.csv')))
 ds=[]
 for a in inputs:
  name='oa' if a['name']=='OA' else a['name']
  if name not in z[0]:continue
  for r in [20,127,128,129,200]:
   d=abs(float(z[r-1][name])/float(a['e'+str(r)])-1)
   ds.append((d,name,r))
 print(k,'max relative difference, method, rank',max(ds),'checks',len(ds))
 assert max(ds)[0]<1.e-8
