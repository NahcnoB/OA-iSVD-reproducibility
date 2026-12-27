"""Recompute archived values without proprietary data or local compilers."""
from pathlib import Path
import shutil,tempfile,sys,subprocess,json,csv
import numpy as np
origin=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix='post_') as tmp:
 archive=Path(tmp)
 post=archive/'rev4'/'post'
 for folder in ('verification','tests','sign','precision'):
  (post/folder).mkdir(parents=True)
 for f in ['verification/check.csv','verification/attempt.csv','verification/time_counters.log','tests/order.txt','sign/details.csv','precision/gram.csv']:
  shutil.copy2(origin/f,post/f)
 pre=origin/'../../rev3/verification/check.csv'
 if pre.is_file():
  (archive/'rev3/verification').mkdir(parents=True)
  shutil.copy2(pre,archive/'rev3/verification/check.csv')
  subprocess.run([sys.executable,'-B',str(origin/'tests/precheck.py')],cwd=post,check=True,stdout=subprocess.DEVNULL)
  assert (post/'tests/order.txt').read_bytes()==(origin/'tests/order.txt').read_bytes()
  print('Archived outputs, controls and ordering checked.')
 else:
  shutil.copy2(origin/'verification/accuracy.json',post/'verification/accuracy.json')
  print('No prior check.csv, skipped historical agreement.')
 for s in ['tests/report.py','tests/accuracy.py','sign/report.py','precision/report.py']:
  shutil.copy2(origin/s,post/s)
  subprocess.run([sys.executable,'-B',s],cwd=post,check=True,stdout=subprocess.DEVNULL)
 def eq(a,b):
  if isinstance(a,dict):
   assert a.keys()==b.keys()
   for k in a:eq(a[k],b[k])
  elif isinstance(a,list):
   assert len(a)==len(b)
   for i,j in zip(a,b):eq(i,j)
  elif isinstance(a,float):assert np.isclose(a,b,rtol=1e-10,atol=1e-22),(a,b)
  else:assert a==b
 for f in ['verification/errors.json','verification/times.json','sign/results.json','precision/results.json']:
  eq(json.loads((post/f).read_text()),json.loads((origin/f).read_text()))
  print('Checked',f)
 for f in ['verification/errors.csv','verification/table.csv']:
  def read(p):return list(csv.reader((p/f).open()))
  a,b=read(post),read(origin)
  assert len(a)==len(b)
  for s,t in zip(a,b):
   assert len(s)==len(t)
   for x,y in zip(s,t):
    if x!=y:eq(float(x),float(y))
  print('Checked',f)
