import random,csv,itertools,subprocess as sp,io
from pathlib import Path
d=Path(__file__).resolve().parent
sp.run(['bash','abl.sh','-DFAIR','-o','abl'],check=True)
g=random.Random(261226)
cases=['P1','V1'];cuts=['2','4','99'];dir=d/'analysis';ranks=list(itertools.permutations(cuts))*3+[tuple(cuts),tuple(reversed(cuts))];g.shuffle(ranks)
(dir/'counters.csv').write_text('')
def test(c,k,i):
 for _ in range(40):
  p=sp.run([str(d/'abl'),c,k,str(i)],cwd=d/'../cross',capture_output=True,text=True)
  with open(dir/'counters.csv','a') as f:f.write(f'{c},{k},{i},{p.returncode},'+p.stderr)
  if p.returncode==76: continue
  assert p.returncode==0,p.stderr
  return list(csv.DictReader(io.StringIO(p.stdout)))
 raise ValueError()
def sig(t):return [(x['path'],x['probe'],x['n'],x['emit']) for x in t]
with open(dir/'times.csv','w') as f:
 w=csv.writer(f);w.writerow('case cut rep pos wall cpu'.split());saved={}
 for c,k in itertools.product(cases,cuts):test(c,k,2)
 for rep,order in enumerate(ranks,1):
  for c in (cases if rep%2 else cases[::-1]):
   for pos,k in enumerate(order):
    t=test(c,k,0)
    assert len(t)==480 and all(r['pcore']=='1' for r in t)
    assert sig(t)==saved.setdefault(c+k,sig(t))
    w.writerow([c,k,rep,pos+1,t[0]['wall'],t[0]['cpu']]);f.flush()
    print(c,k,rep,t[0]['wall'],flush=True)
for c,k in itertools.product(cases,cuts):
 t=test(c,k,1); assert sig(t)==saved[c+k]
 with open(dir/('audit'+c+k+'.csv'),'w') as f:
  w=csv.DictWriter(f,t[0].keys());w.writeheader();w.writerows(t)
