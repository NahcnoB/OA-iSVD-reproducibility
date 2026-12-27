"""Produce an optional defensive build in a separate directory. Preserve timing code."""
from pathlib import Path
import shutil,os
os.chdir(Path(__file__).resolve().parent)
d=Path('safe')
d.mkdir(exist_ok=True)
for x in ('monitor.cpp','replay.sh','verify.py','prefixes.csv','summary.csv'):
 shutil.copyfile('../monitor/'+x,x)
for x in Path('../../cross/build').glob('*.hpp'):shutil.copyfile(x,d/x.name)
shutil.copyfile('../../cross/perf_scope.hpp',d/'perf_scope.hpp')
(d/'checked.hpp').write_text('''#pragma once
#include <cmath>
#include <algorithm>
#include <stdexcept>
inline double finite_sample(double a,double b){
 if(!std::isfinite(a)||!std::isfinite(b)) throw std::runtime_error("nonfinite Gram sample");
 return std::max(a,b);
}
''')
for m,expr in [('core',['max(left,right)','max(audit(true,gen),audit(false,gen))']),('update',['max(probe(out.U,N,n,gen),probe(out.V,n,n,gen))'])]:
 p=d/(m+'.hpp');s=p.read_text()
 for k in expr:
  assert s.count(k)==1
  s=s.replace(k,k.replace('max(','finite_sample('))
 p.write_text('#include "checked.hpp"\n'+s)
