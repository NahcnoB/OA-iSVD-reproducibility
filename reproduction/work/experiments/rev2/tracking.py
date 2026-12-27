from decimal import Decimal as D,getcontext
from pathlib import Path
import csv
getcontext().prec=60
a=Path(__file__).resolve().parent/'analysis'
r=list(csv.DictReader(open(a/'local.csv')))
for c in ['P3','V3']:
 g=None
 for row in r:
  if row['case']!=c: continue
  if g is None:
   d0=D(row['base']);g=(1+d0).sqrt()
  eta=1-(1-D(row['omega'])).sqrt()
  g=g*(1+eta)+D(row['r'])
  delta=D(row['delta']);b=(g+D(row['e']))**2-1-d0
  cos=(d0*d0+delta**2-b**2)/(2*d0*delta)
  if int(row['n'])%4==0:print(c,row['n'],float(d0),float(b),float(delta),float(cos))
