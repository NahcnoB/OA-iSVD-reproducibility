"""Secondary control. Hold U and W fixed, replace only the singular values."""
from response import dyadic,digits,pressure_product,read_factors,coeff,error_curve,qr,op
from pathlib import Path
import numpy as np,csv
from numpy.linalg import norm
n=200
h=np.load('high.npz')
U0=h['U']; s0=h['s']
data=np.genfromtxt('curves.csv',names=True,delimiter=',')
K0=np.array([[int(t) for t in x.split()] for x in Path('coefficients.txt').read_text().splitlines()],object)
P=np.fromfile('P.bin','<f8').reshape(n,-1).T
Pi,pe=dyadic(P)
pr=digits(Pi)
F0=pressure_product(pr,pe,K0)
den=data['denominator']
rows={}
for label,name in [('batch','batch'),('oa','oa'),('H','explicit'),('cgs','cgs')]:
 s,U,W=read_factors(name+'.bin',U0)
 wi,b=dyadic(W)
 dF=pressure_product(pr,pe,coeff(wi,b,s)-K0)
 F=F0+dF;du=(U-U0)-h['Ulo']
 delta=((s-s0)-h['slo'])/s0
 delta=delta/(1+h['slo']/s0)
 # F*diag(s/s0) U^T - F0 U0^T. Add the small difference first.
 new=error_curve(dF+F*delta,F0,du,U0,den)
 old=data[label];rows[label]=new;k=old.argmax()
 j=int(new.argmax())
 # An analytic uniform-in-r bound at each k for the map perturbation.
 # Test by independent norms at both old and new maxima.
 for idx in {k,j}:
  cut=idx+1
  shift=op(qr((F*delta)[:,:cut])@qr(U[:,:cut]).T)/den[idx]
  assert abs(new[idx]-old[idx])<=shift+1e-12*old[idx]
 print(label,'peak',k+1,'replacement',new[k], 'ratio',new[k]/old[k],'replacement_peak',j+1,'new maximum',new[j],'relative variation of norm at old peak',new[k]/old[k]-1,'below31',max(new[:31]))
with open('spectrum_control.csv','w') as f:
 w=csv.writer(f);w.writerow(['rank']+list(rows))
 for i in range(n):w.writerow([i+1]+[rows[k][i] for k in rows])
