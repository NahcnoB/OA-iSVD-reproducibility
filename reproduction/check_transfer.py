"""Exact rational checks for the entry identities and the example with cancellation.
Scalar replay of the eight conversion comparisons and two further inputs.
This is an additional consistency check. The algebraic proofs are in the paper.
"""
from pathlib import Path
from fractions import Fraction as F
from random import Random
from statistics import median
import math, csv
import numpy as np
if not __debug__:
    raise RuntimeError('Run without Python optimization.')
root = Path(__file__).resolve().parent/'work/experiments'
rng=Random(261227)
def gram(A):
    return A.T@A - np.eye(len(A),dtype=object)
def sq(A):
    return sum(t*t for t in A.flat)
def eq(A,B):
    assert np.array_equal(A,B)
for n in (2,3,5,7):
    I=np.eye(n,dtype=object)
    def perturb():
        return I+np.asarray([[F(rng.randint(-5,5),128) for _ in range(n)]for _ in range(n)],object)
    for trial in range(16):
        C,V,B=perturb(),perturb(),perturb()
        sig=[F(1,2**j) for j in range(n)]
        T=np.diag(sig)
        iT=np.diag([1/s for s in sig])
        D=gram(C)
        H=T@D@iT
        P=H+H.T
        S=(C@T@V.T).T@C@iT
        eq(S,V@(I+H))
        eq(gram(S)-gram(V)-P,H.T@H+H.T@gram(V)+gram(V)@H+H.T@gram(V)@H)
        assert sq(P)==4*sq(D)+2*sum(((sig[i]/sig[j]-sig[j]/sig[i])*D[i,j])**2 for i in range(n)for j in range(i+1,n))
        C1=C@(I-D*F(1,2))
        eq(gram(C1),-F(3,4)*(D@D)+F(1,4)*(D@D@D))
        Z=C@(I-D)@T@V.T
        R=Z.T@C@iT
        eq(R,V@(I-H@H))
        eq(B@C@T@R.T,B@C@(I-D@D)@T@V.T)
        eq(B@Z-B@C@T@V.T,-B@C@D@T@V.T)
        assert sq(H@H)<=min(sq(H)**2,(sig[0]/sig[-1])**2*sq(D)**2)
print('Exact transfer, pair weights, correction, coordinate and reconstruction identities verified for 64 rational examples.')
for a in (F(9,8),F(17,16),F(5,4),F(33,32)):
    t=a*a-1
    C=np.diag([a,F(1)])
    V=np.diag([1/(1+t),F(1)])
    C1=C@(np.eye(2,dtype=object)-gram(C)*F(1,2))
    assert 0<t<1 and sq(gram(C1))<sq(gram(C))
    assert sq(gram(V@C.T@C))==0 and sq(gram(V@C1.T@C1))==(1-(1-t/2)**4)**2>0
print('Four exact cancellation counterexamples verified.')
def rows(p):
    with (root/p).open() as f:
        return list(csv.DictReader(f))
cases={r['case']:{k:float(x) for k,x in r.items() if k!='case'} for r in rows('rev2/analysis/immediate.csv')}
def radius(r,kind):
    a,v,j=r['a'],r['v'],r[kind]
    return a*a+(2*a+a*a)*v+2*math.sqrt(1+v)*(1+a)*j+j*j
def separation(x):
    return [b['p0']-radius(b,x)-a['p0']-radius(a,x) for k,b in cases.items() if k.endswith('base') for a in [cases[k[:2]+'refined']]]
assert len(separation('j'))==8 and min(separation('j'))>0 and max(separation('prior'))<0
print('Minimum measured-radius separation %.6g, maximum prior-radius separation %.6g.'%(min(separation('j')),max(separation('prior'))))
obs=[r for r in rows('rev3/verification/check.csv')if r['emit']=='1']
m={(x['case'],x['key'],x['n']):x for x in obs if x['q']=='4'}
for x in obs:
    y=m[x['case'],x['key'],x['n']]
    assert all(x[f]==y[f] for f in ['probe','x','u','v','s','top'])
keys=[(c,n) for c,k,n in m if k=='R']
assert len(keys)==96
def ratio(a,b):
    return [float(m[c,a,n]['v'])/float(m[c,b,n]['v'])for c,n in keys]
for a,b in ['NR','ZR','NH','ZH']:
    q=ratio(a,b)
    assert (max(q)<1 if b=='R' else min(q)>1)
    print(a+'/'+b, 'min %.6g, median %.6g, max %.6g'%(min(q),median(q),max(q)))
print('Control comparisons passed for 96 distinct prefixes. All shared q=4 and q=12 metrics agree.')

