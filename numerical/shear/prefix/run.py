"""Independent prefix spectra for the 200-column shear record. Requires GMP, MPFR, NumPy."""
from pathlib import Path
import csv, hashlib, itertools, json, subprocess as sp, sys, tempfile
from decimal import Decimal as D, getcontext
getcontext().prec=56

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def rows(path):
    with path.open() as f: return list(csv.DictReader(f))

def schedule():
    return [n for n in range(33,201) if ((n-33)%36+1)%[1,2,4,3,3][(n-33)//36]==0]

def sigma_key(row):
    return int(row['n']),int(row['mode'])

def as_exact(v):
    return D.from_float(float(v))

def compare(x,spectra,out,high=None,cgs=None):
    forward=rows(out/'sigma.csv')
    reverse=rows(out/'sigma_reverse.csv')
    measured=rows(spectra)
    lengths=schedule()
    required=[(n,i) for n in lengths for i in range(1,n+1)]
    for entries in (forward,reverse,measured):
        if list(map(sigma_key,entries))!=required:raise ValueError('prefixes or mode order')
    refs=[D(r['sigma']) for r in forward]
    alt=[D(r['sigma']) for r in reverse]
    if min(refs+alt)<=0:raise ValueError('nonpositive singular value')
    drift=max(abs(s/t-1) for s,t in zip(refs,alt))
    if drift>D('1e-22'):raise ArithmeticError('reverse spectrum test failed')
    summary=dict(X_sha256=sha(x),spectra_sha256=sha(spectra),
        requests=len(lengths),values=len(required),forward_reverse_max_rel=float(drift),
        threshold=1e-10,precision_bits=[192,256],eigenvalue_interval_relative_width='2^-104')
    if high:
        import numpy as np
        with np.load(high) as h:
            accurate=[as_exact(s)+as_exact(l) for s,l in zip(h['s'],h['slo'])]
            if len(accurate)!=200:raise ValueError('expected final 200 modes')
            mismatch=sum(float(s)!=v for s,v in zip(refs[-200:],h['s']))
        delta=max(abs(s/t-1) for s,t in zip(refs[-200:],accurate))
        if mismatch or delta>D('1e-22'):raise ArithmeticError('high.npz comparison failed')
        summary.update(high_final_max_rel=float(delta),high_final_float_mismatches=int(mismatch))
    if cgs:
        import numpy as np
        a=np.fromfile(cgs,'<f8',count=200)
        if len(a)!=200:raise ValueError('CGS2 factor')
        for r,value in zip(measured[-200:],a):r['cgs']=value
        summary.update(cgs_sha256=sha(cgs))
    checks=[]
    for n,iterator in itertools.groupby(zip(measured,refs),key=lambda p:int(p[0]['n'])):
        pairs=list(iterator)
        if any(a[1]<b[1] for a,b in zip(pairs,pairs[1:])):raise ArithmeticError('sorting')
        for key in ('oa','explicit','batch','cgs'):
            if key not in pairs[0][0]:continue
            errors=[abs(as_exact(r[key])/s-1) for r,s in pairs]
            index=errors.index(max(errors))
            checks.append(dict(n=n,method=key,kappa=float(pairs[0][1]/pairs[-1][1]),
                e_sigma=float(errors[index]),mode=index+1,passes=int(errors[index]<=D('1e-10')),
                scaled_max_abs=float(max(abs(as_exact(r[key])-s) for r,s in pairs)/pairs[0][1])))
    with (out/'errors.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=checks[0].keys());w.writeheader();w.writerows(checks)
    for key in ('oa','explicit','batch','cgs'):
        selected=[r for r in checks if r['method']==key]
        if not selected:continue
        summary[key]=dict(tested=len(selected),passed=sum(r['passes'] for r in selected),
            min=min(r['e_sigma'] for r in selected),max=max(r['e_sigma'] for r in selected),
            max_scaled_abs=max(r['scaled_max_abs'] for r in selected),
            worst_n=max(selected,key=lambda r:r['e_sigma'])['n'],final=selected[-1])
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

def run(x,spectra,out,high=None,cgs=None):
    root=Path(__file__).resolve().parent
    if x.stat().st_size!=4096*200*8:raise ValueError('expected 4096 by 200 shear input')
    out.mkdir(parents=True,exist_ok=False)
    lengths=schedule()
    if len(lengths)!=83:raise ValueError('schedule')
    inputs='\n'.join(map(str,lengths))+'\n'
    with tempfile.TemporaryDirectory(dir=out) as temp:
        exe=Path(temp)/'spectrum'
        sp.run(['bash',root/'compile.sh',exe],check=True)
        for bits,reverse,name,log in [(192,0,'sigma.csv','fast.log'),(256,1,'sigma_reverse.csv','reverse.log')]:
            with (out/log).open('w') as f:
                sp.run([exe,x,'4096','200',str(bits),str(reverse),out/name],check=True,text=True,input=inputs,stderr=f)
    compare(x,spectra,out,high,cgs)

if __name__=='__main__':
    if len(sys.argv) not in [4,5,6]:raise SystemExit('python3 run.py X.bin spectra.csv NEW_OUT [high.npz [cgs.bin]]')
    run(*(Path(a).resolve() for a in sys.argv[1:]))
