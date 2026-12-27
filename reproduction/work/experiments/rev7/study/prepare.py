from pathlib import Path
import scipy.io, numpy as np, hashlib, random, subprocess
p=Path("Hl_pPIV.mat")
if not p.is_file():
 subprocess.run(["curl","-fLsS","--retry","3","https://zenodo.org/records/10426148/files/Hl_pPIV.mat?download=1","-o",str(p)],check=True)
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
assert sha(p)=="3e39e1b7015fbd7260d6bab12e509764ddc765b7fb9d7f8881394cd16c744e8b"
assert sha(Path("protocol.md"))==Path("lock.txt").read_text().splitlines()[1].split()[0]
a=scipy.io.loadmat(p)
assert np.allclose(np.diff(a['T'][0,:576]),0.2)
U,W=[a[k][:,:,:576] for k in ('u','w')]
mask=(np.isfinite(U)&np.isfinite(W)).all(axis=2)
assert mask.sum()==2024
Y=np.vstack((U[mask],W[mask]))
avg=np.zeros(4048)
for j in range(256): avg+=Y[:,j]/256
X=np.ascontiguousarray(Y[:,256:].T-avg,dtype='<f8')
X.tofile('input.bin')
rng=random.Random(271226)
plan=[]
for k in 'AB':
 for cycle in range(2):
  order=rng.sample('OTNHR',5)
  for v in [order,order[::-1]]:
   for j in range(5):plan.append((k,''.join(v[j:]+v[:j])))
rng.shuffle(plan)
Path('plan.txt').write_text(''.join(f'{k} {v}\n' for k,v in plan))
for p in map(Path,['protocol.md','input.bin','plan.txt']):print(sha(p),p)
