"""From separately obtained public records, prepare full-column-rank matrix streams.
Run in work/experiments/paper with the paths to the OSF archive, PINNs MAT and the synthetic vortex binary.
"""
from pathlib import Path
import argparse,hashlib,zipfile,numpy as np
from scipy.io import loadmat
p=argparse.ArgumentParser()
p.add_argument('piv');p.add_argument('wake');p.add_argument('vortices')
args=p.parse_args()
def digest(f):
 h=hashlib.sha256()
 with open(f,'rb')as a:
  for r in iter(lambda:a.read(1<<20),b''):h.update(r)
 return h.hexdigest()
assert digest(args.piv)=='cb3a83af369f9f198a9fba6f167959b1c3f2fc4476b9bd3f796f487a65932908'
assert digest(args.wake)=='99d9e1f9da7d2dff113ff2723373237b455e2de6c6747ac681846fe86fbba3d0'
root=Path(__file__).resolve().parent.parent
out=root/'cross/inputs';out.mkdir(exist_ok=True,parents=True)
with zipfile.ZipFile(args.piv)as z:
 def frame(i):
  rows=z.read('Res%05d.dat'%i).split(b'\n',1)[1]
  return np.fromstring(rows.decode('ascii'),dtype='<f8',sep=' ').reshape(2130,2).T.copy().ravel()
 ref=np.stack([frame(i) for i in range(1,513)]).mean(axis=0)
 for k,first,N in [('A',5089,512),('T',8193,512),('P',9729,640)]:
  x=np.stack([frame(i) for i in range(first,first+N)])-ref
  x[:512].tofile(out/(k+'.bin'))
  if k=='P':x.tofile(out/'extended.bin')
raw=loadmat(args.wake,variable_names=['X_star','U_star'])
np.ascontiguousarray(raw['U_star'][raw['X_star'][:,0]<=5].transpose(2,1,0),dtype='<f8').tofile(out/'C.bin')
a=np.memmap(args.vortices,dtype='<f8',mode='r',shape=(1024,8192))
a[:512].tofile(out/'firstV.bin');a[512:1024].tofile(out/'V.bin')
for key,val in [('P','029689a4e906d2661f69d5ae9211f38c06a5ba4741d7374eaf5cf5a9ed17ac92'),('V','0022014193fec6341386266c366eb466eff4df5f2a3f20d5af43852d598b0a02'),('C','9d67c0104c3c705aea4188f1761f50dbc6406b290365011cdfe7576898c5c179')]:
 h=digest(out/(key+'.bin'));print(key,h,'matches archived binary',h==val)

