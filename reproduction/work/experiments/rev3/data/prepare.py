from pathlib import Path
import os,sys,hashlib,ctypes
if sys.platform=='darwin':assert ctypes.CDLL(None).pthread_set_qos_class_self_np(33,0)==0
import numpy as np
import flow as ns
here=Path(__file__).resolve().parent
if len(sys.argv)==2:sys.argv[1]=str(Path(sys.argv[1]).resolve())
os.chdir(here)
if len(sys.argv)!=2:raise SystemExit('Pass the path to the PIV ZIP file')
if len(sys.argv)>1:
 import zipfile
 with zipfile.ZipFile(sys.argv[1]) as z:
  def extract(num):
   raw=z.read('Res%05d.dat'%num).split(b'\n',1)[1]
   return np.fromstring(raw.decode('ascii'),sep=' ',dtype='<f8').reshape(2130,2).T.copy().ravel()
  mean=np.stack([extract(i) for i in range(1,513)]).mean(0)
  x=np.stack([extract(i) for i in range(6209,6721)])-mean
assert x.shape==(512,4260) and np.isfinite(x).all()
x.tofile('P.bin')
ns.NS=512;ns.K0=11.;ns.KC=24;ns.SEED=261227;ns.KOUT=30;ns.NU=.005;ns.H=ns.DT=.001875
ns.U0=2*np.pi*35/(ns.H*1536);ns.V0=2*np.pi*22/(ns.H*1536)
y=ns.solve(128,ns.DT,'V')
assert np.isfinite(y).all()
for name in ['P.bin','V.bin']:print(name,hashlib.sha256(Path(name).read_bytes()).hexdigest())
